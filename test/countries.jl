@testset "Country lookup and coordinate quality" begin
    data = RangeBuilder._country_data()
    @test size(data.points) == (108_540, 2)
    @test length(data.countries) == 108_540
    @test length(data.country_list) == 256
    @test length(unique(Iterators.flatten(data.countries))) == 253
    @test isfile(RangeBuilder._country_data_path)
    @test endswith(RangeBuilder._country_data_path, "countries.jls")

    @test closestCountry([116.2, 39.2]) == "CHINA"
    @test Set(closestCountry([-115.436, 32.657])) == Set(["MEXICO", "UNITED STATES"])
    @test closestCountry([0.0, 0.0]) == "GHANA"
    @test closestCountry([179.9, 70.0]) == "RUSSIA"
    @test closestCountry([-179.9, 70.0]) == "RUSSIA"
    @test closestCountry([116.2 39.2; 0.0 0.0]) == [["CHINA"], ["GHANA"]]
    @test_throws ArgumentError closestCountry([NaN, 0.0])
    @test_throws ArgumentError closestCountry([181.0, 0.0])

    # The spatial index must return exactly the same point as R's full scan.
    for point in ([116.2, 39.2], [-115.436, 32.657], [0.0, 0.0],
                  [179.9, 70.0], [-179.9, 70.0], [10.0, -20.0])
        longitude, latitude = point
        distances = (data.points[:, 1] .- longitude) .^ 2 .+
                    (data.points[:, 2] .- latitude) .^ 2
        @test RangeBuilder._nearest_country_point(data, longitude, latitude) ==
              argmin(distances)
    end
    projected = RangeBuilder.GeometryOps.reproject(
        GeoInterface.Wrappers.Point(116.2, 39.2; crs=4326);
        source_crs="EPSG:4326", target_crs="+proj=eqearth",
    )
    @test closestCountry([GeoInterface.x(projected), GeoInterface.y(projected)];
                         crs="+proj=eqearth") == "CHINA"

    @test coordError(["116.2", "39.2"]) ≈ 12_657.8 atol = 1.0
    @test coordError(["116.20", "39.20"]) ≈ 1_266.05 atol = 0.1
    @test coordError(["-130.4567", "45.5300"]) ≈ 12.22 atol = 0.02
    @test coordError(["116", "39"]) ≈ 126_437.1 atol = 10.0
    @test coordError([116.2 39.2]) == [coordError(["116.2", "39.2"])]
    @test ismissing(coordError([missing, "39.2"]))
    @test ismissing(coordError(["invalid", "39.2"]))
    @test ismissing(coordError(["181", "39.2"]))
    @test_throws ArgumentError coordError([1.0, 2.0, 3.0])
    @test_throws ArgumentError coordError([1.0 2.0]; nthreads=0)

    matched = flipSign([-115.436, 32.657], "United States")
    @test matched.matched
    @test matched.newcoords == [-115.436 32.657]
    corrected = flipSign([-4.28, -39.98], "Spain"; returnMultiple=true)
    @test corrected.matched
    @test corrected.newcoords == [-4.28 39.98; 4.28 39.98]
    @test flipSign([4.28, 39.98], "Spain").newcoords == [4.28 39.98]
    @test !flipSign([0.0, 0.0], "Spain").matched
    @test_throws ArgumentError flipSign([0.0, 0.0], "Not a country")
    @test_throws ArgumentError flipSign([0.0 0.0; 1.0 1.0], "Spain")
end
