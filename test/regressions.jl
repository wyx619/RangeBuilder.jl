@testset "Regression cases" begin
    # Historical input preprocessing cases.
    collinear_rows = [0.0 0.0; 1.0 0.0; 2.0 0.0; 0.0 1.0]
    shuffled_rows = RangeBuilder._range_shuffle_collinear(collinear_rows)
    @test !(shuffled_rows[1, 1] == shuffled_rows[2, 1] == shuffled_rows[3, 1])
    @test !(shuffled_rows[1, 2] == shuffled_rows[2, 2] == shuffled_rows[3, 2])
    @test Set(Tuple.(eachrow(shuffled_rows))) == Set(Tuple.(eachrow(collinear_rows)))
    collinear_cols = [0.0 0.0; 0.0 1.0; 0.0 2.0; 1.0 0.0]
    shuffled_cols = RangeBuilder._range_shuffle_collinear(collinear_cols)
    @test !(shuffled_cols[1, 1] == shuffled_cols[2, 1] == shuffled_cols[3, 1])
    @test !(shuffled_cols[1, 2] == shuffled_cols[2, 2] == shuffled_cols[3, 2])
    @test RangeBuilder._range_shuffle_collinear([0.0 0.0; 1.0 1.0; 2.0 0.0]) ==
          [0.0 0.0; 1.0 1.0; 2.0 0.0]
    # R chooses the first row returned by `which(..., arr.ind=TRUE)` on a
    # symmetric distance matrix, which is the second point of this pair.
    @test RangeBuilder._closest_point_pair([0.0 0.0; 1.0 0.0; 3.0 0.0]) == (2, 1)
    @test RangeBuilder._range_geodesic_closest_point_pair(
        [0.0 0.0; 1.0 0.0; 3.0 0.0],
    ) == (2, 1)
    # Dot-product comparisons saturate for sub-metre angular separations and
    # can retain an earlier, farther pair. Haversine comparison must select
    # the later, genuinely closer pair, following R's column-major tie rule.
    submetre_pairs = [0.0 0.0;
                       1.1e-6 0.0;
                       114.963105 29.326488;
                       114.963106 29.326488]
    @test RangeBuilder._range_geodesic_closest_point_pair(submetre_pairs) == (4, 3)

    exact_dup_input = [0.0 0.0; 0.0 0.0; 1.0 1.0; 0.0 2.0]
    dropped_dv = RangeBuilder._range_drop_duplicate_points(exact_dup_input)
    @test dropped_dv !== nothing
    @test size(dropped_dv.x, 1) == 3
    @test RangeBuilder._range_drop_duplicate_points([0.0 0.0; 1e-10 1e-10; 2e-10 2e-10]) === nothing
    @test RangeBuilder._range_drop_duplicate_points([0.0 0.0; 1e-13 0.0; 1.0 1.0; 0.0 2.0]) !== nothing
    near_duplicate = [116.0 39.0; 116.0000001 39.0; 117.0 39.0;
                      116.0 40.0; 117.0 40.0]
    @test delvor(near_duplicate).x == near_duplicate
    signed_zero_collision = [-0.0 0.0; 0.0 -0.0; 1.0 1.0]
    @test_throws ArgumentError delvor(signed_zero_collision)
    duplicate_status = RangeBuilder._range_try_ahull_with_duplicate_status(
        near_duplicate,
        1.0,
    )
    @test duplicate_status.hull !== nothing
    @test !duplicate_status.duplicate
    qhull_dropped = RangeBuilder._range_drop_duplicate_points(near_duplicate)
    @test qhull_dropped !== nothing
    @test size(qhull_dropped.x, 1) == 5
    qhull_prepared = RangeBuilder._range_drop_duplicate_points_with_coordinates(
        near_duplicate)
    @test qhull_prepared !== nothing
    @test qhull_prepared.points == qhull_prepared.delvor.x

    valid_points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 0.4 0.5]
    ordinary = RangeBuilder._range_try_ahull_with_duplicate_status(valid_points, 0.7)
    @test ordinary.delvor !== nothing
    @test ordinary.cacheable
    @test_throws MethodError delvor(valid_points; rng=MersenneTwister(1))
    @test_throws MethodError getDynamicAlphaHull(valid_points; rng=MersenneTwister(1))
    valid_poly = ah2polygon(ahull(valid_points; alpha=0.7))
    @test RangeBuilder._range_polygon_is_valid(valid_poly)
    @test RangeBuilder._range_projected_polygon_is_valid(valid_poly)
    bowtie = GeoInterface.Wrappers.Polygon([[(0.0, 0.0), (1.0, 1.0), (1.0, 0.0),
                                             (0.0, 1.0), (0.0, 0.0)]]; crs=4326)
    @test !RangeBuilder._range_polygon_is_valid(bowtie)
    @test !RangeBuilder._range_projected_polygon_is_valid(bowtie)
    @test !RangeBuilder._range_polygon_is_valid(nothing)
    @test !RangeBuilder._range_projected_polygon_is_valid(nothing)

    # This configuration produced a spherical self-crossing under the old
    # backend. Qhull selects a different valid diagonal, so the resulting
    # polygon is valid on the sphere.
    qhull_spherical_case = ah2polygon(ahull(
        delvor([33.67 41.4905; 46.7739 39.6442; 46.3703 39.6719]);
        alpha=97,
    ))
    @test RangeBuilder._range_polygon_is_valid(qhull_spherical_case)

    holey_poly = GeoInterface.Wrappers.Polygon(
        [[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0), (0.0, 0.0)],
         [(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0), (3.0, 3.0)]]; crs=4326)
    holey_pts = [3.0 5.0; 5.0 5.0; 5.0 0.0; 15.0 5.0; 0.0 5.0; 3.0 3.0]
    @test RangeBuilder._range_points_in_polygon(holey_pts, holey_poly) == [true, false, true, false, true, true]
    @test RangeBuilder._range_points_in_polygon(holey_pts, nothing) == falses(6)

    overlap_a = GeoInterface.Wrappers.Polygon([[(0.0, 0.0), (2.0, 0.0),
                                                 (2.0, 1.0), (0.0, 1.0),
                                                 (0.0, 0.0)]]; crs=4326)
    overlap_b = GeoInterface.Wrappers.Polygon([[(1.0, 0.0), (3.0, 0.0),
                                                 (3.0, 1.0), (1.0, 1.0),
                                                 (1.0, 0.0)]]; crs=4326)
    overlap = GeoInterface.Wrappers.GeometryCollection([overlap_a, overlap_b]; crs=4326)
    overlap_pts = [0.5 0.5; 1.5 0.5; 2.5 0.5]
    @test RangeBuilder._range_points_in_polygon(overlap_pts, overlap) == trues(3)
    @test RangeBuilder._range_point_intersection_counts(overlap_pts, overlap) == [1, 2, 1]

    disjoint_b = GeoInterface.Wrappers.Polygon([[(4.0, 0.0), (5.0, 0.0),
                                                   (5.0, 1.0), (4.0, 1.0),
                                                   (4.0, 0.0)]]; crs=4326)
    disjoint = GeoInterface.Wrappers.GeometryCollection([overlap_a, disjoint_b]; crs=4326)
    disjoint_pts = [0.5 0.5; 4.5 0.5; 8.0 0.5]
    @test RangeBuilder._range_point_intersection_counts(disjoint_pts, disjoint) == [1, 1, 0]

    # rangeBuilder uses sf with S2 enabled for WGS84 point coverage.  The
    # great-circle edge between (120, 0) and (0, 60) contains this point on
    # the sphere, while the longitude/latitude planar triangle does not.
    spherical_poly = GeoInterface.Wrappers.Polygon(
        [[(0.0, 0.0), (120.0, 0.0), (0.0, 60.0), (0.0, 0.0)]]; crs=4326)
    @test RangeBuilder._range_point_intersection_counts([60.0 45.0], spherical_poly) == [1]

    proj_refs = [(0.0, 0.0, 0.0, 0.0),
                 (90.0, 45.0, 7396237.3744978, 5466867.76021372),
                 (-120.0, -30.0, -10758407.9263306, -3764325.42689213),
                 (179.0, 80.0, 10585770.1667077, 8205603.09648845),
                 (45.0, 0.0, 4310989.76555424, 0.0)]
    proj_ctx = RangeBuilder._range_native_context()
    for (lon, lat, rx, ry) in proj_refs
        px, py = proj_ctx.forward(lon, lat)
        @test isapprox(px, rx; rtol=1e-7)
        @test isapprox(py, ry; rtol=1e-7)
    end

    # Cocircular and near-collinear sets can have more than one valid triangulation.
    cocircular = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 0.5 0.5]
    @test size(delvor(cocircular).mesh, 1) > 0
    cocircular_range = getDynamicAlphaHull(cocircular; fraction=0.8, partCount=3,
                                           buff=1000, initialAlpha=0.7,
                                           alphaIncrement=0.1, alphaCap=2,
                                           clipToCoast=:no)
    @test startswith(cocircular_range.alpha, "alpha")
    @test RangeBuilder._range_polygon_is_valid(cocircular_range.hull)

    # Retain a genuinely near-collinear configuration for the Qhull backend.
    near_collinear = [0.0 0.0; 1.0 1e-5; 2.0 -1e-5; 3.0 2e-5; 1.5 0.4]
    near_hull = ahull(near_collinear; alpha=0.45)
    @test size(near_hull.arcs, 2) == 8
    @test all(isfinite, near_hull.xahull)

    @test getDynamicAlphaHull([0.0 0.0; 1.0 1.0; 2.0 2.0]; clipToCoast=:no).alpha == "alphaMCH"
    @test_throws ArgumentError getDynamicAlphaHull([0.0 0.0; 0.0 1.0]; clipToCoast=:no)
end
@testset "Non-finite circumcentre propagation" begin
    points = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0; 0.4 0.5]
    reference = delvor(points)
    nonfinite_mesh = copy(reference.mesh)
    nonfinite_mesh[1, 7] = NaN
    nonfinite = DelVor(reference.x, nonfinite_mesh, reference.triangulation)

    # R's complement() aborts after NA reaches `sum(vert)`. This must be a
    # candidate failure, rather than a silently altered Julia alpha hull.
    @test_throws ArgumentError complement(nonfinite; alpha=0.5)
    @test RangeBuilder._range_try_ahull(nonfinite, 0.5) === nothing
end

@testset "Spherical MCH convex hull" begin
    points = [0.0 0.0; 90.0 0.0; 0.0 60.0; 20.0 15.0]
    indices = RangeBuilder._spherical_convex_hull_indices(points)
    @test Set(indices) == Set((1, 2, 3))
    polygon = RangeBuilder._spherical_convex_hull_polygon(points)
    ring = GeoInterface.getpoint(GeoInterface.getexterior(polygon))
    @test length(ring) == 4
    @test ring[1] == ring[end]
end

@testset "Bundled one-degree map resource" begin
    payload = RangeBuilder._read_one_degree_map_resource()
    @test isfile(RangeBuilder._one_degree_map_path)
    @test endswith(RangeBuilder._one_degree_map_path, "OneDegreeMap.jls")
    @test !isfile(joinpath(dirname(RangeBuilder._one_degree_map_path), "OneDegreeMap.jld2"))
    @test endswith(RangeBuilder._range_land_path, "ne_50m_land.jls")
    @test !isfile(joinpath(dirname(RangeBuilder._range_land_path), "ne_50m_land.jld2"))
    @test startswith(payload["crs"], "+proj=cea")
    @test length(payload["ids"]) == length(payload["wkb"])
    @test length(payload["ids"]) > 10_000
    @test all(id -> id >= 0, payload["ids"])
    @test length(unique(payload["ids"])) == length(payload["ids"])
    @test all(bytes -> !isempty(bytes), payload["wkb"])
    first_geometry = RangeBuilder.LibGEOS.readgeom(
        Vector{Cuchar}(payload["wkb"][1]),
    )
    last_geometry = RangeBuilder.LibGEOS.readgeom(
        Vector{Cuchar}(payload["wkb"][end]),
    )
    @test first_geometry !== nothing
    @test last_geometry !== nothing
end
