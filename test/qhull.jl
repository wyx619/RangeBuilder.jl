@testset "Qhull Delaunay backend" begin
    triangle = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    @test RangeBuilder.qhull_delaunay(triangle) == reshape(Int[1, 2, 3], 3, 1)
    @test RangeBuilder.qhull_delaunay([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]) ==
          reshape(Int[1, 2, 3], 3, 1)

    square_centre = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 0.5 0.5]
    square_expected = [5 5 4 4; 2 3 5 5; 1 2 1 3]
    @test RangeBuilder.qhull_delaunay(square_centre) == square_expected

    random_20 = [
        0.914806043496355 0.904031387297437; 0.937075413297862 0.138710167724639;
        0.286139534786344 0.988891728920862; 0.830447626067325 0.946668232558295;
        0.641745518893003 0.0824375580996275; 0.519095949130133 0.514211784349754;
        0.736588314641267 0.390203467104584; 0.134666597237810 0.905738130910322;
        0.656992290401831 0.446969628101215; 0.705064784036949 0.836004259996116;
        0.457741776248440 0.737595617771149; 0.719112251652405 0.811055141268298;
        0.934672247152776 0.388108282815665; 0.255428824340925 0.685169729404151;
        0.462292822543532 0.00394833879545331; 0.940014522755519 0.832916080253199;
        0.978226428385824 0.00733414688147604; 0.117487361654639 0.207658972823992;
        0.474997081561014 0.906601407798007; 0.560332746244967 0.611778643447906;
    ]
    @test RangeBuilder.qhull_delaunay(random_20) == [
        8 8 15 13 12 12 11 11 11 2 2 7 7 7 4 4 6 6 6 6 6 10 10 10 10 9 9 9 9 9;
        14 14 5 16 16 13 12 14 19 5 13 12 2 2 12 19 15 15 14 11 11 4 4 11 11 6 12 7 7 6;
        18 3 17 17 1 16 20 3 3 17 17 13 5 13 1 3 18 5 18 20 14 19 12 19 12 20 20 12 5 5;
    ]

    collinear_side = [
        0.0 0.0; 0.5 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 0.5 0.5
    ]
    @test RangeBuilder.qhull_delaunay(collinear_side) ==
          [6 5 5 2 2; 4 6 6 6 6; 3 1 4 1 3]

    near_collinear = [0.0 0.0; 1.0 1e-12; 2.0 0.0; 0.0 1.0]
    @test RangeBuilder.qhull_delaunay(near_collinear) ==
          [2 2 2; 3 4 4; 1 1 3]

    large_coordinates = [
        1e8 1e8; 1e8 + 1 1e8; 1e8 + 1 1e8 + 1; 1e8 1e8 + 1; 1e8 + 0.5 1e8 + 0.5
    ]
    @test RangeBuilder.qhull_delaunay(large_coordinates) == square_expected

    @test RangeBuilder.qhull_delaunay(square_centre) isa Matrix{Int}
    @test_throws ArgumentError RangeBuilder.qhull_delaunay([0.0 0.0; 1.0 1.0])
    @test_throws ArgumentError RangeBuilder.qhull_delaunay(
        [0.0 0.0; 1.0 0.0; 0.0 1.0; 0.0 0.0],
    )
    @test_throws ArgumentError RangeBuilder.qhull_delaunay(
        [0.0 0.0; 1.0 0.0; NaN 1.0],
    )
    @test_throws ArgumentError RangeBuilder.qhull_delaunay(
        [0.0 0.0; 1.0 0.0; Inf 1.0],
    )
    @test_throws ArgumentError RangeBuilder.qhull_delaunay(
        [0.0 0.0; 1.0 1.0; 2.0 2.0],
    )
    @test_throws RangeBuilder.QhullError RangeBuilder.qhull_delaunay(
        [0.0 0.0; 1.0 1.0; 2.0 2.0; 3.0 3.0],
    )

    # An exception in the callback must still release the native handler.
    @test_throws ErrorException RangeBuilder._with_qhull(qh -> error("intentional failure"))
    @test RangeBuilder.qhull_delaunay(square_centre) == square_expected

    triangle_dv = delvor(triangle)
    @test triangle_dv.mesh ≈ [
        1 2 0 0 1 0 0.5 0.5 0.5 -1.5 0 1;
        1 3 0 0 0 1 0.5 0.5 -1.5 0.5 0 1;
        2 3 1 0 0 1 0.5 0.5 1.2071067811865475 1.2071067811865475 0 1;
    ]
    @test triangle_dv.triangulation.trlist == [1 2 3 0 0 0 3 2 1]
    @test delvor(square_centre).triangulation.trlist == [
        5 2 1 0 3 2 1 3 5;
        5 3 2 0 1 4 4 5 7;
        4 5 1 1 0 4 3 2 8;
        4 5 3 2 0 3 7 6 8;
    ]
end
