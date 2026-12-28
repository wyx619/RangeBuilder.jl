struct DelVor
    x::Matrix{Float64}
    mesh::Matrix{Float64}
    triangulation
end

function _qhull_convex_hull(points::AbstractMatrix)
    count = size(points, 1)
    order = sort!(collect(1:count); by=i -> (points[i, 1], points[i, 2]))
    cross(origin, first, second) =
        (points[first, 1] - points[origin, 1]) * (points[second, 2] - points[origin, 2]) -
        (points[first, 2] - points[origin, 2]) * (points[second, 1] - points[origin, 1])
    lower = Int[]
    for index in order
        while length(lower) >= 2 && cross(lower[end - 1], lower[end], index) <= 0
            pop!(lower)
        end
        push!(lower, index)
    end
    upper = Int[]
    for index in Iterators.reverse(order)
        while length(upper) >= 2 && cross(upper[end - 1], upper[end], index) <= 0
            pop!(upper)
        end
        push!(upper, index)
    end
    return vcat(lower[1:end-1], upper[1:end-1])
end

function _qhull_hull_indices(points::AbstractMatrix)
    hull = _qhull_convex_hull(points)
    center_x = sum(@view points[hull, 1]) / length(hull)
    center_y = sum(@view points[hull, 2]) / length(hull)
    sort!(hull; by=i -> atan(points[i, 2] - center_y, center_x - points[i, 1]))
    return hull
end

function _dummycoor(points::AbstractMatrix, first::Int, second::Int,
                    centre::NTuple{2,Float64}, away::Float64)
    vx = points[second, 2] - points[first, 2]
    vy = -(points[second, 1] - points[first, 1])
    norm = hypot(vx, vy)
    norm == 0 && throw(ArgumentError("coincident Delaunay edge endpoints"))
    vx, vy = vx / norm, vy / norm
    midpoint_x = (points[first, 1] + points[second, 1]) / 2
    midpoint_y = (points[first, 2] + points[second, 2]) / 2
    center_x = sum(@view points[:, 1]) / size(points, 1)
    center_y = sum(@view points[:, 2]) / size(points, 1)
    if vx * (midpoint_x - center_x) + vy * (midpoint_y - center_y) < 0
        vx, vy = -vx, -vy
    end
    projection = (midpoint_x - centre[1]) * vx + (midpoint_y - centre[2]) * vy
    distance = away + 2 * abs(projection)
    return (centre[1] + distance * vx, centre[2] + distance * vy)
end

function _qhull_delvor(points::AbstractMatrix, triangles::Matrix{Int})
    count = size(points, 1)
    triangle_count = size(triangles, 2)
    triangle_rows = permutedims(triangles)
    centres = Matrix{Float64}(undef, triangle_count, 2)
    determinants = Vector{Float64}(undef, triangle_count)
    for row in axes(triangle_rows, 1)
        a = points[triangle_rows[row, 1], :]
        u = points[triangle_rows[row, 2], :] .- a
        v = points[triangle_rows[row, 3], :] .- a
        determinant = u[1] * v[2] - u[2] * v[1]
        (determinant == 0 || !isfinite(determinant)) &&
            throw(ArgumentError("degenerate Delaunay triangle"))
        ru = (u[1]^2 + u[2]^2) / 2
        rv = (v[1]^2 + v[2]^2) / 2
        centres[row, 1] = a[1] + (ru * v[2] - u[2] * rv) / determinant
        centres[row, 2] = a[2] + (u[1] * rv - ru * v[1]) / determinant
        determinants[row] = determinant
    end
    all(isfinite, centres) ||
        throw(ArgumentError("non-finite Delaunay circumcentre"))

    sides = vcat(triangle_rows[:, [1, 2]],
                 triangle_rows[:, [2, 3]],
                 triangle_rows[:, [3, 1]])
    triangle_ids = repeat(collect(1:triangle_count), 3)
    side_ids = repeat([3, 1, 2], inner=triangle_count)
    lower = min.(sides[:, 1], sides[:, 2])
    upper = max.(sides[:, 1], sides[:, 2])
    order = sortperm(collect(eachindex(lower));
                     by=i -> (lower[i], upper[i]), alg=MergeSort)
    lower, upper = lower[order], upper[order]
    triangle_ids, side_ids = triangle_ids[order], side_ids[order]
    first = vcat(true, (lower[2:end] .!= lower[1:end-1]) .|
                     (upper[2:end] .!= upper[1:end-1]))
    starts = findall(first)
    counts = diff(vcat(starts, length(lower) + 1))
    any(counts .> 2) && throw(ArgumentError("an edge has more than two incident triangles"))
    endpoints = hcat(lower[starts], upper[starts])
    first_triangles = triangle_ids[starts]
    second_triangles = zeros(Int, length(starts))
    interior = counts .== 2
    second_triangles[interior] = triangle_ids[starts[interior] .+ 1]
    boundary = .!interior

    hull = _qhull_convex_hull(points)
    scale = max(maximum(points[:, 1]) - minimum(points[:, 1]),
                maximum(points[:, 2]) - minimum(points[:, 2]))
    for index in findall(boundary)
        p = points[endpoints[index, 1], :]
        d = points[endpoints[index, 2], :] .- p
        cross = d[1] .* (points[hull, 2] .- p[2]) .-
                d[2] .* (points[hull, 1] .- p[1])
        tolerance = 128 * eps(Float64) * scale * sqrt(sum(d .^ 2))
        if any(cross .> tolerance) && any(cross .< -tolerance)
            throw(ArgumentError("Delaunay boundary contains a non-supporting edge"))
        end
    end

    first_centres = centres[first_triangles, :]
    second_centres = Matrix{Float64}(undef, length(starts), 2)
    second_centres[interior, :] = centres[second_triangles[interior], :]
    away = scale
    for index in findall(boundary)
        second_centres[index, :] .= _dummycoor(
            points, endpoints[index, 1], endpoints[index, 2],
            (first_centres[index, 1], first_centres[index, 2]), away,
        )
    end
    mesh = hcat(endpoints,
                points[endpoints[:, 1], :],
                points[endpoints[:, 2], :],
                first_centres,
                second_centres,
                falses(length(starts)),
                Float64.(boundary))

    trlist = zeros(Int, triangle_count, 9)
    trlist[:, 1:3] .= triangle_rows
    arc_ids = Vector{Int}(undef, length(order))
    for (edge, start) in enumerate(starts)
        arc_ids[start:start + counts[edge] - 1] .= edge
    end
    for position in eachindex(order)
        trlist[triangle_ids[position], 6 + side_ids[position]] = arc_ids[position]
    end
    for edge in findall(interior)
        first_position = starts[edge]
        second_position = first_position + 1
        first_triangle = triangle_ids[first_position]
        second_triangle = triangle_ids[second_position]
        trlist[first_triangle, 3 + side_ids[first_position]] = second_triangle
        trlist[second_triangle, 3 + side_ids[second_position]] = first_triangle
    end

    radius = sqrt.(sum((centres .- points[triangle_rows[:, 1], :]) .^ 2; dims=2))[:]
    area = abs.(determinants) ./ 2
    u = points[triangle_rows[:, 2], :] .- points[triangle_rows[:, 1], :]
    v = points[triangle_rows[:, 3], :] .- points[triangle_rows[:, 1], :]
    perimeter = sqrt.(sum(u .^ 2; dims=2))[:] .+
                sqrt.(sum(v .^ 2; dims=2))[:] .+
                sqrt.(sum((u .- v) .^ 2; dims=2))[:]
    cclist = hcat(centres, radius, area, (2 .* area ./ perimeter) ./ radius)
    hull_ccw = reverse(hull)
    triangulation = (
        triangles=copy(triangles),
        hull=copy(hull_ccw),
        trlist=trlist,
        cclist=cclist,
        arcs=copy(endpoints),
        n=count,
        nt=triangle_count,
        narcs=size(endpoints, 1),
        nchull=length(hull_ccw),
    )
    return mesh, triangulation
end

"""Construct alphahull 3.0.1 Delaunay/Voronoi data using the Qhull backend."""
function delvor(x, y=nothing)
    points = _qhull_input_points(x, y)
    triangles = qhull_delaunay(points)
    mesh, triangulation = _qhull_delvor(points, triangles)
    return DelVor(points, mesh, triangulation)
end
