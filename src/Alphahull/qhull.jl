struct QhullError <: Exception
    code::Int
    message::String
end

Base.showerror(io::IO, error::QhullError) =
    print(io, "Qhull failed with code ", error.code, ": ", error.message)

const _QHULL_DELAUNARY_FLAGS = "qhull d Qt Qbb Qc Qz"

function _qhull_input_points(x, y=nothing)
    points = if isnothing(y)
        matrix = Matrix{Float64}(x)
        size(matrix, 2) == 2 || throw(ArgumentError("x must have two columns"))
        matrix
    else
        length(x) == length(y) || throw(ArgumentError("x and y must have equal length"))
        hcat(Float64.(x), Float64.(y))
    end
    size(points, 1) >= 3 || throw(ArgumentError("at least three points are required"))
    all(isfinite, points) || throw(ArgumentError("coordinates must be finite"))
    seen = Set{NTuple{2,Float64}}()
    sizehint!(seen, size(points, 1))
    for index in axes(points, 1)
        point = (points[index, 1], points[index, 2])
        point in seen && throw(ArgumentError("duplicate points are not supported"))
        push!(seen, point)
    end
    return points
end

function _with_qhull(function_)
    qh = MiniQhull.new_qhull_handler()
    qh == C_NULL && error("Qhull handler allocation failed")
    free_code = Ref{Cint}(0)
    result = try
        function_(qh)
    finally
        free_code[] = MiniQhull.delaunay_free(qh)
    end
    free_code[] == 0 || throw(QhullError(Int(free_code[]), "failed to free Qhull handler"))
    return result
end

function _qhull_error(code)
    return QhullError(Int(code), "Delaunay triangulation failed")
end

"""
    qhull_delaunay(x, y=nothing) -> Matrix{Int}

Compute a two-dimensional Delaunay triangulation with the same Qhull flags,
input centering, and one-based indices as R `geometry::delaunayn()` used by
alphahull 3.0.1. The returned matrix has size `(3, ntriangles)`. Exactly three
non-collinear points use R 3.0.1's direct `1:3` triangle. Native Qhull handlers
are released on both success and failure.
"""
function qhull_delaunay(x, y=nothing)
    points = _qhull_input_points(x, y)
    count = size(points, 1)
    if count == 3
        u = points[2, :] .- points[1, :]
        v = points[3, :] .- points[1, :]
        determinant = u[1] * v[2] - u[2] * v[1]
        (determinant == 0 || !isfinite(determinant)) &&
            throw(ArgumentError("points must not be collinear"))
        return reshape(Int[1, 2, 3], 3, 1)
    end

    # R alphahull 3.0.1 centers each coordinate before calling Qhull.
    centered = points .- (sum(points; dims=1) ./ count)
    return _with_qhull() do qh
        numcells = Ref{Int32}(0)
        code = MiniQhull.delaunay_init_and_compute(
            qh, Int32(2), Int32(count), permutedims(centered), numcells,
            _QHULL_DELAUNARY_FLAGS,
        )
        code == 0 || throw(_qhull_error(code))
        numcells[] >= 0 || throw(_qhull_error(numcells[]))
        cells = Matrix{Int32}(undef, 3, numcells[])
        code = MiniQhull.delaunay_fill_cells(qh, Int32(2), numcells[], cells)
        code == 0 || throw(_qhull_error(code))
        triangles = Matrix{Int}(cells)
        all(index -> 1 <= index <= count, triangles) ||
            throw(ArgumentError("Qhull returned an invalid point index"))
        length(unique(vec(triangles))) == count ||
            throw(ArgumentError("Qhull triangulation omits input points"))
        return triangles
    end
end
