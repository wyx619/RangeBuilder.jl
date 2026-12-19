const _country_data_path = normpath(joinpath(@__DIR__, "..", "tools", "countries.jls"))
const _country_data_lock = ReentrantLock()

struct CountryLookup
    points::Matrix{Float64}
    countries::Vector{Vector{String}}
    country_list::Dict{String,Vector{String}}
    bins::Dict{Tuple{Int,Int},Vector{Int}}
end

const _country_data_cache = Ref{Union{Nothing,CountryLookup}}(nothing)

function CountryLookup(payload)
    points = Matrix{Float64}(payload["world_points"])
    countries = Vector{String}[String.(value) for value in payload["world_point_countries"]]
    country_list = Dict{String,Vector{String}}(
        canonical => String.(aliases)
        for (canonical, aliases) in payload["country_list"]
    )
    size(points, 1) == length(countries) ||
        throw(ArgumentError("country points and labels have different lengths"))
    bins = Dict{Tuple{Int,Int},Vector{Int}}()
    for index in axes(points, 1)
        longitude, latitude = points[index, :]
        key = (floor(Int, longitude), floor(Int, latitude))
        push!(get!(bins, key, Int[]), index)
    end
    return CountryLookup(points, countries, country_list, bins)
end

function _country_data()
    return lock(_country_data_lock) do
        if isnothing(_country_data_cache[])
            isfile(_country_data_path) ||
                throw(ArgumentError("bundled country data is missing: $_country_data_path"))
            _country_data_cache[] = CountryLookup(deserialize(_country_data_path))
        end
        _country_data_cache[]
    end
end

function _nearest_country_point(data::CountryLookup, longitude::Float64, latitude::Float64)
    center = (floor(Int, longitude), floor(Int, latitude))
    best_index, best_distance = 0, Inf
    # Search expanding squares. Any unvisited cell is at least radius + 1
    # degrees away in one coordinate, so the lower bound proves exactness.
    for radius in 0:360
        xmin, xmax = center[1] - radius, center[1] + radius
        ymin, ymax = center[2] - radius, center[2] + radius
        for x in xmin:xmax, y in ymin:ymax
            indices = get(data.bins, (x, y), nothing)
            isnothing(indices) && continue
            for index in indices
                dx = longitude - data.points[index, 1]
                dy = latitude - data.points[index, 2]
                distance = dx * dx + dy * dy
                if distance < best_distance ||
                   (distance == best_distance && (best_index == 0 || index < best_index))
                    best_index, best_distance = index, distance
                end
            end
        end
        (radius > 0 && best_distance < radius^2) && break
    end
    best_index == 0 && error("country lookup contains no representative points")
    return best_index
end

"""
    closestCountry(pt; crs=4326, coordHeaders=(1, 2))

Return the country or countries associated with the nearest bundled
representative point. A single unambiguous point returns a country-name string;
multiple countries return a string vector. Multiple input points return a
vector of country vectors. This preserves R rangeBuilder's approximate
nearest-point behavior, not exact country-boundary containment. Distances use
ordinary longitude/latitude degrees, as in the R implementation.
"""
function closestCountry(pt; crs=4326, coordHeaders=(1, 2))
    points = _range_land_coordinates(pt; coordHeaders)
    all(isfinite, points) || throw(ArgumentError("coordinates must be finite"))
    if !_is_lonlat_crs(crs)
        projected = similar(points)
        for index in axes(points, 1)
            point = GeoInterface.Wrappers.Point(points[index, 1], points[index, 2]; crs)
            geographic = GeometryOps.reproject(point; source_crs=_proj_crs(crs),
                                               target_crs="EPSG:4326")
            projected[index, 1] = GeoInterface.x(geographic)
            projected[index, 2] = GeoInterface.y(geographic)
        end
        points = projected
    end
    all(-180 .<= points[:, 1] .<= 180) && all(-90 .<= points[:, 2] .<= 90) ||
        throw(ArgumentError("longitude/latitude coordinates are out of range"))
    data = _country_data()
    labels = Vector{String}[]
    for index in axes(points, 1)
        nearest = _nearest_country_point(data, points[index, 1], points[index, 2])
        push!(labels, data.countries[nearest])
    end
    if length(labels) == 1
        countries = only(labels)
        return length(countries) == 1 ? only(countries) : countries
    end
    return labels
end

function _coordinate_string(value)
    value === missing && return nothing
    if value isa Real
        isfinite(value) || return nothing
        text = string(value)
        # R's numeric-to-character conversion drops a trailing `.0`.
        return replace(text, r"\.0$" => "")
    end
    text = strip(String(value))
    isempty(text) && return nothing
    return text
end

function _coord_error_from_strings(longitude, latitude)
    pattern = r"^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$"
    long_match = match(pattern, longitude)
    lat_match = match(pattern, latitude)
    (isnothing(long_match) || isnothing(lat_match)) && return missing
    long_value = tryparse(Float64, longitude)
    lat_value = tryparse(Float64, latitude)
    (isnothing(long_value) || isnothing(lat_value)) && return missing
    (-180 <= long_value <= 180 && -90 <= lat_value <= 90) || return missing
    long_exponent = isnothing(long_match[4]) ? 0 : parse(Int, long_match[4])
    lat_exponent = isnothing(lat_match[4]) ? 0 : parse(Int, lat_match[4])
    long_fraction = something(long_match[3], "")
    lat_fraction = something(lat_match[3], "")
    long_places = max(length(long_fraction) - long_exponent, 0)
    lat_places = max(length(lat_fraction) - lat_exponent, 0)
    places = max(long_places, lat_places)
    # R appends a final 0/9: the upper corner advances by 0.9 of one unit.
    delta = 0.9 * 10.0^(-places)
    distance = Proj.geod_inverse(
        Proj.geod_geodesic(6_378_137.0, 1 / 298.257223563),
        lat_value, long_value, lat_value + delta, long_value + delta,
    )[1]
    return distance
end

function _coord_error_row(longitude, latitude)
    long_text = _coordinate_string(longitude)
    lat_text = _coordinate_string(latitude)
    (isnothing(long_text) || isnothing(lat_text)) && return missing
    return _coord_error_from_strings(long_text, lat_text)
end

"""
    coordError(coords; coordHeaders=(1, 2), nthreads=1)

Estimate coordinate uncertainty in metres from the number of decimal places
in each longitude/latitude pair. Character input preserves trailing zeroes;
numeric input uses its printed decimal representation. Invalid coordinates
return `missing`. `nthreads` is accepted for R API compatibility.
"""
function coordError(coords; coordHeaders=(1, 2), nthreads::Integer=1)
    nthreads >= 1 || throw(ArgumentError("nthreads must be positive"))
    if coords isa AbstractVector
        length(coords) == 2 || throw(ArgumentError("coordinate vectors must have length two"))
        return _coord_error_row(coords[1], coords[2])
    end
    rows = if coords isa AbstractMatrix
        size(coords, 2) == 2 || throw(ArgumentError("coordinate matrices must have two columns"))
        eachrow(coords)
    elseif coords isa DataFrames.DataFrame || coords isa NamedTuple
        headers = Symbol.(coordHeaders)
        length(headers) == 2 || throw(ArgumentError("coordHeaders must select two columns"))
        all(header -> hasproperty(coords, header), headers) ||
            throw(ArgumentError("input does not provide the requested coordinate columns"))
        length(coords[!, headers[1]]) == length(coords[!, headers[2]]) ||
            throw(ArgumentError("coordinate columns must have equal length"))
        zip(coords[!, headers[1]], coords[!, headers[2]])
    else
        throw(ArgumentError("coords must be a vector, matrix, DataFrame, or named tuple"))
    end
    return Union{Missing,Float64}[_coord_error_row(row[1], row[2]) for row in rows]
end

function _canonical_country(country, data::CountryLookup)
    name = uppercase(strip(string(country)))
    haskey(data.country_list, name) && return name
    for (canonical, aliases) in data.country_list
        name in aliases && return canonical
    end
    throw(ArgumentError("country is not recognized: $country"))
end

function _country_coordinate_is_valid(coordinate, crs)
    _is_lonlat_crs(crs) && return -90 <= coordinate[2] <= 90
    lower = GeoInterface.Wrappers.Point(-180.0, -90.0; crs)
    upper = GeoInterface.Wrappers.Point(180.0, 90.0; crs)
    lower = GeometryOps.reproject(lower; source_crs="EPSG:4326",
                                  target_crs=_proj_crs(crs))
    upper = GeometryOps.reproject(upper; source_crs="EPSG:4326",
                                  target_crs=_proj_crs(crs))
    return min(GeoInterface.y(lower), GeoInterface.y(upper)) <= coordinate[2] <=
           max(GeoInterface.y(lower), GeoInterface.y(upper))
end

"""
    flipSign(coordVec, country; returnMultiple=false, filterByLand=true,
             crs=4326, coordHeaders=(1, 2))

Try sign changes and longitude/latitude swaps to match an occurrence's country.
Returns `(matched, newcoords)`. Candidate land filtering reuses RangeBuilder's
bundled Natural Earth geometry, not R's `worldRaster`.
"""
function flipSign(coordVec, country; returnMultiple::Bool=false,
                  filterByLand::Bool=true, crs=4326, coordHeaders=(1, 2))
    original = _range_land_coordinates(coordVec; coordHeaders)
    size(original, 1) == 1 || throw(ArgumentError("flipSign requires exactly one coordinate"))
    all(isfinite, original) || throw(ArgumentError("coordinates must be finite"))
    longitude, latitude = original[1, :]
    data = _country_data()
    target = _canonical_country(country, data)
    current = closestCountry([longitude latitude]; crs)
    if target == current || (current isa AbstractVector && target in current)
        return (matched=true, newcoords=copy(original))
    end

    candidates = [[x, y] for (x, y) in (
        (-longitude, latitude),
        (longitude, -latitude),
        (latitude, longitude),
        (-latitude, longitude),
        (latitude, -longitude),
        (-longitude, -latitude),
        (-latitude, -longitude),
    )]
    valid = [_country_coordinate_is_valid(candidate, crs) for candidate in candidates]
    candidates = [candidate for (candidate, keep) in zip(candidates, valid) if keep]
    candidates = isempty(candidates) ? zeros(Float64, 0, 2) :
                permutedims(hcat(candidates...))
    if filterByLand && !isempty(candidates)
        on_land = RangeBuilder.filterByLand(candidates; crs)
        candidates = candidates[coalesce.(on_land, false), :]
    end
    isempty(candidates) && return (matched=false, newcoords=nothing)

    countries = closestCountry(candidates; crs)
    matched = findall(country -> target == country ||
                      (country isa AbstractVector && target in country), countries)
    isempty(matched) && return (matched=false, newcoords=nothing)
    newcoords = candidates[matched, :]
    if !returnMultiple && size(newcoords, 1) == 2
        for index in axes(newcoords, 1)
            sign_only = (newcoords[index, 1] == -longitude && newcoords[index, 2] == latitude) ||
                        (newcoords[index, 1] == longitude && newcoords[index, 2] == -latitude)
            sign_only && (newcoords = reshape(newcoords[index, :], 1, 2); break)
        end
    end
    return (matched=true, newcoords=newcoords)
end
