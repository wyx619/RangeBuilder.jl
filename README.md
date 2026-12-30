# RangeBuilder.jl

RangeBuilder.jl is a high-performance Julia package for alpha-hull geometry, species range construction, and spatial richness analysis. Its alpha-hull kernel uses Qhull through MiniQhull.jl.

## Install

```julia
using Pkg
Pkg.add(PackageSpec(
    url="https://github.com/wyx619/RangeBuilder.jl",
    rev="NativeJulia",
))
```

## Quick start

```julia
using RangeBuilder

points = [
    116.0 39.0
    116.5 39.0
    116.4 39.4
    116.1 39.3
]

hull = ahull(points; alpha=0.7)
polygon = ah2polygon(hull)
inside = inahull(hull, [116.2 39.2; 118.0 40.0])

range = getDynamicAlphaHull(
    points;
    fraction=0.95,
    partCount=3,
    buff=1_000,
    clipToCoast=:terrestrial,
)

range.alpha
range.hull
```

Coordinates are supplied as an `n x 2` matrix in `(longitude, latitude)` order. `buff` is measured in metres. The result contains a GeoInterface-compatible polygon or multipolygon and the selected alpha label.

## Performance

RangeBuilder uses Qhull triangulation for alpha-hull construction. Dynamic
alpha search reuses a successful triangulation within the same search, with
recovery paths for duplicate points and degenerate geometry. Recovery may
randomly shuffle rows, but never perturbs coordinates; results for degenerate
inputs can therefore vary between calls.

The range workflow is optimized around the remaining spatial hotspots:

- a CEA prepared-land `covers` check skips S2 overlay for fully terrestrial ranges;
- coastal ranges query a thread-local land-component `STRtree` before local S2 overlay, with automatic fallback to global S2 where required for safety;
- workers reuse PROJ, GEOS, S2, and grid spatial-index resources.

On the Rosales reference input (1,668,820 rows; 965,573 standardized records;
9,263 species), the bundled workflow completed **9,263/9,263** species
successfully with 8 Julia threads: `build_ranges=86.162 s`, total elapsed time
`94.015 s`.

## Dynamic range API

```julia
range = getDynamicAlphaHull(
    points;
    fraction=0.95,
    partCount=3,
    initialAlpha=2,
    alphaIncrement=1,
    alphaCap=400,
    buff=10_000,
    clipToCoast=:terrestrial,
)
```

`clipToCoast` accepts `:no`, `:terrestrial`, or `:aquatic`. The dynamic search proceeds within each species; independent species can be scheduled with Julia threads.

## S2 coast semantics

Accepted ranges are buffered in Equal Earth and then converted to WGS84 for the final geographic coast overlay. `S2Geography.jl` performs the terrestrial or aquatic intersection using Google S2 semantics, handling great-circle boundaries, antimeridian crossings and multi-component output.

The S2 overlay is deliberately limited to final coast clipping. The high-frequency alpha validity and occurrence-coverage checks use the lighter GeometryOps spherical predicates, while the dedicated spherical convex-hull implementation is used for the MCH fallback.

## Antimeridian handling

Dynamic alpha search unwraps longitudes across the largest circular gap before
Delaunay/alpha construction. Generated polygons are split at `±180°` before
Equal Earth or CEA projection, buffering, and coast clipping. This prevents a
local Beringia or Wrangel Island range from becoming a world-circling band.
Coverage is counted by unique occurrence points, and polygon parts separated
only by the antimeridian are treated as one logical part for `partCount`.

## Bundled spatial data

The package bundles Natural Earth 1:50m land data for offline coast clipping and land filtering. The one-degree grid used by the optional range-building workflow is also bundled as an internal Julia Serialization (`.jls`) resource.

## Multiple species and richness

The package also includes a bundled multi-species range workflow.
It accepts a `DataFrame` occurrence table (read one with `CSV.read(path, DataFrame)`):

```julia
context = prepare_workflow_context()
input = standardize_occurrences(
    df1;
    species=:Accepted_species,
    longitude=:mylongitude,
    latitude=:mylatitude,
    family=:Accepted_family,
    order=nothing,
)
result = build_species_ranges(input, context; workers=8)
```

`standardize_occurrences` rounds longitude and latitude before de-duplication.
The default is two decimal places; set `coordinate_digits=1` (or any other
non-negative integer) to choose a different precision. De-duplication uses
`(species, rounded_longitude, rounded_latitude)`, and the rounded coordinates
are passed to the range calculation. `source_rows` records the original row
index of the first row retained for each rounded coordinate.

It uses the bundled one-degree grid and Natural Earth land data, with prepared
CEA land checks, regional S2 candidate caching, and safe global S2 fallback.
Each `SpeciesRangeResult` retains collapsed metadata and the source row indices
from the standardized input. The workflow does not perform file I/O; use the
application's table reader and writer around this API.
See [`src/workflow/README.md`](src/workflow/README.md) for the workflow API.

```julia
ranges = (
    species_a=ah2polygon(ahull(points; alpha=0.7)),
    species_b=ah2polygon(ahull(points .+ [0.5 0.5]; alpha=0.7)),
)

stack = rasterStackFromPolyList(ranges; resolution=0.2)
richness = speciesRichness(stack)
```

`rasterStackFromPolyList` returns a `Rasters.RasterStack`; `speciesRichness` reduces it to per-cell species counts. The package does not include a plotting backend.

## Coordinate quality and country lookup

Three R-compatible helpers are available for checking occurrence records:

```julia
closestCountry([116.2, 39.2])          # "CHINA"
coordError(["116.20", "39.20"])       # uncertainty in metres
flipSign([-4.28, -39.98], "Spain")     # try corrected signs
```

`closestCountry` uses the nearest of 108,540 bundled representative points,
matching R's approximate behavior rather than exact country-boundary
containment. Border points can return multiple country names; ocean points
return the nearest representative country regardless of distance.
`coordError` infers uncertainty from coordinate decimal places, so character
input should be used when trailing zeroes carry precision information.
`flipSign` tries sign changes and longitude/latitude swaps, checking the supplied
country and reusing the bundled Natural Earth land geometry for candidate
filtering. These functions are independent of `standardizeCountry`, raster
legends, and color helpers, which are intentionally not included.

## External plotting

Polygon outputs implement GeoInterface and can be plotted by the application that owns the display stack. For example, an application may install `CairoMakie` and `GeoMakie` and pass `range.hull` to `poly!`. Keeping plotting external avoids forcing a graphics backend on batch and server environments.
