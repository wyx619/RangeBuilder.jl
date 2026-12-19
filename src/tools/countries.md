# Country lookup data

`countries.jls` is a Julia `Serialization` payload derived from the internal
`R/sysdata.rda` data shipped with **R rangeBuilder 2.2**:

- `world_points`: 108,540 longitude/latitude representative points.
- `world_point_countries`: the country label vector for each representative point.
- `country_list`: canonical country names and their accepted aliases.

These data preserve R's `closestCountry` nearest-representative-point behavior;
they are not an exact country-boundary intersection. `flipSign` uses the
accepted country names and RangeBuilder's bundled Natural Earth land geometry
for candidate filtering, not R's `worldRaster`.

Upstream source: https://github.com/ptitle/rangeBuilder (version 2.2).
The R package is licensed under GPL (>= 3); retain this attribution when
redistributing the derived data.

To regenerate the intermediate CSV files and the Julia payload:

```sh
Rscript R/tools/export_rangebuilder_country_data.R OUTPUT_DIRECTORY
julia --project=. R/tools/build_countries_jls.jl OUTPUT_DIRECTORY
```
