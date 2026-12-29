# Realistic property ranges

Static table used by the range and horizon checks. Its names
(`clay_total`, `sand_total`, `silt_total`, `ph`, `bulk_density`,
`water_retention_third_bar`, `water_retention_15_bar`, `om`, `cec`,
`rfv`) are not the SSURGO `_r` column names, so a check only matches
data whose columns use these exact names.

## Usage

``` r
get_realistic_property_ranges()
```

## Value

Named list of `list(min =, max =)`.
