# Default Property-Name Mapping

Mapping used by
[`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md).
`"ssurgo"` returns the first seven entries of the canonical synonym
table (`claytotal_r`, `sandtotal_r`, `silttotal_r`, `dbovendry_r`,
`ph1to1h2o_r`, `om_r`, `cec7_r`); `"nrcs"` returns a small list keyed by
`clay_pct`, `sand_pct`, `silt_pct`, `bulk_density`, `pH`,
`organic_matter`, `cec`.

## Usage

``` r
get_default_property_mapping(standard)
```

## Arguments

- standard:

  `"ssurgo"` or `"nrcs"`; anything else is an error.

## Value

Named list: canonical name -\> character vector of source names in
priority order.
