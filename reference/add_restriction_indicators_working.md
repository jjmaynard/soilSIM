# Add Restriction Indicators

Derives restriction/suitability indicator columns from the restriction
(`reskind`, `resdept_*`), texture (`texcl`, `lieutex`) and horizon-name
(`hzname`, `desgnmaster`) fields, then sets `unsuitable_horizon` from
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
with its default `exclude_organic = FALSE`, so organic (O) horizons are
flagged unsuitable at this stage (the infilling stage recomputes the
flag with `exclude_organic = TRUE`). Requires the columns the
`include_restrictions = TRUE` query returns.

## Usage

``` r
add_restriction_indicators_working(ssurgo_data, verbose = FALSE)
```

## Arguments

- ssurgo_data:

  SSURGO data frame with restriction data

- verbose:

  Logical; provide progress messages

## Value

`ssurgo_data` with added columns `missing_required_properties`,
`restriction_top`, `hz_below_restriction`, `has_reskind_restriction`,
`is_cemented`, `horizon_suggests_restriction`, `organic_horizon`,
`texture_suggests_restriction`, `is_potentially_restrictive` and
`unsuitable_horizon`.
