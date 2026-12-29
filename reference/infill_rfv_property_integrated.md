# Infill Rock Fragment Volume

Specialized rock-fragment-volume infilling. Organic-material rows (see
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md))
with a missing `rfv_r` get a near-zero estimate up front (`rfv_r = 0.5`,
`rfv_l = 0`, `rfv_h = 3`; tag `rfv:related_organic_near_zero`). Every
other suitable, in-depth row goes through
[`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
(which keeps an exact zero as `0/0/0`), then `_l`/`_h` gaps are filled
by the generic range infilling. Suitability uses the existing
`unsuitable_horizon` column if present, otherwise
`is_unsuitable(exclude_organic = TRUE)`.

## Usage

``` r
infill_rfv_property_integrated(
  df,
  max_depth = DEFAULT_MAX_DEPTH_CM,
  verbose = FALSE
)
```

## Arguments

- df:

  Input data frame

- max_depth:

  Maximum depth for processing

- verbose:

  Whether to provide progress messages

## Value

Data frame with infilled RFV values
