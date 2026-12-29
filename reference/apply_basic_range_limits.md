# Apply Basic Range Limits

Applies property-specific range constraints.

## Usage

``` r
apply_basic_range_limits(values, property_name, is_organic = NULL)
```

## Arguments

- values:

  Numeric vector

- property_name:

  Property name

- is_organic:

  Optional logical vector (same length as `values`) marking
  organic-material horizons (see
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)).
  Those rows get relaxed limits: for `dbovendry`/`dbthirdbar` a much
  lower floor (`ORGANIC_BULK_DENSITY_FLOOR`) instead of the mineral-soil
  `0.3` (real organic-material bulk density commonly runs 0.1-0.25
  g/cm^3), and for `wthirdbar`, `wfifteenbar`, `awc`, `cec7`, `cec82`
  and `ecec` a higher ceiling (`ORGANIC_WTHIRDBAR_CEILING`,
  `ORGANIC_WFIFTEENBAR_CEILING`, `ORGANIC_AWC_CEILING`,
  `ORGANIC_CEC_CEILING`).

## Value

Constrained values
