# Is This Horizon Organic Material?

Shorthand for `classify_horizon_material(...) == "organic"`, used
throughout the SSURGO infill pipeline wherever a plain logical organic
mask is more convenient than the full 3-level classification. See
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
for the classification rule.

## Usage

``` r
is_organic_material(
  data,
  hzname_col = "hzname",
  om_col = "om_r",
  om_threshold = ORGANIC_MATERIAL_OM_THRESHOLD
)
```

## Arguments

- data:

  Soil horizon data frame.

- hzname_col:

  Column with horizon designations (default `"hzname"`).

- om_col:

  Column with organic-matter percent (default `"om_r"`); ignored if
  absent.

- om_threshold:

  Compositional cutoff in percent organic matter (default `20`, the
  package constant `ORGANIC_MATERIAL_OM_THRESHOLD`).

## Value

Logical vector, same length as `nrow(data)`.
