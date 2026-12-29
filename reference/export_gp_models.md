# Save a Fitted GP Model Set to an RDS File

Writes `list(models, export_metadata)` with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html). Unless
`include_training_data = TRUE`, the aggregated `training_data` of every
stratified group model is removed to shrink the file.

## Usage

``` r
export_gp_models(gp_models, output_path, include_training_data = FALSE)
```

## Arguments

- gp_models:

  Output of
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md).

- output_path:

  File path to write.

- include_training_data:

  Keep each group's training data (default `FALSE`).

## Value

`TRUE` on success, `FALSE` (with a warning) on failure.
