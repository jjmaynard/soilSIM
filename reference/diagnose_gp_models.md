# Diagnose GP Model Workflow

Runs four guarded checks on a fitted GP depth-model set: training
performance, prediction smoothness, depth-trend realism and k-fold
cross-validation. Only properties whose model `type` is
`"stratified_grouped"` are assessed.

## Usage

``` r
diagnose_gp_models(
  gp_models,
  training_data,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- gp_models:

  GP models from
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md).

- training_data:

  Original training data (`cokey`, `hzdept_r` and one column per
  property); may be `NULL`.

- config:

  GP validation configuration; `NULL` uses `default_config("gp_models")`
  (the full default configuration). Optional keys:
  `data_quality_thresholds`, `performance_criteria`,
  `prediction_criteria`, `realism_criteria`, `cv_criteria`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `model_performance`, `prediction_quality`,
`depth_trend_realism`, `cross_validation`, `training_data_quality`.
