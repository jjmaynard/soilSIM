# Diagnose GP Model Performance

Training RMSE and derived R-squared for each property/group GP model,
plus overall means.

## Usage

``` r
diagnose_gp_performance(
  gp_models,
  training_data,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- gp_models:

  GP models.

- training_data:

  Training data (unused).

- criteria:

  Performance criteria; default `max_training_rmse = 0.5`,
  `min_r_squared = 0.6`, `max_condition_number = 1e12` (unused).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `individual_model_performance` (property -\> group) and
`overall_performance`.
