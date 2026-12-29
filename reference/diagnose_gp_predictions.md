# Diagnose GP Predictions

Measures the smoothness of each GP model's predicted depth curve (one
minus the normalized mean absolute second difference).

## Usage

``` r
diagnose_gp_predictions(
  gp_models,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- gp_models:

  GP models.

- criteria:

  Prediction criteria; default `test_depths = seq(0, 150, by = 10)`,
  `uncertainty_threshold = 0.5` (unused), `smoothness_criteria = 0.1`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `prediction_smoothness` (property -\> group), and the
never-populated `uncertainty_assessment` and `extrapolation_behavior`.
