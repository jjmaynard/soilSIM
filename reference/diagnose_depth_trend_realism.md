# Diagnose Depth Trend Realism

Predicts each GP model's depth trend and checks monotonicity and
plausible value ranges.

## Usage

``` r
diagnose_depth_trend_realism(
  gp_models,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- gp_models:

  GP models.

- criteria:

  Realism criteria; default `test_depths = seq(0, 200, by = 5)`,
  `realistic_ranges = get_realistic_property_ranges()`,
  `monotonicity_tolerance` and `gradient_limits` (both unused).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `trend_predictions` (per property/group assessment; the raw
predictions are not kept), `realism_assessment` (never populated) and
`constraint_violations`.
