# Validate Monte Carlo Configuration

Runs
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md)
(`strict_mode = FALSE`, so out-of-range numbers are warnings while wrong
types/choices and missing required keys are errors) over
`distribution_type`, `max_depth` (10-1000), `min_quality_score`,
`min_success_rate`, `outlier_threshold` (1-5), `max_outlier_rate`,
`error_recovery_action`, `normalization_method`, and
`correlation_fallback`; the optional keys `vertical_correlation_method`
and `vertical_correlation_gating` are checked only when present. A
large-`n_realizations` warning is added only if the config has an
explicit `parallel = FALSE` entry.

## Usage

``` r
validate_monte_carlo_config(
  config,
  n_realizations,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- config:

  Configuration to validate (nested under `monte_carlo` or flat)

- n_realizations:

  Number of realizations (for validation)

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`list(valid, errors, warnings, corrected_parameters)` (from
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md))
