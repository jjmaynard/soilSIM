# Diagnose Distribution Fidelity

For each property in `simulation_metadata$distribution_parameters`,
compares the simulated values with the fitted distribution (two-sample
KS test, mean/variance and 10/50/90th percentile differences) and
reports the IQR outlier share.

## Usage

``` r
diagnose_distribution_fidelity(
  simulation_data,
  simulation_metadata,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_data:

  Simulation results (long data frame).

- simulation_metadata:

  Metadata with `distribution_parameters[[prop]]` = `list(family, fit)`.

- criteria:

  Distribution criteria; default `ks_test_alpha = 0.05`,
  `moment_tolerance = 0.1`, `quantile_tolerance = 0.05` (optional
  `outlier_threshold`, default 0.05).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `distribution_tests`, `moment_comparisons`,
`quantile_comparisons`, `outlier_assessment` (all empty when no
`distribution_parameters` are supplied).
