# Diagnose Correlation Preservation

Compares the simulated data's Pearson correlation matrix with the
original global correlation matrix on the shared properties, then
repeats the comparison within up to five distinct `hzdept_r` depths
(first five in order of appearance, each with at least
`min_samples_for_validation` rows), always against the global original
matrix.

## Usage

``` r
diagnose_correlation_preservation(
  original_correlations,
  simulation_data,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- original_correlations:

  List with a `global_correlation_matrix` entry.

- simulation_data:

  Final simulation data.

- criteria:

  Preservation criteria; default `max_correlation_difference = 0.1`
  (unused), `correlation_rmse_threshold = 0.05` (unused),
  `min_samples_for_validation = 30`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `overall_preservation` (max/mean difference and RMSE),
`depth_specific_preservation` (keyed by depth) and
`property_specific_preservation` (never populated).
