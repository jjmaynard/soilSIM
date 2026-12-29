# Diagnose Correlation Structures

Runs four guarded checks: matrix quality, preservation of the
correlation structure in the simulated data, within-depth-bin
correlations, and Cholesky decomposability. Step results are stored
under `matrix_quality`, `preservation`, `depth_specific` and `cholesky`.

## Usage

``` r
diagnose_correlation_structures(
  correlation_matrices,
  simulation_data,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- correlation_matrices:

  List of correlation matrices; a `global_correlation_matrix` entry
  enables the preservation check, every matrix entry is checked for
  quality and Cholesky decomposition.

- simulation_data:

  Final simulation data (long data frame with `cokey`,
  `simulation_number`, `hzdept_r`).

- config:

  Correlation configuration; `NULL` uses `default_config("correlation")`
  (the full default configuration). Optional keys: `matrix_criteria`,
  `preservation_criteria`, `depth_criteria`, `cholesky_criteria`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `matrix_quality`, `preservation`, `depth_specific`,
`cholesky`, `data_quality` (and the empty scaffold slots
`preservation_assessment`, `depth_specific_validation`,
`cholesky_validation`).
