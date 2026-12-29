# Diagnose Cholesky Decomposition

Attempts a Cholesky decomposition of every matrix in
`correlation_matrices` and measures the reconstruction error.

## Usage

``` r
diagnose_cholesky(
  correlation_matrices,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- correlation_matrices:

  Named list; non-matrix entries are skipped.

- criteria:

  Cholesky criteria; default `reconstruction_tolerance = 1e-10` (used),
  `condition_number_threshold = 1e12` and `eigenvalue_threshold = 1e-8`
  (unused).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `decomposition_quality` (per matrix), and the never-populated
`numerical_stability` and `reconstruction_accuracy`.
