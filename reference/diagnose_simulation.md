# Diagnose Monte Carlo Simulation Quality

Runs four guarded assessments on Monte Carlo output: batch-mean
convergence, coverage of the original data, distribution fidelity
against the fitted distributions, and
[`generate_simulation_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_simulation_diagnostics.md).
Step results are stored as `convergence_assessment`,
`coverage_assessment`, `distribution_assessment` and
`diagnostics_assessment`; a failing step becomes
`list(validation_failed = TRUE, error = <msg>)`.

## Usage

``` r
diagnose_simulation(
  monte_carlo_results,
  original_data = NULL,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- monte_carlo_results:

  List with `simulation_data` (long data frame with `cokey`,
  `simulation_number`), `metadata` (`properties`,
  `distribution_parameters`) and `correlation_structure`.

- original_data:

  Original SSURGO data for comparison.

- config:

  Monte Carlo validation configuration; `NULL` uses
  `default_config("monte_carlo")` (the full default configuration; its
  keys do not define the criteria below, so built-in defaults apply).
  Optional keys: `data_quality_thresholds`, `convergence_criteria`,
  `coverage_criteria`, `distribution_criteria`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `convergence_assessment`, `coverage_assessment`,
`distribution_assessment`, `diagnostics_assessment`, `data_quality` (and
the empty scaffold slots `distribution_fidelity` and
`simulation_diagnostics`).
