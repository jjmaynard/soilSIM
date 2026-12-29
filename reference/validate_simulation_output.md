# Validate Simulation Output

Checks the array dimensions, then per property the finite-value rate
(`min_success_rate`) and IQR-outlier rate (`outlier_threshold`,
`max_outlier_rate`), and an overall success rate (finite values / all
values); `valid` is `FALSE` when the overall rate is below
`min_success_rate`.

## Usage

``` r
validate_simulation_output(
  simulation_results,
  properties,
  config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_results:

  Simulation results array

- properties:

  Property names

- config:

  Configuration settings

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`list(valid, success_rate, property_validation, quality_metrics, issues)`
