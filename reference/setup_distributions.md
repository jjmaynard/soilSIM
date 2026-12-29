# Setup Distributions

Validates each horizon/property fit
([`validate_distribution_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_parameters.md)),
wraps valid ones with `create_distribution_config()`, and substitutes a
`create_fallback_distribution()` entry for invalid ones, then summarizes
counts by family. The result is reported as `$distribution_setup` of
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md);
the draws themselves are generated from `simulation_params`, not from
this object.

## Usage

``` r
setup_distributions(
  simulation_params,
  properties,
  config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_params:

  List of simulation parameters by horizon

- properties:

  Character vector of property names

- config:

  Configuration settings

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`list(distributions, summary_stats, validation_results, configuration)`
