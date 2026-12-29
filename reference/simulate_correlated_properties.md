# Simulate Correlated Properties

Core Gaussian-copula simulation kernel. The correlation matrix (identity
when `NULL`) is made positive definite with
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
and checked with
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
(invalid -\> WARN and identity), then Cholesky-factored once. For each
horizon independently, uniform draws are turned into correlated normals
([`qnorm()`](https://rdrr.io/r/stats/Normal.html), `chol` product), back
to correlated uniforms
([`pnorm()`](https://rdrr.io/r/stats/Normal.html)), and mapped through
each property's own fitted quantile function with
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md).
A property with no fitted parameters for a horizon is `NA` there. Uses
the global RNG.

## Usage

``` r
simulate_correlated_properties(
  simulation_params,
  correlation_matrix,
  n_realizations,
  properties,
  config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_params:

  List containing simulation parameters for each horizon (each element a
  named list of `list(family, fit, source)` per property)

- correlation_matrix:

  Correlation matrix for the properties (identity if `NULL`)

- n_realizations:

  Number of realizations to generate

- properties:

  Character vector of property names (dimension order of the result and
  of `correlation_matrix`)

- config:

  Configuration settings (only passed to the finite-value check; each
  property's family travels with its own fitted parameters)

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

Array of simulated values, dimensioned horizons by properties by
realizations
