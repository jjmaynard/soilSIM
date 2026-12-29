# Configure Correlation Structure

Chooses the property correlation matrix for the copula: a valid
user-supplied matrix (`method = "user_provided"`; an invalid one falls
back to identity with WARN, `"identity_fallback"`), else an
across-horizon estimate when `config$monte_carlo$auto_correlation` is
`TRUE` (`"estimated_from_data"`), else the identity
(`"identity_default"`). A user matrix is not reordered: it must already
be in `properties` order. The final matrix is named by `properties`,
made positive definite with
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
summarized with `calculate_matrix_statistics()`, and validated.

## Usage

``` r
configure_correlation_structure(
  simulation_params,
  properties,
  correlation_matrix = NULL,
  config,
  simulation_data = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_params:

  Simulation parameters

- properties:

  Property names

- correlation_matrix:

  Optional correlation matrix

- config:

  Configuration settings

- simulation_data:

  Optional raw per-horizon data frame (passed through to
  [`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md)
  so genhz-stratified estimation can be used when a `genhz` column is
  present).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`list(matrix, method, properties, validation, statistics)`, plus
`estimation_info = list(method, n_obs)` when the matrix was estimated
from data.
