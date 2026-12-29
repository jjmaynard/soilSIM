# Validate Monte Carlo Inputs

Checks `n_realizations` (range 1-100000, an error when violated), data
quality
([`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
on `cokey` and the `_l/_r/_h` columns), property names
([`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md);
errors only under `strict_property_validation`), an optional user
correlation matrix (warning only), and data sufficiency. Operates on the
caller-facing `properties`, before composition resolution.

## Usage

``` r
validate_monte_carlo_inputs(
  soil_data,
  properties,
  correlation_matrix,
  n_realizations,
  config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- soil_data:

  Input soil data

- properties:

  Properties to simulate

- correlation_matrix:

  Optional correlation matrix

- n_realizations:

  Number of realizations

- config:

  Configuration settings

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`list(valid, errors, warnings, data_validation, property_validation, parameter_validation)`
