# Simulate Component Compositions

Side pipeline for SSURGO component percent (`comppct_l/_r/_h`),
independent of the horizon-property engine and not called by
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md).
Draws with `generate_component_values()` (currently a uniform
`min`-`max` placeholder that ignores `distribution_type`), rescales each
realization to sum to 100, optionally clamps, and scores the result
against `comppct_r`.

## Usage

``` r
simulate_component_compositions_batch(
  component_data,
  n_realizations = 1000,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- component_data:

  Data frame with component data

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

List with simulated component compositions and quality metrics
