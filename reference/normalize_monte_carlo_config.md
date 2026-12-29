# Normalize a Monte Carlo `simulation_config` to be Properly Nested

[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md)
nests every Monte Carlo setting under `$monte_carlo`, and
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
merges strictly by matching key path, so a flat user config such as
`list(distribution_type = "normal", max_depth = 200)` would land as
unused top-level keys. This accepts either shape: an already-nested
(`list(monte_carlo = list(...))`) config passes through unchanged; a
flat config with at least one name matching a known `monte_carlo` key is
wrapped whole as `list(monte_carlo = <config>)`; anything else is
returned unchanged.

## Usage

``` r
normalize_monte_carlo_config(
  simulation_config,
  default_config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_config:

  User-supplied config (flat or nested).

- default_config:

  Result of
  [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md),
  used only to recognize which flat key names belong under
  `monte_carlo`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`simulation_config`, wrapped under `monte_carlo` if it was flat.
