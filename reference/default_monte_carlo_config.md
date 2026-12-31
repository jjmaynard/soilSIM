# Default Monte Carlo Configuration

Returns `default_config("full")` (sections `workflow`,
`data_processing`, `monte_carlo`, `correlation`, `gp_models`,
`validation`, `logging`) with its `monte_carlo` section extended by the
engine defaults used by
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md).
Keys of `config$monte_carlo` and their defaults:

- `distribution_type = "triangular"`: fallback family when a property
  has no `property_distributions` entry (one of `triangular`, `normal`,
  `uniform`, `beta`, `lognormal`, `metalog`, `linear_cdf`, `auto`).

- `lh_percentile = c(0.05, 0.95)`: probabilities the SSURGO `_l`/`_h`
  values are taken to represent.

- `property_distributions = list()`: per-property overrides, e.g.
  `list(claytotal = list(family = "beta", bounds = c(0, 100)))`
  (`family`, `bounds`, `lh_percentile`).

- `composition_groups`:
  `list(texture = list(members = c("claytotal", "sandtotal", "silttotal"), pseudo = c("ilr1", "ilr2")))`;
  `members` fixes the ILR role order.

- `max_depth = 250` (cm), `auto_correlation = FALSE`,
  `correlation_fallback = "identity"` (or `"kssl_global"`),
  `parallel_threshold = 1000`.

- `vertical_correlation_method = "joint_copula"` (or
  `"gp_quantile_retrofit"`) and `vertical_correlation_gating = FALSE`:
  validated here but consumed by the GP depth-trend layer, not by this
  engine.

- Quality control: `min_quality_score = 0.6`, `min_success_rate = 0.8`,
  `outlier_threshold = 2.5`, `max_outlier_rate = 0.1`,
  `min_data_points = 5`, `quality_thresholds` (list).

- Error handling: `error_recovery_action = "warn"`,
  `strict_property_validation = FALSE`, `strict_unsuitability = FALSE`.

- `apply_physical_constraints = FALSE` (the only constraint toggle the
  engine reads), `normalization_method = "proportional"`,
  `composition_constraints = NULL`.

The keys `apply_range_constraints`, `apply_sum_constraints`,
`apply_relationship_constraints`, `use_robust_methods`,
`preserve_correlations`, and `minimum_observations` are present but not
consulted by the engine. Optional keys absent from the defaults:
`n_cores` (workers for the parallel path) and
`bayesian_fusion_n_samples` (default 1000).

## Usage

``` r
default_monte_carlo_config(verbose = getOption("ssurgo.verbose", FALSE))
```

## Arguments

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

A nested configuration list (see Details); pass modified values through
`simulate_monte_carlo(simulation_config = )`.

## See also

Other monte-carlo:
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
