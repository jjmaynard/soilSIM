# Integrate Monte Carlo Simulations with GP Models

Master function that integrates Monte Carlo simulation results with GP
models to apply realistic depth trends while preserving within-depth
correlations.

## Usage

``` r
apply_depth_gp_to_simulation(
  simulation_results,
  gp_models = NULL,
  cokey_mapping = NULL,
  integration_method = "hybrid",
  preserve_correlations = TRUE,
  properties = NULL,
  parallel = FALSE,
  n_cores = NULL,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_results:

  A list whose `simulation_data` element is a LONG-format data frame
  with `cokey`, `hzdept_r`, `simulation_number` and property columns
  (optionally `metadata`)

- gp_models:

  Optional fitted NRCS GP depth models (from
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md))

- cokey_mapping:

  Optional cokey-to-GP-group mapping (from
  [`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md))

- integration_method:

  `"nrcs_gp"` (regional models only), `"local_gp"` (per-cokey local GP
  only) or `"hybrid"` (NRCS step, then local GP fitted on the adjusted
  data; default). The NRCS step needs both `gp_models` and
  `cokey_mapping`; without them `"nrcs_gp"` adjusts nothing.

- preserve_correlations:

  Whether to preserve within-depth correlations (default = TRUE)

- properties:

  Properties to adjust (NULL = auto-detect)

- parallel:

  Whether to use parallel processing (default = FALSE)

- n_cores:

  Number of cores for parallel processing

- config:

  Integration configuration (`default_config("full")` if NULL).
  `config$validation` supplies data-quality thresholds; the whole list
  is passed to the per-cokey GP steps, where
  `config$monte_carlo$vertical_correlation_method` selects
  `"joint_copula"` (default) or `"gp_quantile_retrofit"`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `integrated_data` (adjusted long-format data),
`original_simulation_data`, `integration_metadata` (method, properties
processed, cokey counts, success rate, processing time, versions),
`validation_results` (from
[`validate_integration_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_integration_results.md))
and `original_metadata`; attributes `success_rate`, `processing_time`,
`validation_passed`. Cokeys with fewer than two rows or whose processing
fails are absent from `integrated_data`.
