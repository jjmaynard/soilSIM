# Soil Property Simulation with NRCS GP Models and Cholesky Correlations

Combines triangular-distribution + Cholesky-correlated sampling with
NRCS GP models for realistic depth trends.

## Usage

``` r
simulate_soil_properties(
  target_cokey,
  nrcs_gp_models = NULL,
  cokey_mapping = NULL,
  sim_data,
  correlation_matrices,
  txt_correlation_matrices,
  n_simulations = 100,
  use_nrcs_gp = !is.null(nrcs_gp_models),
  preserve_correlations = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- target_cokey:

  Character string of the cokey to simulate

- nrcs_gp_models:

  Fitted NRCS GP models from
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
  (optional)

- cokey_mapping:

  Cokey-to-group mapping from
  [`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md)
  (optional)

- sim_data:

  Processed per-horizon simulation input (filtered to `target_cokey`
  internally)

- correlation_matrices:

  Correlation matrices by genetic horizon (a genhz-keyed list) or one
  flat matrix

- txt_correlation_matrices:

  Texture correlation matrices (same shape; used when
  `correlation_matrices` is unusable)

- n_simulations:

  Number of Monte Carlo realizations

- use_nrcs_gp:

  Whether to use NRCS GP models (TRUE) or locally fitted GP models
  (FALSE)

- preserve_correlations:

  Whether to preserve within-depth correlations

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

Long-format data frame of enhanced simulations for the cokey (empty when
the cokey has no data), with attributes `validation`, `n_simulations`,
`use_nrcs_gp` and `preserve_correlations`.
