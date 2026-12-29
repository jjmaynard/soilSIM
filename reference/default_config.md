# Default Configuration

Returns the package-wide baseline configuration list used by the Monte
Carlo, statistics, GP and diagnostics engines.

## Usage

``` r
default_config(config_type = "full")
```

## Arguments

- config_type:

  `"full"` (default), `"minimal"` or `"validation"`. Any other string
  returns the full configuration.

## Value

A list. `"full"`: sections `workflow`, `data_processing`
(`max_depth = 250`, `exclude_unsuitable_horizons`, `depth_units = "cm"`,
`missing_value_strategy = "interpolate"`), `monte_carlo`
(`n_simulations = 100`, `distribution_type = "triangular"`,
`confidence_level = 0.95`, `random_seed = 12345`), `correlation`
(`method = "pearson"`, `minimum_samples = 30`, `handle_missing`),
`gp_models` (`grouping_strategy = "auto"`, `min_profiles_per_group = 3`,
`min_observations_per_group = 15`, `optimize_hyperparameters`),
`validation` (`run_validation`, `quality_threshold = 0.7`,
`generate_plots`, `max_outlier_percentage = 5`) and `logging`
(`log_level = "INFO"`, `log_file`, `include_timestamp`). `"minimal"`:
`data_processing`, `monte_carlo` (`n_simulations` only) and `validation`
(`run_validation` only). `"validation"`: just the contents of the
`validation` section, not wrapped in a list.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
