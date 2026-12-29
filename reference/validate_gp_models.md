# Validate GP Models

Predicts every fitted property/group model at `validation_depths` and
checks that predictions exist, that the trend is roughly monotonic (at
least 70 percent of successive differences share a sign) and that values
fall in a realistic range for the property.

## Usage

``` r
validate_gp_models(
  gp_models,
  nrcs_data,
  validation_depths = seq(0, 200, by = 10),
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- gp_models:

  List of GP models from
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)

- nrcs_data:

  Original NRCS training data (currently unused; kept for API
  compatibility)

- validation_depths:

  Depths for prediction testing

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `model_validation` (property -\> group -\> `depths`,
`predictions`, `model_valid`, `prediction_range`, `trend_monotonicity`,
`realistic_values`), `prediction_validation` (reserved, empty),
`overall_assessment` (`total_models`, `valid_models`, `success_rate`,
`validation_passed` = success rate of at least 0.8) and
`recommendations`.

## See also

Other gp-modeling:
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md),
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md),
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md),
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md),
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md),
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md),
[`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md),
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md),
[`select_optimal_grouping()`](https://jjmaynard.github.io/soilSIM/reference/select_optimal_grouping.md),
[`validate_joint_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/validate_joint_correlation_structure.md)
