# Adjust Multiple Soil Properties While Preserving Correlations

Matrix-form adjustment of several simulated properties toward
GP-predicted depth trends. Each depth is derived from the previous
adjusted depth scaled by the GP mean ratio
(`gp_means[i] / gp_means[i - 1]`, not clamped), and then remapped onto
the current depth's own distribution by rank, so every realization keeps
the rank it had at the surface and the within-depth cross-property
correlation is carried through. The "reference quantile" built from
`primary_property`'s surface values cancels algebraically in the
arithmetic, so `primary_property` has no numeric effect on the result.
Logs the largest change in cross-property correlation at the first five
depths (warning above 0.1). Requires at least two depths.

## Usage

``` r
adjust_simulation_depthwise(
  simulated_list,
  gp_models,
  depths,
  primary_property = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulated_list:

  A named list of matrices, where each matrix contains simulated values
  for one property (rows = depths, columns = simulations)

- gp_models:

  A named list of fitted GP models for each property: either
  `list(gp_model, depth_scaling, ...)` leaf models (as in
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
  output) or raw `GPfit` objects (predicted directly on the unscaled
  `depths`).

- depths:

  A numeric vector of depth values

- primary_property:

  Character string specifying which property to use as the "reference"
  for correlation preservation (default: first property in list)

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

A named list of adjusted matrices with preserved correlations

## See also

Other gp-modeling:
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
[`validate_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/validate_gp_models.md),
[`validate_joint_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/validate_joint_correlation_structure.md)
