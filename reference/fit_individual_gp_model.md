# Fit Individual GP Model

Fits a one-dimensional Gaussian process of a property against depth for
one soil group. Values are averaged to one mean per `cokey`/depth and
then one mean per depth, depths are rescaled to `[0, 1]` (the scaling is
stored so later predictions can rescale new depths), and the model is
fitted with
[`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html) either
directly or via
[`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md)
(cross-validated correlation-family selection). Returns `NULL` when
fewer than 3 depth points remain, the values have no variance, or there
is no depth range.

## Usage

``` r
fit_individual_gp_model(
  data,
  property,
  optimize_hyperparameters = TRUE,
  gp_control = c(20, 10, 2),
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Input data for the group

- property:

  Property name to model

- optimize_hyperparameters:

  Whether to optimize hyperparameters

- gp_control:

  Passed through to
  [`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html)'s
  `control` argument (population size / iteration counts for its
  internal hyperparameter search). Defaults to `c(20, 10, 2)`, far below
  `GP_fit()`'s own default `c(200*d, 80*d, 2*d)` - see
  [`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md)'s
  docs (`core-gp.R`) for the empirical justification (identical fitted
  results, ~5x faster per call). Only used when
  `optimize_hyperparameters = TRUE` calls through to
  [`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md)/
  [`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
  (many `GP_fit()` calls per fit - 5-fold CV x 3 correlation
  candidates + a refit), or by the direct `GP_fit()` call when
  `optimize_hyperparameters = FALSE`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`NULL`, or `list(model, diagnostics)` where `model` is
`list(gp_model, depth_scaling = list(min, max, range), training_data, n_training_points, property)`
(`training_data` has `hzdept_r`, `mean_value`, `n_profiles`, `sd_value`)
and `diagnostics` comes from
[`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md).

## See also

Other gp-modeling:
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md),
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md),
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md),
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md),
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md),
[`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md),
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md),
[`select_optimal_grouping()`](https://jjmaynard.github.io/soilSIM/reference/select_optimal_grouping.md),
[`validate_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/validate_gp_models.md),
[`validate_joint_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/validate_joint_correlation_structure.md)
