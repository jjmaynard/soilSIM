# Perform GP Cross-Validation

Runs k-fold cross-validation (with the shared
[`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
helper from `core-gp.R`) for each property of `gp_models` that is also a
column of `training_data`, using depths rescaled to `[0, 1]` and a fixed
exponential kernel; aggregates the mean CV RMSE and an R-squared derived
from it. This re-fits models on `training_data` rather than validating
the fitted `gp_models`, and fold assignment uses the random number
generator (no seed is set).

## Usage

``` r
perform_gp_cross_validation(gp_models, training_data, criteria)
```

## Arguments

- gp_models:

  GP models from
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md).

- training_data:

  Original training data with `hzdept_r` and one column per property in
  `gp_models`.

- criteria:

  List, optionally with `n_folds` (default 5).

## Value

List with `cv_rmse`, `cv_r_squared`, `cv_quality`, `cv_method`.
