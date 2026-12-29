# Assess a Single GP Model's Performance

Training RMSE from
[`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md)
(`core-gp.R`), and an R-squared derived from that RMSE against the
training data's own variance (`mean_value` column).

## Usage

``` r
assess_single_gp_performance(group_model, criteria)
```

## Arguments

- group_model:

  Fitted GP model (as produced by
  [`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md):
  `gp_model`, `training_data`, `property`).

- criteria:

  List, optionally with `max_training_rmse` (default `Inf`) and
  `min_r_squared` (default 0).

## Value

List with `training_rmse`, `r_squared`, `model_quality`,
`performance_assessment`.
