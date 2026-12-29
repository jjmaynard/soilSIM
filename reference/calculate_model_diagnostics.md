# Training Diagnostics for One GP Model

Training Diagnostics for One GP Model

## Usage

``` r
calculate_model_diagnostics(gp_model, training_data, property)
```

## Arguments

- gp_model:

  Fitted `GPfit` model.

- training_data:

  Aggregated training data (`hzdept_r`, `mean_value`).

- property:

  Property name.

## Value

List: `property`, `n_training_points`, `depth_range`, `value_range`,
`training_rmse` (predicted at the min-max scaled training depths) and
`log_likelihood` (`NA` unless the model carries `loglikelihood`).
