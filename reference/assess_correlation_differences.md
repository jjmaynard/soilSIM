# Assess Correlation Differences

Element-wise absolute difference between two correlation matrices,
summarized as max, mean and RMSE.

## Usage

``` r
assess_correlation_differences(orig_cor, sim_cor, criteria)
```

## Arguments

- orig_cor:

  Original correlation matrix.

- sim_cor:

  Simulated correlation matrix (same dimensions as `orig_cor`).

- criteria:

  Unused.

## Value

List with `max_difference`, `mean_difference`, `correlation_rmse` and
`assessment_quality` (fixed label).
