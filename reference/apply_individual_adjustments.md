# Independent (Non-Correlation-Preserving) GP Adjustment

Scales each property's previous depth by the clamped (`[0.1, 10]`) GP
ratio, with no quantile step and no cross-property linkage. Used when
`preserve_correlations = FALSE` or fewer than two properties are
present.

## Usage

``` r
apply_individual_adjustments(property_matrices, gp_predictions, depths)
```

## Arguments

- property_matrices:

  Named list of depth-by-simulation matrices.

- gp_predictions:

  Named list of per-depth GP means.

- depths:

  Depth vector (unused).

## Value

Named list of adjusted matrices.
