# Per-component quality scores

Builds `monte_carlo`, `correlation`, `gp_models` and `soil_science`
scores from the `monte_carlo_validation`, `correlation_validation`,
`gp_model_validation` and `soil_science_validation` slots that are
non-`NULL` and not `validation_failed`. Note that it reads the scaffold
slot `gp_model_validation`, whereas the GP diagnostic result is stored
in `gp_models_validation`.

## Usage

``` r
calculate_component_quality_scores(validation_results)
```

## Arguments

- validation_results:

  Accumulated validation results.

## Value

Named list of numeric scores (possibly `NA`).
