# Generate Analysis Recommendations

Two rules: data-validation score below 0.8, and any
correlation-validation warnings.

## Usage

``` r
generate_analysis_recommendations(
  data_validation,
  correlation_analysis,
  distribution_analysis,
  outlier_analysis,
  validation_results,
  config
)
```

## Arguments

- data_validation:

  Result of
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md).

- correlation_analysis:

  Correlation results.

- distribution_analysis:

  Distribution results (unused).

- outlier_analysis:

  Outlier results (unused).

- validation_results:

  Validation results (unused).

- config:

  Configuration (unused).

## Value

Character vector of recommendations (possibly empty).
