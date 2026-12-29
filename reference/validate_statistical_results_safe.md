# Safe Statistical Results Validation

Lightweight validation used when `use_enhanced_chain = FALSE`. Only
checks that correlation matrices and property statistics exist (a
warning each if missing); the score is the mean of two components, each
1.0 if present and 0.5 otherwise. `errors` is never populated and
`overall_valid` is always `TRUE`.

## Usage

``` r
validate_statistical_results_safe(
  correlation_analysis,
  distribution_analysis,
  outlier_analysis,
  property_statistics,
  config
)
```

## Arguments

- correlation_analysis:

  Correlation analysis results.

- distribution_analysis:

  Distribution analysis results (unused).

- outlier_analysis:

  Outlier analysis results (unused).

- property_statistics:

  Property statistics results.

- config:

  Analysis configuration (unused).

## Value

`list(overall_valid=, errors=, warnings=, validation_score=, component_validations=)`.
