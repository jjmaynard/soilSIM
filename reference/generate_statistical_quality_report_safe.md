# Safe Quality Report Generation

Lightweight report used when `use_enhanced_chain = FALSE`.
`overall_quality_score` is the input data-validation score (default
0.8), `missing_data_handled` is a fixed `TRUE`, and `recommendations` is
always empty.

## Usage

``` r
generate_statistical_quality_report_safe(
  original_data,
  processed_data,
  correlation_analysis,
  distribution_analysis,
  outlier_analysis,
  property_statistics,
  validation_results,
  data_validation,
  config
)
```

## Arguments

- original_data:

  Original input data.

- processed_data:

  Processed data (unused).

- correlation_analysis:

  Correlation analysis results.

- distribution_analysis:

  Distribution analysis results (unused).

- outlier_analysis:

  Outlier analysis results (unused).

- property_statistics:

  Property statistics results.

- validation_results:

  Validation results.

- data_validation:

  Data validation results.

- config:

  Analysis configuration (unused).

## Value

`list(overall_quality_score=, data_quality=, analysis_quality=, validation_summary=, recommendations=)`.
