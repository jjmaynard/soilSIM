# Generate Statistical Quality Report

Enhanced quality report: a composite `overall_quality_score` (mean of
the available data-validation, results-validation and per-component
quality scores), input-data and analysis quality blocks, a validation
summary and textual recommendations.

## Usage

``` r
generate_statistical_quality_report(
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

  Processed data (used for the missing-data improvement).

- correlation_analysis:

  Correlation results.

- distribution_analysis:

  Distribution results.

- outlier_analysis:

  Outlier results.

- property_statistics:

  Property statistics.

- validation_results:

  Validation results.

- data_validation:

  Data validation results (from
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)).

- config:

  Configuration (unused).

## Value

`list(overall_quality_score, data_quality, analysis_quality, validation_summary, recommendations)`.
`data_quality` is
`list(input_quality, missing_data_handled, property_coverage)`;
`analysis_quality` is
`list(correlation_quality, distribution_quality, outlier_quality)`.

## See also

Other statistics:
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md),
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md),
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md),
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md),
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
