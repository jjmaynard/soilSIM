# Validate Statistical Results

Enhanced results validation: checks the correlation matrices,
distribution fits and outlier results that are present and combines the
findings into a validity flag and a score (1.0, or 0.5 if invalid, minus
0.1 per error and 0.02 per warning). Returns a report list and never
throws; the correlation check currently reports warnings only, so
`overall_valid` stays `TRUE`.

## Usage

``` r
validate_statistical_results(
  correlation_analysis,
  distribution_analysis,
  outlier_analysis,
  property_statistics,
  config
)
```

## Arguments

- correlation_analysis:

  Correlation results.

- distribution_analysis:

  Distribution results.

- outlier_analysis:

  Outlier results.

- property_statistics:

  Property statistics (unused).

- config:

  Configuration, flat or nested (reads `outlier_rate_warn_threshold`,
  default 0.15).

## Value

`list(overall_valid, errors, warnings, validation_score, component_validations)`.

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
[`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md)
