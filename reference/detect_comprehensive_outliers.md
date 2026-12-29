# Detect Comprehensive Outliers

Enhanced outlier step: runs every method in `outlier_methods` on each
property with at least `minimum_observations` non-missing values, and,
when at least two properties are supplied and
`detect_multivariate_outliers` is on, a Mahalanobis-distance
multivariate check.

## Usage

``` r
detect_comprehensive_outliers(data, properties, config)
```

## Arguments

- data:

  Input data frame.

- properties:

  Character vector of properties to analyze.

- config:

  Analysis configuration, flat or nested. Keys read (defaults):
  `minimum_observations` (10), `outlier_methods`
  (`c("iqr","zscore","modified_zscore")`), `outlier_thresholds`
  (`list(iqr = 1.5, zscore = 3, modified_zscore = 3.5)`),
  `detect_multivariate_outliers` (`TRUE`), `mahalanobis_alpha` (0.975).

## Value

`list(property_outliers, multivariate_outliers, summary)`.
`property_outliers[[prop]][[method]]` is
`list(outliers, n_outliers, outlier_rate)`, where `outliers` is a
logical vector aligned with the rows of `data`. `multivariate_outliers`
is `list(outliers, n_outliers, method, threshold)`. `summary` is
`list(total_outliers, property_outlier_counts, multivariate_outlier_count)`;
`total_outliers` adds the per-property maximum over methods to the
multivariate count.

## See also

Other statistics:
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md),
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md),
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md),
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md),
[`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
