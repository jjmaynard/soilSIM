# Compute Property Statistics

Descriptive statistics for each property, computed on finite values:
counts and missing rate, mean, sd, min, max, range, CV, median,
quartiles, IQR, a 95% t-based confidence interval for the mean,
skewness, excess kurtosis and (for n \<= 5000) a Shapiro-Wilk p-value.
Properties with no finite values are skipped. The Shapiro-Wilk test is
not guarded, so a property with fewer than three values or constant
values raises an error.

## Usage

``` r
compute_property_statistics(data, properties, config)
```

## Arguments

- data:

  Input data frame.

- properties:

  Character vector of properties to analyze.

- config:

  Configuration (unused).

## Value

Named list keyed by property, each a list with `n_observations`,
`n_missing`, `missing_rate`, `mean`, `sd`, `min`, `max`, `range`, `cv`,
`median`, `q25`, `q75`, `iqr`, `confidence_intervals`, `skewness`,
`kurtosis`, `shapiro_p`.

## See also

Other statistics:
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md),
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md),
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md),
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md),
[`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
