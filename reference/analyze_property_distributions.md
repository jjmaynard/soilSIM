# Analyze Property Distributions

Enhanced distribution step: for each property with at least
`minimum_observations` finite values it fits the candidate families
([`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md))
and runs goodness-of-fit tests
([`perform_distribution_tests()`](https://jjmaynard.github.io/soilSIM/reference/perform_distribution_tests.md),
which refits every candidate), then summarizes. Requires the
`fitdistrplus` package.

## Usage

``` r
analyze_property_distributions(data, properties, config)
```

## Arguments

- data:

  Input data frame.

- properties:

  Character vector of properties to analyze.

- config:

  Analysis configuration, flat or nested; reads
  `minimum_observations` (10) and `distribution_methods` (see
  [`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md)).

## Value

`list(fitted_distributions, distribution_tests, summary)`.
`fitted_distributions[[prop]]` is the best-AIC-first list returned by
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md);
`distribution_tests[[prop]]` is `list(fits, gof)`; `summary` is
`list(total_properties, avg_distributions_per_property)`.

## See also

Other statistics:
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
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
