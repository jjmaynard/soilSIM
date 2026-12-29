# Resolve a statistical-analysis config value: nested location, then flat, then default

[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md)
nests every statistical parameter under `config$statistical_analysis`,
while user-supplied configs are often flat. The enhanced-chain functions
([`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md))
and the internal multivariate-outlier and validation helpers read their
parameters through this helper so both shapes work:
`config$statistical_analysis[[key]] %||% config[[key]] %||% default`.
The `_safe` functions and four keys of
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
(`missing_value_strategy`, `stratify_by_horizon`, `quality_thresholds`,
`return_processed_data`) read the flat location only.

## Usage

``` r
.stat_cfg(config, key, default)
```

## Arguments

- config:

  The (merged) analysis configuration.

- key:

  Parameter name.

- default:

  Fallback when the key is absent in both locations.

## Value

The resolved value.
