# Run Comprehensive Correlation Analysis

Enhanced correlation step, selected by
`analyze_soil_statistics(use_enhanced_chain = TRUE)` and usable
standalone. For every method it computes a global correlation matrix
with eigenvalues and condition number; optionally adds
horizon-stratified correlations
([`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md))
and texture correlations in raw and ILR space
([`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md));
then validates the matrices and summarizes. Unlike the `_safe` variant
it does not guard against fewer than two properties or filter rows.

## Usage

``` r
run_comprehensive_correlation_analysis(
  data,
  methods,
  config,
  available_properties
)
```

## Arguments

- data:

  Input data frame.

- methods:

  Character vector of correlation methods (e.g.
  `c("pearson", "spearman")`).

- config:

  Analysis configuration, flat or nested under `statistical_analysis`.
  Keys read (defaults): `handle_constant_variables` (`"warn"`),
  `stratify_by_horizon` (`TRUE`), `include_texture_analysis` (`TRUE`),
  `minimum_observations` (10).

- available_properties:

  Character vector of numeric property columns to correlate.

## Value

`list(matrices, stratified, texture_analysis, validation, summary)`.
`matrices[[method]]` is
`list(matrix, method, n_variables, n_observations, eigenvalues, condition_number)`;
`stratified` is present only when `stratify_by_horizon` is on and a
`genhz` column exists; `texture_analysis` only when at least two of
`sandtotal_r`, `silttotal_r`, `claytotal_r` are available; `validation`
is `list(valid, errors, warnings)`; `summary` is `list(n_matrices)`.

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
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
