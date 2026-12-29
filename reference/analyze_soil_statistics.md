# Comprehensive Statistical Analysis (Main Entry Point)

Runs the descriptive-statistics pipeline over a processed SSURGO horizon
table in ten steps: input data-quality validation, numeric `_r` property
identification, missing-value handling, correlation analysis, optional
distribution analysis, optional outlier detection, per-property
descriptive statistics, optional results validation, a quality report,
and run metadata. Steps 4-6 (correlation, distribution, outlier
analysis) are wrapped in `tryCatch`, so a failure there degrades to an
empty component with a warning; the other steps are not wrapped.

## Usage

``` r
analyze_soil_statistics(
  processed_data,
  analysis_config = list(),
  correlation_methods = c("pearson", "spearman"),
  distribution_fitting = TRUE,
  outlier_detection = TRUE,
  validate_results = TRUE,
  use_enhanced_chain = FALSE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- processed_data:

  Processed SSURGO horizon data frame; needs `cokey`, `hzdept_r` and
  numeric `_r` property columns. An optional `genhz` column groups the
  missing-value handling and, in the enhanced chain, the
  horizon-stratified correlations.

- analysis_config:

  List of overrides merged (deep merge) onto
  [`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md).
  `missing_value_strategy`, `stratify_by_horizon`, `quality_thresholds`
  and `return_processed_data` are read from the top level of the merged
  list, so override them as flat keys
  (`list(stratify_by_horizon = FALSE)`); `min_quality_score` is read
  from `statistical_analysis` first and then the top level;
  `minimum_observations` and the other analysis keys are read by the
  chain-specific functions (see
  [`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md)).

- correlation_methods:

  Character vector of correlation methods to apply (`"pearson"`,
  `"spearman"`, `"kendall"`).

- distribution_fitting:

  Logical; run step 5 (distribution analysis).

- outlier_detection:

  Logical; run step 6 (outlier detection).

- validate_results:

  Logical; run step 8 (statistical-results validation). Default `TRUE`.

- use_enhanced_chain:

  Logical (default `FALSE`). `FALSE` runs the lightweight `_safe` chain
  (global correlation matrices, descriptive per-property summaries
  instead of fitted distributions, IQR-only outliers, a thin validation
  and quality report). `TRUE` routes steps 4, 5, 6, 8 and 9 through the
  enhanced functions instead:
  [`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
  [`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
  [`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md),
  [`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
  and
  [`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md)
  (parametric fits with AIC/BIC/convergence, per-method and Mahalanobis
  outliers, stratified and ILR texture correlations). The two chains
  return different, non-interchangeable shapes; notably
  `distribution_analysis$fitted_distributions[[prop]]` is a flat
  statistics list under `_safe` and a family-name-keyed list of fit
  objects under the enhanced chain.

- verbose:

  Logical; if `TRUE`, temporarily raises the log level to INFO for the
  duration of the call (default `getOption("ssurgo.verbose", FALSE)`).

## Value

A `soilSIM_statistics` object (a classed list; `$` and `[[` access are
unchanged) with elements `correlation_matrices` (the whole
correlation-analysis list: `matrices`, `summary`, `validation`, plus
`stratified` and `texture_analysis` in the enhanced chain),
`distribution_analysis` (`NULL` if skipped or failed),
`outlier_analysis` (`NULL` if skipped or failed), `property_statistics`
(per-property descriptive statistics from
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md)),
`validation_results` (`NULL` if `validate_results = FALSE`),
`analysis_metadata` (timing, config, counts, scores), `quality_report`,
`data_validation` and `processed_data` (the cleaned data, only when
`return_processed_data` is `TRUE`; otherwise `NULL`).

## See also

Other statistics:
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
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

## Examples

``` r
if (FALSE) { # \dontrun{
# Default (lightweight) chain
stats_result <- analyze_soil_statistics(
 processed_data,
 analysis_config = list(stratify_by_horizon = TRUE, minimum_observations = 10)
)
stats_result$quality_report$overall_quality_score

# Enhanced chain: parametric fits, per-method and multivariate outliers, ILR texture correlations
enhanced <- analyze_soil_statistics(processed_data, use_enhanced_chain = TRUE)
} # }
```
