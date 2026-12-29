# Diagnose a Complete Simulation Workflow

End-to-end quality assurance for a simulation workflow. Extracts the
recognised components from `workflow_results`, runs four diagnostics
(Monte Carlo output, correlation structure, GP depth models,
soil-science plausibility), then computes workflow performance metrics,
an overall quality score/grade/status, optional diagnostic plots and
recommendations. Every step is wrapped in `tryCatch`: a missing
component is recorded as `validation_skipped`, a failing step as
`validation_failed`, and the call itself does not stop.

## Usage

``` r
diagnose_workflow(
  workflow_results,
  original_data = NULL,
  validation_config = NULL,
  generate_plots = TRUE,
  output_dir = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- workflow_results:

  List of workflow outputs (see Details for the recognised elements).

- original_data:

  Original SSURGO/NRCS data for comparison (coverage and depth-trend
  checks).

- validation_config:

  Configuration list; `NULL` uses `default_config("validation")`, a flat
  list without per-diagnostic sub-configs, so each diagnostic falls back
  to its built-in criteria. Top-level keys read: `quality_weights`,
  `minimum_acceptable_score` (default 0.7), and the optional sub-configs
  `monte_carlo`, `correlation`, `gp_models`, `soil_science`.

- generate_plots:

  Whether to generate diagnostic plots (default `TRUE`; needs
  `ggplot2`/`corrplot`, which are in Suggests, and degrades to empty
  lists without them).

- output_dir:

  Directory in which to save plot files (created if needed); `NULL`
  returns plot objects without writing.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

A `soilSIM_diagnostics` object (classed list) with elements
`workflow_summary` (empty), `monte_carlo_validation`,
`correlation_validation`, `gp_model_validation` (empty scaffold slot),
`gp_models_validation`, `soil_science_validation`,
`performance_metrics`, `overall_assessment` (`quality_score`,
`quality_grade`, `component_scores`, `critical_issues`,
`workflow_status`, `confidence_level`, `assessment_metadata`),
`diagnostic_plots`, `recommendations` and `validation_metadata`.

## Details

The diagnostics expect a long-format simulation data frame (`cokey`,
`simulation_number`, `hzdept_r`, `hzdepb_r` and numeric property
columns), `metadata$distribution_parameters[[prop]]` (`family`, `fit`)
for the distribution-fidelity checks, and
`correlation_matrices$global_correlation_matrix` for the preservation
checks. Recognised `workflow_results` elements: `simulation_data` (with
optional `metadata`, `correlation_structure`), `integrated_data` (with
`original_simulation_data`, `original_metadata`; required for the
soil-science step), `gp_models`, `correlation_matrices`,
`training_data`. Because the weights in the default configuration are a
list, the component scores are combined with an unweighted mean, and
component scores that cannot be computed are `NA` and dropped.

## See also

Other statistics:
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md),
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md),
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md),
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md),
[`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md)
