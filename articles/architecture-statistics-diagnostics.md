# Statistics & Diagnostics

## Overview

This functional group covers three files — `R/statistics.R`,
`R/diagnostics.R`, and `R/diagnostics-checks.R` — that together provide
the package’s analytical and quality-assurance layer. `statistics.R`
performs statistical characterization of processed SSURGO soil property
data: correlation analysis (including compositional/ILR-aware texture
correlations), distribution fitting via `fitdistrplus`, outlier
detection (univariate IQR/Z-score/modified Z-score and multivariate
Mahalanobis), and descriptive property statistics with confidence
intervals. `diagnostics.R` holds the workflow quality-assurance drivers,
and `diagnostics-checks.R` holds every internal sub-check, scoring,
reporting, and plotting helper those drivers call. Together they check
Monte Carlo convergence and coverage, correlation-structure
preservation, Gaussian-process (GP) depth-trend model performance, and
soil-science plausibility of simulated values, then roll the component
results into one overall quality score, grade, and PASSED/FAILED status
with optional diagnostic plots and a rendered report. In the overall
soilSIM pipeline this group sits downstream of data acquisition and
processing: it consumes cleaned/infilled SSURGO data for its own
statistical analysis, and separately consumes the *outputs* of the Monte
Carlo, GP-modeling, and correlation groups to validate the workflow as a
whole.

**Exported vs internal.** Fifteen functions are exported (all tagged
`@family statistics`, reference group “Statistics & Diagnostics”): the
fourteen statistics functions
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
[`run_comprehensive_correlation_analysis()`](https://jjmaynard.github.io/soilSIM/reference/run_comprehensive_correlation_analysis.md),
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md),
[`analyze_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/analyze_property_distributions.md),
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md),
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md),
[`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md),
[`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md),
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md),
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md),
and the single diagnostics driver
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md).
Everything else described below — the `_safe` chain, the per-diagnostic
`diagnose_*()` reporters,
[`generate_validation_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_validation_report.md),
[`assess_workflow_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_workflow_quality.md),
and all helpers — is internal (`@keywords internal`, or undocumented);
call it as `soilSIM:::name()`.

**Result classes.**
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
returns a `soilSIM_statistics` object and
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
returns a `soilSIM_diagnostics` object (constructors
[`new_soilSIM_statistics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_statistics.md)
/
[`new_soilSIM_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_diagnostics.md),
defined in `R/classes.R`). Both are ordinary lists with an added class,
so `$`, `[[` and
[`names()`](https://rspatial.github.io/terra/reference/names.html)
behave unchanged. [`print()`](https://rdrr.io/r/base/print.html) of a
`soilSIM_statistics` shows the number of properties analyzed, the
quality score, and the number of correlation matrices;
[`print()`](https://rdrr.io/r/base/print.html) of a
`soilSIM_diagnostics` shows the workflow status, quality score and
grade, and the section names, and
[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
additionally lists the component scores, the number of critical issues,
and up to ten recommendations.

**Naming convention.** `diagnose_*` functions return a report (a list)
and never throw by design: each sub-step is wrapped in `tryCatch`, and a
failing step is recorded as `validation_failed = TRUE` (a missing input
as `validation_skipped = TRUE`) instead of stopping the run. The
`validate_*` functions in this group
([`validate_statistical_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_results.md),
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md),
[`validate_correlation_matrices()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrices.md),
[`validate_correlation_matrix_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix_quality.md),
…) likewise return report lists rather than asserting.
[`generate_validation_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_validation_report.md)
writes a file and returns `TRUE`/`FALSE`.

## Core Functions

### Statistical Analysis (`statistics.R`)

#### 1. `analyze_soil_statistics()` — Master Statistical Analysis Entry Point

**Purpose**: Top-level driver that runs the full statistics pipeline
(validation → correlation → distribution analysis → outlier detection →
property statistics → results validation → quality report) over a
processed SSURGO data frame.

**Signature**:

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

**Parameters**: - `processed_data` — processed SSURGO horizon data
frame, expected to carry `cokey`, `hzdept_r`, and numeric `_r` property
columns. An optional `genhz` column groups the missing-value handling
and, in the enhanced chain, the stratified correlations. -
`analysis_config` — list of overrides deep-merged (via the internal
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md))
on top of
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md).
`missing_value_strategy`, `stratify_by_horizon`, `quality_thresholds`,
and `return_processed_data` are read from the *top level* of the merged
list, so override them flat (`list(stratify_by_horizon = FALSE)`); the
nested defaults under `$statistical_analysis` are not consulted for
those four keys. `min_quality_score` is read from `statistical_analysis`
first, then the top level. - `correlation_methods` — character vector of
correlation methods to compute (`"pearson"`, `"spearman"`, and/or
`"kendall"`); the `correlation_methods` key inside the config is not
used. - `distribution_fitting` — whether to run Step 5 (distribution
analysis). - `outlier_detection` — whether to run Step 6 (outlier
analysis). - `validate_results` — whether to run Step 8
(statistical-results validation). - `use_enhanced_chain` — `FALSE`
(default) runs the lightweight `_safe` chain for steps 4/5/6/8/9. `TRUE`
routes those steps through the richer enhanced functions (parametric
`fitdistrplus` distribution fits with AIC/BIC/convergence, per-method +
multivariate outlier detection, stratified + ILR texture correlations).
The two chains return **non-interchangeable shapes** — notably
`distribution_analysis$fitted_distributions[[prop]]` is a flat
statistics list under `_safe` and a family-name-keyed list of fit
objects under enhanced. Both chains are public API. - `verbose` — when
`TRUE`, temporarily raises the package log level to `INFO` (via
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md))
for the duration of the call and restores
`options(soil_workflow_log_config = )` on exit.

**Returns**: A `soilSIM_statistics` object with `correlation_matrices`
(the whole correlation-analysis list: `matrices`, `summary`,
`validation`, plus `stratified`/`texture_analysis` in the enhanced
chain), `distribution_analysis`, `outlier_analysis` (each `NULL` if
skipped or failed), `property_statistics`, `validation_results` (`NULL`
if `validate_results = FALSE`), `analysis_metadata`, `quality_report`,
`data_validation`, and `processed_data` (the cleaned data, only when the
flat key `return_processed_data` is `TRUE`; otherwise `NULL`).
`analysis_metadata` holds `analysis_start`, `analysis_end`,
`duration_seconds`, `config_used`, `correlation_methods`, `input_rows`,
`processed_rows`, `properties_analyzed`,
`correlation_matrices_generated`, `distributions_fitted`,
`outliers_detected`, `data_quality_score`, and `validation_score`.

**Behavior**: Runs a fixed 10-step pipeline: (1) validates input data
quality via
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
(required columns `cokey`, `hzdept_r`), warning rather than stopping if
the quality score is below `min_quality_score` (default 0.6); (2)
identifies numeric soil properties via
[`identify_numeric_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/identify_numeric_soil_properties.md),
drops all-NA/non-finite columns via
[`filter_valid_numeric_properties()`](https://jjmaynard.github.io/soilSIM/reference/filter_valid_numeric_properties.md),
and checks them with
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
(warning only); (3) fills missing values via
[`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md)
(strategy `"interpolate"` by default, grouped by `genhz` when
`stratify_by_horizon` is on); (4) runs correlation analysis; (5)
optionally analyzes distributions; (6) optionally detects outliers; (7)
computes full property statistics via
[`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md);
(8) optionally validates the accumulated results; (9) builds a quality
report; (10) assembles timing/count metadata. Steps 4/5/6/8/9 dispatch
on `use_enhanced_chain`: `FALSE` uses the `_safe` variants (described
under “Internal `_safe` chain” below); `TRUE` uses the enhanced variants
(documented below). Only steps 4, 5, and 6 are wrapped in `tryCatch`
with `handle_workflow_error(..., "warn")`, so a failure there degrades
to an empty/`NULL` component; errors in the other steps propagate.

**Side effects**: logging only (no disk, network, or RNG use).

**Config resolution.** The enhanced-chain functions read statistical
parameters through the internal helper `.stat_cfg(config, key, default)`
= `config$statistical_analysis[[key]] %||% config[[key]] %||% default`,
so they accept parameters both nested under
`config$statistical_analysis$X` (the shape
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md)
produces) and flat off `config$X`. Keys resolved this way (default in
parentheses): `handle_constant_variables` (`"warn"`),
`stratify_by_horizon` (`TRUE`), `include_texture_analysis` (`TRUE`),
`minimum_observations` (10), `outlier_methods`
(`c("iqr","zscore","modified_zscore")`), `outlier_thresholds`
(`list(iqr = 1.5, zscore = 3, modified_zscore = 3.5)`),
`detect_multivariate_outliers` (`TRUE`), `mahalanobis_alpha` (0.975),
`outlier_rate_warn_threshold` (0.15).
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md)
reads `distribution_methods` the same way. The `_safe` functions read
`minimum_observations` from the top level only.

#### 2. `run_comprehensive_correlation_analysis()` — Enhanced Correlation Analysis

**Signature**:
`run_comprehensive_correlation_analysis(data, methods, config, available_properties)`

**Parameters**: `data` (input data frame), `methods` (correlation
methods), `config` (analysis configuration; reads
`handle_constant_variables`, `stratify_by_horizon`,
`include_texture_analysis`, `minimum_observations` through
[`.stat_cfg()`](https://jjmaynard.github.io/soilSIM/reference/dot-stat_cfg.md)),
`available_properties` (properties to correlate).

**Returns**: List with `matrices` (per method: `matrix`, `method`,
`n_variables`, `n_observations`, `eigenvalues`, and `condition_number`
via the internal
[`calculate_condition_number()`](https://jjmaynard.github.io/soilSIM/reference/calculate_condition_number.md)),
`stratified` (if `stratify_by_horizon` is on and a `genhz` column
exists, via
[`compute_stratified_correlations()`](https://jjmaynard.github.io/soilSIM/reference/compute_stratified_correlations.md)),
`texture_analysis` (if `include_texture_analysis` is on and at least two
of `sandtotal_r`/`silttotal_r`/`claytotal_r` are available, via
[`analyze_texture_correlations()`](https://jjmaynard.github.io/soilSIM/reference/analyze_texture_correlations.md)),
`validation` (via
[`validate_correlation_matrices()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrices.md)),
and `summary` (`list(n_matrices)` via `generate_correlation_summary()`).

**Behavior**: The richer counterpart of the `_safe` correlation step (it
is the one `analyze_soil_statistics(use_enhanced_chain = TRUE)`
selects): it adds per-matrix eigen-decomposition diagnostics and the
horizon-stratified and texture-specific blocks. It has no
`< 2 properties` guard and does not filter to non-empty rows, so it
assumes `available_properties` are already cleaned. Constant columns are
handled per `handle_constant_variables` (`"warn"` by default) by
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md).

#### 3. `compute_stratified_correlations()`

**Signature**:
`compute_stratified_correlations(data, properties, stratify_by, methods, config)`

**Purpose/Behavior**: Splits `data` by the unique non-`NA` values of
`stratify_by` (e.g. `genhz`), skips any group with fewer than
`minimum_observations` rows (default 10), and computes a
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md)
matrix per method within each remaining group. **Returns** a named list
keyed by group value, each containing one entry per method (`matrix`,
`n_observations`, `group`).

#### 4. `analyze_property_distributions()` — Enhanced Distribution Analysis

**Signature**:
`analyze_property_distributions(data, properties, config)`

**Purpose/Behavior**: For each property with at least
`minimum_observations` finite values, calls
[`fit_property_distributions()`](https://jjmaynard.github.io/soilSIM/reference/fit_property_distributions.md)
to fit candidate distributions and
[`perform_distribution_tests()`](https://jjmaynard.github.io/soilSIM/reference/perform_distribution_tests.md)
for goodness-of-fit statistics, then summarizes via
[`assess_overall_distributions()`](https://jjmaynard.github.io/soilSIM/reference/assess_overall_distributions.md).
**Returns**
`list(fitted_distributions = , distribution_tests = , summary = )`,
where `summary` is
`list(total_properties, avg_distributions_per_property)`. Requires
`fitdistrplus`. Note that
[`perform_distribution_tests()`](https://jjmaynard.github.io/soilSIM/reference/perform_distribution_tests.md)
refits every candidate, so each property is fitted twice. This is the
version that performs actual parametric fitting, unlike the `_safe`
counterpart used by default (which only computes descriptive
statistics).

#### 5. `fit_property_distributions()`

**Signature**:
`fit_property_distributions(values, property_name, config)`

**Purpose/Behavior**: Determines candidate distribution families via
[`distributions_for_properties()`](https://jjmaynard.github.io/soilSIM/reference/distributions_for_properties.md),
fits each with
[`fit_single_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fit_single_distribution.md)
(each fit `tryCatch`-guarded, failures skipped), and ranks the
successful fits best-first by AIC via
[`rank_distribution_fits()`](https://jjmaynard.github.io/soilSIM/reference/rank_distribution_fits.md)
(when more than one succeeds). **Returns** a named list of fit results
(one per successfully fitted family).

**Internal helpers**: -
`fit_single_distribution(values, dist_name, property_name, config)` —
fits one family with
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html).
Drops non-finite values; returns `NULL` for fewer than 5 values, for
`lognormal`/`gamma`/`weibull` when any value is `<= 0` (with a warning),
or when `fitdist()` fails (with a warning). `normal`/`lognormal` map to
`norm`/`lnorm`. `beta` is fit on values rescaled to (0, 1) with
`lower = min(0, min(values))` and `upper = max(100, max(values))` (the
percent domain of texture fractions), clamped to `[1e-6, 1 - 1e-6]`; the
rescaling is returned in `scale_info`, and the fitted parameters are on
the rescaled scale. Stops with an install hint if `fitdistrplus` is
unavailable. **Returns**
`list(distribution, property_name, params, param_sd, loglik, aic, bic, convergence, n, scale_info, fit_object)`. -
`rank_distribution_fits(fitted_distributions)` — drops `NULL` entries
and orders the list by ascending `aic`. -
`perform_distribution_tests(values, property_name, config)` — fits all
candidates and runs
[`fitdistrplus::gofstat()`](https://lbbe-software.github.io/fitdistrplus/reference/gofstat.html).
Fits are grouped by data scale (unscaled vs. each distinct beta
rescaling), because one `gofstat()` call compares all its fits against a
single empirical dataset and beta fits live on the rescaled data; a
group with a single fit passes the bare fit object. **Returns**
`list(fits, gof)` with `gof` a list of `gofstat` results per scale group
(or `NULL`). -
`assess_overall_distributions(fitted_distributions, distribution_tests)`
— `list(total_properties, avg_distributions_per_property)`.

#### 6. `distributions_for_properties()`

**Signature**:
`distributions_for_properties(property_name, values, config = NULL)`

**Purpose**: Chooses candidate distribution families for a property
using a type-based heuristic — `c("beta", "normal")` for texture
fractions (`sandtotal_r`/`silttotal_r`/`claytotal_r`),
`c("normal", "gamma")` for `ph1to1h2o_r`, and
`c("normal", "lognormal", "gamma", "weibull")` otherwise. If
`distribution_methods` is supplied in `config` (nested or flat), the
result is narrowed to the intersection of the heuristic and the
requested list; if that intersection is empty, the requested list is
used unfiltered (with a logged warning) rather than silently discarded.
`values` is accepted for interface symmetry but is not used by the
heuristic. **Returns** a character vector of candidate distribution
names.
([`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md)
sets `distribution_methods` to `c("normal","lognormal","gamma","beta")`,
which removes `weibull` from the default candidates when the full
default config is passed.)

#### 7. `detect_comprehensive_outliers()` — Enhanced Outlier Detection

**Signature**: `detect_comprehensive_outliers(data, properties, config)`

**Purpose/Behavior**: For each property with at least
`minimum_observations` non-missing values, runs every method in
`outlier_methods` (default `"iqr"`, `"zscore"`, `"modified_zscore"`) via
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
on the full column, using the matching threshold from
`outlier_thresholds`; each `outliers` vector is aligned to the rows of
`data`. If `length(properties) >= 2` and `detect_multivariate_outliers`
is `TRUE`, also runs the internal
[`detect_multivariate_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_multivariate_outliers.md):
Mahalanobis distance on complete rows, guarding a non-positive-definite
covariance matrix with
[`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html),
flagging distances above the chi-squared quantile at `mahalanobis_alpha`
(default 0.975, i.e. the outer 2.5%). **Returns**
`list(property_outliers = , multivariate_outliers = , summary = )`,
where `property_outliers[[prop]][[method]]` is
`list(outliers, n_outliers, outlier_rate)`, `multivariate_outliers` is
`list(outliers, n_outliers, method, threshold)`, and `summary` (internal
[`generate_outlier_summary()`](https://jjmaynard.github.io/soilSIM/reference/generate_outlier_summary.md))
is
`list(total_outliers, property_outlier_counts, multivariate_outlier_count)`.
`total_outliers` adds each property’s *maximum* count over methods
(methods are not additive) to the multivariate count.

#### 8. `validate_statistical_results()` — Enhanced Results Validation

**Signature**:
`validate_statistical_results(correlation_analysis, distribution_analysis, outlier_analysis, property_statistics, config)`

**Purpose/Behavior**: Validates the components that are non-`NULL`:
correlation matrices via
[`validate_correlation_matrices()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrices.md)
(delegates per matrix to `core-distributions.R`’s
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md);
problems are reported as warnings only and `valid` is always `TRUE`),
distributions via
[`validate_distribution_analysis()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_analysis.md)
(warns on a property with no successful fit, a non-zero `convergence`
code, non-finite `aic`/`bic`/`loglik`, or non-finite parameter standard
errors; tolerates the flat `_safe` shape), and outliers via
[`validate_outlier_analysis()`](https://jjmaynard.github.io/soilSIM/reference/validate_outlier_analysis.md)
(warns when a property/method `outlier_rate` exceeds
`outlier_rate_warn_threshold`, default 0.15 — a placeholder not
calibrated against real data — or when multivariate
`threshold`/`n_outliers` are non-finite). `validation_score` comes from
`calculate_overall_validation_score()`:
`max(0, base - 0.1 * n_errors - 0.02 * n_warnings)` with `base` 1.0 (0.5
if invalid). `property_statistics` is accepted but unused. **Returns**
`list(overall_valid = , errors = , warnings = , validation_score = , component_validations = )`.
Never throws.

#### 9. `generate_statistical_quality_report()` — Enhanced Quality Reporting

**Signature**:
`generate_statistical_quality_report(original_data, processed_data, correlation_analysis, distribution_analysis, outlier_analysis, property_statistics, validation_results, data_validation, config)`

**Purpose/Behavior**: Assembles a composite report:
`overall_quality_score` via
[`calculate_overall_statistics_quality_score()`](https://jjmaynard.github.io/soilSIM/reference/calculate_overall_statistics_quality_score.md)
(mean of whichever of the data-quality score, the validation score, and
the correlation/distribution/outlier quality scores are available; `NA`
if none), `data_quality` (`input_quality`, `missing_data_handled` from
[`calculate_missing_data_improvement()`](https://jjmaynard.github.io/soilSIM/reference/calculate_missing_data_improvement.md),
and `property_coverage`), `analysis_quality` (from
[`assess_correlation_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_quality.md)
— `1 - 0.5 * n_warnings / n_matrices`;
[`assess_distribution_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_distribution_quality.md)
— fraction of per-property entries that are non-empty fits;
[`assess_outlier_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_outlier_quality.md)
— `1 - overall outlier rate`), `validation_summary`, and
`recommendations` (from
[`generate_analysis_recommendations()`](https://jjmaynard.github.io/soilSIM/reference/generate_analysis_recommendations.md),
currently two rules: data-quality score below 0.8, and any
correlation-validation warnings). The distribution component of the
*composite* score is passed the whole `distribution_analysis` object, so
it always scores 1.0; the `analysis_quality$distribution_quality`
sub-report uses `$fitted_distributions` and is computed correctly.

#### 10. `default_statistics_config()`

**Signature**:
[`default_statistics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_statistics_config.md)
(no arguments)

**Purpose/Behavior**: Builds the default configuration by merging a
`statistical_analysis` block into `default_config("full")` (via
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)).
The block holds: `stratify_by_horizon`, `stratify_by_taxonomy`,
`include_texture_analysis`, `missing_value_strategy`,
`missing_data_threshold`, `correlation_methods`,
`handle_constant_variables`, `minimum_observations`,
`distribution_methods`, `fit_quality_threshold`, `outlier_methods`,
`outlier_thresholds`, `detect_multivariate_outliers`,
`min_quality_score`, `quality_recovery_action`,
`strict_property_validation`, `error_recovery_action`,
`return_processed_data`, `quality_thresholds`. Several of these
(`stratify_by_taxonomy`, `fit_quality_threshold`,
`missing_data_threshold`, `quality_recovery_action`,
`strict_property_validation`, `error_recovery_action`) are only checked
by
[`validate_statistical_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_statistical_config.md)
and not read by the analysis code. **Returns** the merged configuration
list.

#### 11. `validate_statistical_config()`

**Signature**: `validate_statistical_config(config)`

**Purpose/Behavior**: Validates the statistical-analysis keys against a
fixed specification via `validate_parameters(..., strict_mode = FALSE)`,
transparently unwrapping a nested `config$statistical_analysis` block.
Required: `minimum_observations` (numeric, 3–1000),
`missing_data_threshold` (0–1), `min_quality_score` (0–1),
`correlation_methods` (subset of pearson/spearman/kendall, length 1–3),
`missing_value_strategy` (remove/interpolate/mean/median/forward_fill),
`error_recovery_action` (stop/warn/continue/retry). Optional:
`outlier_methods` (iqr/zscore/modified_zscore/robust) and
`distribution_methods` (normal/lognormal/gamma/beta/weibull). Non-strict
mode downgrades only numeric-range violations and over-long vectors to
warnings; a missing required key, a wrong type, or an invalid choice is
an error (`valid = FALSE`). **Returns** the
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md)
result (`valid`, `errors`, `warnings`, `corrected_parameters`); never
throws.

#### 12. `identify_numeric_soil_properties()`

**Signature**: `identify_numeric_soil_properties(data)`

**Purpose/Behavior**: Finds numeric columns whose name matches `"_r$"`
(representative-value suffix convention), then reorders the result so
that a fixed list of 16 “important” soil properties (`sandtotal_r`,
`silttotal_r`, `claytotal_r`, `dbovendry_r`, `dbthirdbar_r`,
`ph1to1h2o_r`, `cec7_r`, `om_r`, `rfv_r`, `wthirdbar_r`,
`wfifteenbar_r`, `awc_r`, `ksat_r`, `ec_r`, `sar_r`, `esp_r`) come first
(if present), followed by any other matching properties in column order.
**Returns** a character vector of column names.

#### 13. `compute_property_statistics()`

**Signature**: `compute_property_statistics(data, properties, config)`

**Purpose/Behavior**: For each property, computes n/missing count and
rate/mean/sd/min/max/range/CV/median/quartiles/IQR on finite values,
adds a 95% t-based confidence interval for the mean via the internal
[`compute_confidence_intervals()`](https://jjmaynard.github.io/soilSIM/reference/compute_confidence_intervals.md),
and adds skewness/excess kurtosis (internal
`calculate_skewness()`/`calculate_kurtosis()`, moment estimators using
the sample standard deviation; `NA` for fewer than 3/4 values, 0 for
zero variance) plus a Shapiro-Wilk p-value (`NA` when n \> 5000, since
[`shapiro.test()`](https://rdrr.io/r/stats/shapiro.test.html) is not
defined for larger samples). Properties with zero finite values are
silently skipped. `config` is unused. **Returns** a named list keyed by
property with `n_observations`, `n_missing`, `missing_rate`, `mean`,
`sd`, `min`, `max`, `range`, `cv`, `median`, `q25`, `q75`, `iqr`,
`confidence_intervals`, `skewness`, `kurtosis`, `shapiro_p`. The
Shapiro-Wilk call is not guarded: a property with fewer than three
finite values, or constant values, raises an error from
[`shapiro.test()`](https://rdrr.io/r/stats/shapiro.test.html).

#### 14. `analyze_texture_correlations()`

**Signature**:
`analyze_texture_correlations(data, texture_properties, methods, config)`

**Purpose/Behavior**: Computes raw correlations among the available
texture properties (`raw_correlations`, when at least two are given),
which are known to be spuriously negative for compositional
(simplex-constrained, sum-to-100) data. When all three of
`claytotal_r`/`sandtotal_r`/`silttotal_r` are present with more than 4
complete rows, additionally computes the same correlations in
isometric-log-ratio (ILR) space via `core-distributions.R`’s
dependency-free
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
exposed as `ilr_correlations` — the statistically defensible view for
compositional data. `config` is unused. **Returns**
`list(raw_correlations = , ilr_correlations = , n_observations = , note = )`;
`ilr_correlations`/`n_observations` are absent when the ILR view could
not be computed.

#### Internal `_safe` chain (default chain of `analyze_soil_statistics()`)

These non-exported functions are what
`analyze_soil_statistics(use_enhanced_chain = FALSE)` runs in steps
4/5/6/8/9. They are deliberately lightweight and return simpler shapes
than their enhanced counterparts.

- `run_comprehensive_correlation_analysis_safe(data, methods, config, available_properties, verbose = FALSE)`
  — global correlation matrices only (via
  [`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md)
  with constant columns handled as `"warn"`). Returns the empty skeleton
  with a warning when fewer than two properties or no non-empty rows
  exist. **Returns** `list(matrices, summary, validation)`; each
  `matrices[[method]]` is
  `list(matrix, method, n_variables, n_observations)`, `summary` is
  `list(n_matrices, methods_used, n_properties, n_observations)`, and
  `validation` is empty.
- `analyze_property_distributions_safe(data, properties, config, verbose = FALSE)`
  — performs **no fitting**: for each property with at least
  `config$minimum_observations` (top-level key, default 10) finite
  values it stores
  `list(n_observations, mean, sd, min, max, median, q25, q75)` in
  `fitted_distributions[[prop]]`. `distribution_tests` is always empty;
  `summary` is
  `list(total_properties, analyzed_properties, minimum_observations)`.
- `detect_comprehensive_outliers_safe(data, properties, config, verbose = FALSE)`
  — IQR method only (threshold 1.5) on finite values.
  `property_outliers[[prop]]` is the flat
  `list(n_outliers, outlier_rate, total_observations)`; `summary` is
  `list(total_outliers, properties_analyzed)`.
- `validate_statistical_results_safe(...)` — checks only that
  correlation matrices and property statistics exist (a warning each if
  not); `validation_score` is the mean of two components, each 1.0 if
  present and 0.5 otherwise; `overall_valid` is always `TRUE` and
  `errors` never populated.
- `generate_statistical_quality_report_safe(...)` —
  `overall_quality_score` is the input data-validation score (default
  0.8), `missing_data_handled` a fixed `TRUE`, `recommendations` always
  empty. **Returns**
  `list(overall_quality_score, data_quality, analysis_quality, validation_summary, recommendations)`.
- `filter_valid_numeric_properties(data, properties, verbose = FALSE)` —
  drops properties that are absent or have no finite values (used in
  step 2 of both chains).

### Workflow Validation & Diagnostics (`diagnostics.R` and `diagnostics-checks.R`)

#### 1. `diagnose_workflow()` — Master Diagnostics Entry Point

**Purpose**: Top-level driver that assesses a simulation workflow’s
outputs (Monte Carlo, correlation, GP models, soil-science realism) and
rolls them up into one overall quality assessment.

**Signature**:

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

**Parameters**: - `workflow_results` — list of workflow outputs; the
recognised elements are `simulation_data`, `integrated_data` (with
`original_simulation_data`, `original_metadata`), `gp_models`,
`correlation_matrices`, and `training_data`. See “Expected input shapes”
below. - `original_data` — original SSURGO/NRCS data, used as a
comparison baseline for the coverage and depth-trend checks. -
`validation_config` — validation configuration; `NULL` uses
`default_config("validation")`, a flat list (`run_validation`,
`quality_threshold`, `generate_plots`, `max_outlier_percentage`) that
has none of the per-diagnostic sub-configs, so every diagnostic falls
back to its built-in criteria. Top-level keys actually read:
`quality_weights` (default
[`get_default_quality_weights()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_weights.md)),
`minimum_acceptable_score` (default 0.7), and the optional sub-configs
`monte_carlo`, `correlation`, `gp_models`, `soil_science`. -
`generate_plots` — whether to generate diagnostic plots (Step 7 of the
pipeline). - `output_dir` — directory in which to save plot files
(created if needed); with `NULL` the plot objects are returned but not
written (the correlation before/after plot is always written to a PNG,
in [`tempdir()`](https://rdrr.io/r/base/tempfile.html) when `output_dir`
is `NULL`). - `verbose` — raises the log level to `INFO` for the call
(see
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)).

**Returns**: A `soilSIM_diagnostics` object with `workflow_summary`
(always empty), `monte_carlo_validation`, `correlation_validation`,
`gp_model_validation` (an empty scaffold slot), `gp_models_validation`
(the GP diagnostic result), `soil_science_validation`,
`performance_metrics`, `overall_assessment` (`quality_score`,
`quality_grade`, `component_scores`, `critical_issues`,
`workflow_status`, `confidence_level`, `assessment_metadata`),
`diagnostic_plots`, `recommendations`, and `validation_metadata`
(`timestamp`, `config`, `output_dir`, `r_version`, `package_versions`,
`completion_time`, `validation_duration`).

**Behavior**: (1) builds the result scaffold via
[`initialize_validation_structure()`](https://jjmaynard.github.io/soilSIM/reference/initialize_validation_structure.md);
(2) extracts the recognised components via
[`extract_and_validate_components()`](https://jjmaynard.github.io/soilSIM/reference/extract_and_validate_components.md),
giving each data-frame component a shallow
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
check; (3) runs
[`execute_validation_pipeline()`](https://jjmaynard.github.io/soilSIM/reference/execute_validation_pipeline.md),
which calls
[`diagnose_simulation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation.md)
(if `simulation_data` was supplied),
[`diagnose_correlation_structures()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_correlation_structures.md)
(if `correlation_matrices`),
[`diagnose_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_gp_models.md)
(if `gp_models`), and
[`diagnose_soil_science_realism()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_soil_science_realism.md)
(only if `integrated_data` was supplied, which becomes `final_data`) —
each skipped, not failed, when its component is missing — then
[`calculate_workflow_performance()`](https://jjmaynard.github.io/soilSIM/reference/calculate_workflow_performance.md),
[`assess_workflow_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_workflow_quality.md),
optionally
[`generate_comprehensive_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_comprehensive_diagnostics.md),
and
[`generate_workflow_recommendations()`](https://jjmaynard.github.io/soilSIM/reference/generate_workflow_recommendations.md);
(4) stamps completion time and duration via
[`finalize_validation_results()`](https://jjmaynard.github.io/soilSIM/reference/finalize_validation_results.md).
Every pipeline step is individually `tryCatch`-wrapped, so a missing or
malformed component degrades that step to a
`validation_skipped`/`validation_failed` entry rather than aborting the
call.

**Expected input shapes.** The diagnostics are written for a
*long-format* simulation data frame — one row per horizon per
realization with `cokey`, `simulation_number`, `hzdept_r`, `hzdepb_r`,
and numeric property columns — not for the
`[horizon, property, realization]` array that
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
returns in `$simulation_data`. The distribution-fidelity checks
additionally need `metadata$distribution_parameters[[prop]]`
(`list(family, fit)`, as consumed by
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)),
and the correlation-preservation checks need
`correlation_matrices$global_correlation_matrix`; other matrix entries
in `correlation_matrices` are checked for quality and Cholesky
decomposability. `gp_models` is a
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
result (entries with `type == "stratified_grouped"` and
`$models[[group]]` carrying `gp_model`, `training_data`, `property`).
Inputs that do not match degrade the affected steps to
`validation_failed`/empty results without an error.

#### 2. `generate_validation_report()` (internal)

**Signature**:

``` r

generate_validation_report(
  validation_results,
  output_format = "html",
  output_file = NULL,
  include_plots = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Parameters**: `validation_results` (output of
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)),
`output_format` (`"html"`, `"pdf"`, or `"markdown"`), `output_file`
(defaults to
`soil_simulation_validation_<YYYYmmdd_HHMMSS>.<output_format>` in the
working directory — the extension is the format string, so `"markdown"`
gives `.markdown`), `include_plots` (whether to embed
`validation_results$diagnostic_plots`).

**Returns**: `TRUE`/`FALSE`; invalid parameters or a rendering failure
give `FALSE` with a logged error rather than an exception.

**Behavior**: Validates `output_format`/`include_plots` via
`validate_parameters(strict_mode = TRUE)`, builds report content via
[`create_report_content()`](https://jjmaynard.github.io/soilSIM/reference/create_report_content.md)
(executive summary + detailed results + plots + recommendations +
metadata), then dispatches to
[`generate_html_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_html_report.md),
[`generate_pdf_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_pdf_report.md),
or
[`generate_markdown_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_markdown_report.md).
All three share a dependency-free markdown renderer
([`render_report_as_markdown_lines()`](https://jjmaynard.github.io/soilSIM/reference/render_report_as_markdown_lines.md)
/
[`render_value_as_lines()`](https://jjmaynard.github.io/soilSIM/reference/render_value_as_lines.md))
and use `rmarkdown`/`pandoc`/`tinytex` (all Suggests-only) only when
actually available — HTML falls back to a `<pre>`-wrapped escaped-text
page and PDF to
[`grDevices::pdf()`](https://rdrr.io/r/grDevices/pdf.html) with
paginated monospace text. The executive summary and detailed-results
blocks contain fixed placeholder text for `key_findings`,
`validation_details`, and `methodology`.

#### 3. `assess_workflow_quality()` (internal)

**Signature**:
`assess_workflow_quality(validation_results, validation_config, verbose = ...)`

**Purpose/Behavior**: Computes a per-component quality score (Monte
Carlo, correlation, GP models, soil science) via
[`calculate_component_quality_scores()`](https://jjmaynard.github.io/soilSIM/reference/calculate_component_quality_scores.md),
combines them via
[`calculate_weighted_quality_score()`](https://jjmaynard.github.io/soilSIM/reference/calculate_weighted_quality_score.md)
(weights from `validation_config$quality_weights` or
[`get_default_quality_weights()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_weights.md),
an equal 0.25 split), assigns a grade via
[`determine_quality_grade()`](https://jjmaynard.github.io/soilSIM/reference/determine_quality_grade.md)
(`"Excellent"` ≥ 0.9, `"Good"` ≥ 0.8, `"Acceptable"` ≥ 0.7,
`"Needs Improvement"` ≥ 0.6, else `"Poor"`), and lists
[`identify_critical_issues()`](https://jjmaynard.github.io/soilSIM/reference/identify_critical_issues.md)
(validation failures, an already-present sub-0.6 overall score,
data-quality failures). Because
[`get_default_quality_weights()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_weights.md)
returns a list,
[`weighted.mean()`](https://rspatial.github.io/terra/reference/weighted.mean.html)
rejects it and the weighted score falls back (with a logged warning) to
the unweighted mean of the available component scores; a neutral 0.5 is
returned when there are no scores. **Returns** a
[`create_quality_assessment()`](https://jjmaynard.github.io/soilSIM/reference/create_quality_assessment.md)
list: `quality_score`, `quality_grade`, `component_scores`,
`critical_issues`, `workflow_status` (`"PASSED"` if
`quality_score >= validation_config$minimum_acceptable_score`, default
0.7, else `"FAILED"`), `confidence_level` (via
[`calculate_confidence_level()`](https://jjmaynard.github.io/soilSIM/reference/calculate_confidence_level.md):
`mean * (1 - min(variance, 0.2))`, clamped to `[0, 1]`), and
`assessment_metadata`.

#### 4. `diagnose_simulation()` (internal)

**Signature**:
`diagnose_simulation(monte_carlo_results, original_data = NULL, config = NULL, verbose = ...)`

**Purpose/Behavior**: Validates `monte_carlo_results$simulation_data`
via
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
(requires `cokey`, `simulation_number`), then runs four assessments in
sequence with progress tracking
([`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md)):
[`assess_simulation_convergence()`](https://jjmaynard.github.io/soilSIM/reference/assess_simulation_convergence.md)
(splits the sorted `simulation_number` values into `n_batches`
contiguous batches — default 5 — and checks whether each numeric
property’s batch mean changed by no more than `tolerance`, default 0.05
relative change, between the last two batches),
[`diagnose_simulation_coverage()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation_coverage.md),
[`diagnose_distribution_fidelity()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_distribution_fidelity.md),
and
[`generate_simulation_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_simulation_diagnostics.md)
(defined in `core-montecarlo.R`, called positionally with
`original_data`, `simulation_data`,
`monte_carlo_results$metadata$properties`,
`monte_carlo_results$correlation_structure`, `config`; that function
indexes its second argument as `[horizon, property, realization]`, so
this step only succeeds for the array form of `simulation_data`). With
`config = NULL` it uses `default_config("monte_carlo")`, which returns
the full default configuration, whose keys do not define the per-step
criteria, so the built-in defaults apply. **Returns**
`list(convergence_assessment, coverage_assessment, distribution_assessment, diagnostics_assessment, data_quality)`
plus the scaffold slots `distribution_fidelity` and
`simulation_diagnostics`, which stay empty (the step results are stored
under the `<step>_assessment` names). A failing step becomes
`list(validation_failed = TRUE, error = <message>)`.

#### 5. `diagnose_simulation_coverage()` (internal)

**Signature**:
`diagnose_simulation_coverage(simulation_data, original_data, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(min_coverage_percentile = 0.95, max_extrapolation_factor = 1.2, min_samples_per_group = 10)`
(`min_coverage_percentile` is not read). Identifies numeric properties
(excluding `simulation_number`/`hzdept_r`/`hzdepb_r`) via
[`validate_properties()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties.md),
then for each: if `original_data` is supplied and has a column of the
same name, computes
[`assess_property_coverage()`](https://jjmaynard.github.io/soilSIM/reference/assess_property_coverage.md)
(percentage of the original range overlapped by the simulated range, and
extrapolation beyond the original range centre ± half-span ×
`max_extrapolation_factor`; quality `"good"` if coverage ≥ 90% and no
extrapolation); always computes
[`assess_distributional_coverage()`](https://jjmaynard.github.io/soilSIM/reference/assess_distributional_coverage.md)
(IQR-outlier percentage against `max_outlier_percentage`, default 10,
and the 5th–95th percentile spread relative to the full range; needs ≥ 4
finite values). If `cokey` is present, also
[`assess_group_representation()`](https://jjmaynard.github.io/soilSIM/reference/assess_group_representation.md)
(fraction of `cokey` groups with at least `min_samples_per_group` rows).
**Returns**
`list(parameter_space_coverage = , distributional_coverage = , group_representation = )`.

#### 6. `diagnose_distribution_fidelity()` (internal)

**Signature**:
`diagnose_distribution_fidelity(simulation_data, simulation_metadata, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(ks_test_alpha = 0.05, moment_tolerance = 0.1, quantile_tolerance = 0.05)`.
Runs only when `simulation_metadata$distribution_parameters` exists; for
each property named there, draws a reference sample of probability-point
quantiles from the fitted distribution via `core-distributions.R`’s
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
and compares it against the simulated values three ways:
[`test_distribution_fidelity()`](https://jjmaynard.github.io/soilSIM/reference/test_distribution_fidelity.md)
(two-sample Kolmogorov-Smirnov test; `distribution_match` when p ≥
alpha),
[`compare_distribution_moments()`](https://jjmaynard.github.io/soilSIM/reference/compare_distribution_moments.md)
(relative mean/variance difference),
[`compare_distribution_quantiles()`](https://jjmaynard.github.io/soilSIM/reference/compare_distribution_quantiles.md)
(relative difference at the 10th/50th/90th percentiles). Also runs
IQR-based
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
per property (`outlier_threshold` default 0.05). **Returns**
`list(distribution_tests = , moment_comparisons = , quantile_comparisons = , outlier_assessment = )`
(all empty without `distribution_parameters`).

#### 7. `diagnose_correlation_structures()` (internal)

**Signature**:
`diagnose_correlation_structures(correlation_matrices, simulation_data, config = NULL, verbose = ...)`

**Purpose/Behavior**: Validates `simulation_data` via
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
then runs four steps with progress tracking:
[`validate_correlation_matrix_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix_quality.md)
(positive-definiteness and condition number across every matrix entry,
via
[`assess_correlation_matrix_properties()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_matrix_properties.md)),
[`diagnose_correlation_preservation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_correlation_preservation.md),
[`diagnose_within_depth_correlations()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_within_depth_correlations.md),
[`diagnose_cholesky()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_cholesky.md).
With `config = NULL` it uses `default_config("correlation")` (the full
default configuration), so built-in criteria apply. **Returns**
`list(matrix_quality, preservation, depth_specific, cholesky, data_quality)`
plus the scaffold slots `preservation_assessment`,
`depth_specific_validation`, `cholesky_validation`, which stay empty
(the step results are stored under the step names).

#### 8. `diagnose_correlation_preservation()` (internal)

**Signature**:
`diagnose_correlation_preservation(original_correlations, simulation_data, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(max_correlation_difference = 0.1, correlation_rmse_threshold = 0.05, min_samples_for_validation = 30)`
(only the last is read). Needs at least two numeric properties. Computes
the overall simulated Pearson correlation matrix via
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md)
and compares it against
`original_correlations$global_correlation_matrix` on shared properties
via
[`assess_correlation_differences()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_differences.md)
(element-wise max/mean/RMSE difference). Also recomputes correlations
within up to 5 distinct `hzdept_r` values (the first five in order of
appearance, each with ≥ `min_samples_for_validation` rows) and compares
each against the same *global* original matrix via
[`assess_depth_correlation_preservation()`](https://jjmaynard.github.io/soilSIM/reference/assess_depth_correlation_preservation.md)
(`preservation_quality = max(0, 1 - mean difference)`). **Returns**
`list(overall_preservation = , depth_specific_preservation = , property_specific_preservation = )`
(the last is never populated).

#### 9. `diagnose_within_depth_correlations()` (internal)

**Signature**:
`diagnose_within_depth_correlations(simulation_data, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`depth_bins = c(0, 15, 30, 60, 100, 200)` and
`min_samples_per_bin = 20`. Bins `hzdept_r` via
[`cut()`](https://rdrr.io/r/base/cut.html), computes a Pearson
correlation matrix per bin with enough rows, and records mean absolute
correlation plus
[`assess_correlation_matrix_properties()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_matrix_properties.md)
per bin. Also computes
[`assess_correlation_stability_across_depths()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_stability_across_depths.md)
(stability score = `1 - mean standard deviation` of each pairwise
correlation across bins; bins deviating more than 0.3 from the pairwise
mean are listed as unstable; `"good"` when the score ≥ 0.7). **Returns**
`list(depth_bin_correlations = , correlation_stability = , depth_trend_correlations = )`
(the last is never populated).

#### 10. `diagnose_cholesky()` (internal)

**Signature**:
`diagnose_cholesky(correlation_matrices, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(reconstruction_tolerance = 1e-10, condition_number_threshold = 1e12, eigenvalue_threshold = 1e-8)`
(only the first is read). For every entry of `correlation_matrices` that
is a matrix, runs
[`assess_single_cholesky_decomposition()`](https://jjmaynard.github.io/soilSIM/reference/assess_single_cholesky_decomposition.md)
— an actual [`chol()`](https://rdrr.io/r/base/chol.html) attempt with
Frobenius-norm reconstruction-error measurement (`||L'L - matrix||`),
graded `"excellent"` (≤ tolerance), `"good"` (≤ 1e-6), or `"poor"`.
**Returns**
`list(decomposition_quality = , numerical_stability = , reconstruction_accuracy = )`
(the latter two are never populated).

#### 11. `diagnose_gp_models()` (internal)

**Signature**:
`diagnose_gp_models(gp_models, training_data, config = NULL, verbose = ...)`

**Purpose/Behavior**: Validates `training_data` (if supplied) via
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
then runs four GP-focused steps with progress tracking:
[`diagnose_gp_performance()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_gp_performance.md),
[`diagnose_gp_predictions()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_gp_predictions.md),
[`diagnose_depth_trend_realism()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_depth_trend_realism.md),
[`perform_gp_cross_validation()`](https://jjmaynard.github.io/soilSIM/reference/perform_gp_cross_validation.md).
Only properties whose model `type` is `"stratified_grouped"` are
assessed by the first three. **Returns**
`list(model_performance = , prediction_quality = , depth_trend_realism = , cross_validation = , training_data_quality = )`.

#### 12. `diagnose_gp_performance()` (internal)

**Signature**:
`diagnose_gp_performance(gp_models, training_data, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(max_training_rmse = 0.5, min_r_squared = 0.6, max_condition_number = 1e12)`
(the last is unused). For every property/group model, calls
[`assess_single_gp_performance()`](https://jjmaynard.github.io/soilSIM/reference/assess_single_gp_performance.md),
which takes training RMSE from `core-gp.R`’s
[`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md)
and derives R² as `max(0, 1 - RMSE² / var(training mean_value))`; the
model is `"good"` when RMSE and R² meet the criteria. Aggregates via
[`calculate_overall_gp_performance()`](https://jjmaynard.github.io/soilSIM/reference/calculate_overall_gp_performance.md)
(mean R²/RMSE; `"good"` when mean R² ≥ 0.6). `training_data` is unused.
**Returns**
`list(individual_model_performance = , overall_performance = )`.

#### 13. `diagnose_depth_trend_realism()` (internal)

**Signature**:
`diagnose_depth_trend_realism(gp_models, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`test_depths = seq(0, 200, by = 5)`,
`realistic_ranges = get_realistic_property_ranges()`,
`monotonicity_tolerance = 0.3` and
`gradient_limits = get_realistic_gradients()` (the last two unused). For
each stratified-grouped GP model, predicts a depth trend via
`core-gp.R`’s
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
then
[`assess_trend_realism()`](https://jjmaynard.github.io/soilSIM/reference/assess_trend_realism.md)
reuses `core-gp.R`’s `assess_trend_monotonicity()` and
`assess_realistic_values()` and counts values outside
`criteria$realistic_ranges[[prop]]` (or non-finite predictions when no
range matches). Violations are aggregated via
[`summarize_constraint_violations()`](https://jjmaynard.github.io/soilSIM/reference/summarize_constraint_violations.md)
(`total_violations`, `violation_types`, `overall_compliance`).
**Returns**
`list(trend_predictions = , realism_assessment = , constraint_violations = )`
(`realism_assessment` is never populated; the raw predictions are not
retained).

#### 14. `diagnose_gp_predictions()` (internal)

**Signature**:
`diagnose_gp_predictions(gp_models, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Default criteria
`list(test_depths = seq(0, 150, by = 10), uncertainty_threshold = 0.5, smoothness_criteria = 0.1)`
(`uncertainty_threshold` unused). For each stratified-grouped GP model,
calls
[`validate_single_gp_predictions()`](https://jjmaynard.github.io/soilSIM/reference/validate_single_gp_predictions.md),
which predicts a depth trend and measures smoothness as one minus the
normalized mean absolute second difference of the predicted curve (needs
≥ 3 finite predictions; `"good"` when smoothness ≥
`1 - smoothness_criteria`). **Returns**
`list(prediction_smoothness = , uncertainty_assessment = , extrapolation_behavior = )`
(only `prediction_smoothness` is populated).

#### 15. `perform_gp_cross_validation()` (internal)

**Signature**:
`perform_gp_cross_validation(gp_models, training_data, criteria)`

**Purpose/Behavior**: For each property of `gp_models` that is also a
column of `training_data` (with `hzdept_r`), rescales depths to `[0, 1]`
and runs `core-gp.R`’s
[`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
with `n_folds` folds (default 5) and a fixed exponential kernel,
aggregating the mean CV RMSE and an R² derived from it. It refits on
`training_data` rather than validating the passed models, and fold
assignment uses R’s random number generator with no seed set.
**Returns**
`list(cv_rmse, cv_r_squared, cv_quality, cv_method = "k_fold_gp_cv")`.

#### 16. `diagnose_soil_science_realism()` (internal)

**Signature**:
`diagnose_soil_science_realism(simulation_data, original_data = NULL, config = NULL, verbose = ...)`

**Purpose/Behavior**: Validates `simulation_data` via
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
(requires `cokey`, `hzdept_r`), then runs four steps with progress
tracking:
[`diagnose_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_property_constraints.md),
[`validate_horizon_characteristics()`](https://jjmaynard.github.io/soilSIM/reference/validate_horizon_characteristics.md)
(surface \[`hzdept_r <= 30`\] vs. subsurface fraction of values within
realistic ranges, plus depth-transition smoothness),
[`assess_pedological_relationships()`](https://jjmaynard.github.io/soilSIM/reference/assess_pedological_relationships.md)
(clay–CEC association direction, OM–depth association direction, and the
texture sum, when those columns are present),
[`validate_simulation_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/validate_simulation_depth_trends.md)
(correlation between simulated and original per-depth means for shared
numeric columns, needing ≥ 3 common depths and `original_data`).
**Returns**
`list(property_constraints = , horizon_characteristics = , pedological_relationships = , depth_trend_realism = , data_quality = )`.

#### 17. `diagnose_property_constraints()` (internal)

**Signature**:
`diagnose_property_constraints(simulation_data, criteria = NULL, verbose = ...)`

**Purpose/Behavior**: Defaults to
[`get_default_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_default_property_constraints.md),
which builds `property_ranges` from
[`get_realistic_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/get_realistic_property_ranges.md)
(hardcoded min/max for `clay_total`, `sand_total`, `silt_total`, `ph`,
`bulk_density`, `water_retention_third_bar`, `water_retention_15_bar`,
`om`, `cec`, `rfv`). For each configured property that exactly matches a
column name, counts range violations (also via
[`validate_numeric_ranges()`](https://jjmaynard.github.io/soilSIM/reference/validate_numeric_ranges.md)),
then calls
[`assess_cross_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/assess_cross_property_constraints.md)
(texture sum-to-100 check, tolerance 5, on
`sandtotal`/`claytotal`/`silttotal`, plus explicit `type = "sum"` rules)
and
[`detect_distribution_anomalies()`](https://jjmaynard.github.io/soilSIM/reference/detect_distribution_anomalies.md)
(IQR-outlier counts per numeric column; severity `"none"`, `"minor"`
below 5% of rows, `"major"`). **Returns**
`list(range_violations = , cross_property_violations = , distribution_anomalies = )`.
These names differ from SSURGO’s `_r` columns (see Known limitations).

#### Internal helpers in `diagnostics-checks.R` (grouped by theme)

All non-exported. - *Pipeline scaffolding*:
[`initialize_validation_structure()`](https://jjmaynard.github.io/soilSIM/reference/initialize_validation_structure.md),
[`extract_and_validate_components()`](https://jjmaynard.github.io/soilSIM/reference/extract_and_validate_components.md),
[`execute_validation_pipeline()`](https://jjmaynard.github.io/soilSIM/reference/execute_validation_pipeline.md),
[`finalize_validation_results()`](https://jjmaynard.github.io/soilSIM/reference/finalize_validation_results.md). -
*Monte Carlo sub-checks*:
[`assess_simulation_convergence()`](https://jjmaynard.github.io/soilSIM/reference/assess_simulation_convergence.md),
[`assess_property_coverage()`](https://jjmaynard.github.io/soilSIM/reference/assess_property_coverage.md),
[`assess_distributional_coverage()`](https://jjmaynard.github.io/soilSIM/reference/assess_distributional_coverage.md),
[`assess_group_representation()`](https://jjmaynard.github.io/soilSIM/reference/assess_group_representation.md),
[`test_distribution_fidelity()`](https://jjmaynard.github.io/soilSIM/reference/test_distribution_fidelity.md),
[`compare_distribution_moments()`](https://jjmaynard.github.io/soilSIM/reference/compare_distribution_moments.md),
[`compare_distribution_quantiles()`](https://jjmaynard.github.io/soilSIM/reference/compare_distribution_quantiles.md). -
*Correlation sub-checks*:
[`validate_correlation_matrix_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix_quality.md)
(`positive_definite`, max `condition_number`, `matrix_quality`),
[`assess_correlation_differences()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_differences.md),
[`assess_depth_correlation_preservation()`](https://jjmaynard.github.io/soilSIM/reference/assess_depth_correlation_preservation.md),
[`assess_correlation_matrix_properties()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_matrix_properties.md)
(positive-definite when all eigenvalues exceed −1e-8; condition number =
max eigenvalue / smallest eigenvalue above 1e-12),
[`assess_correlation_stability_across_depths()`](https://jjmaynard.github.io/soilSIM/reference/assess_correlation_stability_across_depths.md),
[`assess_single_cholesky_decomposition()`](https://jjmaynard.github.io/soilSIM/reference/assess_single_cholesky_decomposition.md). -
*GP sub-checks*:
[`assess_single_gp_performance()`](https://jjmaynard.github.io/soilSIM/reference/assess_single_gp_performance.md),
[`calculate_overall_gp_performance()`](https://jjmaynard.github.io/soilSIM/reference/calculate_overall_gp_performance.md),
[`assess_trend_realism()`](https://jjmaynard.github.io/soilSIM/reference/assess_trend_realism.md),
[`summarize_constraint_violations()`](https://jjmaynard.github.io/soilSIM/reference/summarize_constraint_violations.md),
[`validate_single_gp_predictions()`](https://jjmaynard.github.io/soilSIM/reference/validate_single_gp_predictions.md),
[`perform_gp_cross_validation()`](https://jjmaynard.github.io/soilSIM/reference/perform_gp_cross_validation.md). -
*Soil-science sub-checks*:
[`get_default_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_default_property_constraints.md),
[`assess_cross_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/assess_cross_property_constraints.md),
[`detect_distribution_anomalies()`](https://jjmaynard.github.io/soilSIM/reference/detect_distribution_anomalies.md),
[`validate_horizon_characteristics()`](https://jjmaynard.github.io/soilSIM/reference/validate_horizon_characteristics.md),
[`assess_pedological_relationships()`](https://jjmaynard.github.io/soilSIM/reference/assess_pedological_relationships.md),
[`validate_simulation_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/validate_simulation_depth_trends.md). -
*Scoring*:
[`calculate_workflow_performance()`](https://jjmaynard.github.io/soilSIM/reference/calculate_workflow_performance.md)
(`processing_efficiency`, `validation_coverage`, `overall_performance`),
`calculate_monte_carlo_score()`, `calculate_correlation_score()`,
`calculate_gp_model_score()`, `calculate_soil_science_score()`,
[`calculate_component_quality_scores()`](https://jjmaynard.github.io/soilSIM/reference/calculate_component_quality_scores.md),
[`calculate_weighted_quality_score()`](https://jjmaynard.github.io/soilSIM/reference/calculate_weighted_quality_score.md),
[`determine_quality_grade()`](https://jjmaynard.github.io/soilSIM/reference/determine_quality_grade.md),
[`identify_critical_issues()`](https://jjmaynard.github.io/soilSIM/reference/identify_critical_issues.md),
[`create_quality_assessment()`](https://jjmaynard.github.io/soilSIM/reference/create_quality_assessment.md),
[`calculate_confidence_level()`](https://jjmaynard.github.io/soilSIM/reference/calculate_confidence_level.md),
[`generate_workflow_recommendations()`](https://jjmaynard.github.io/soilSIM/reference/generate_workflow_recommendations.md)
(fixed strings when the overall score is below 0.8 or critical issues
exist). - *Report rendering and plotting*:
[`create_report_content()`](https://jjmaynard.github.io/soilSIM/reference/create_report_content.md),
[`create_executive_summary()`](https://jjmaynard.github.io/soilSIM/reference/create_executive_summary.md),
[`create_detailed_results()`](https://jjmaynard.github.io/soilSIM/reference/create_detailed_results.md),
[`render_report_as_markdown_lines()`](https://jjmaynard.github.io/soilSIM/reference/render_report_as_markdown_lines.md),
[`render_value_as_lines()`](https://jjmaynard.github.io/soilSIM/reference/render_value_as_lines.md)
(renders lists as nested bullets and classed objects by class name only,
never calling [`print()`](https://rdrr.io/r/base/print.html)),
[`escape_html_text()`](https://jjmaynard.github.io/soilSIM/reference/escape_html_text.md),
[`generate_html_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_html_report.md),
[`generate_markdown_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_markdown_report.md),
[`generate_pdf_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_pdf_report.md),
[`theme_soil_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/theme_soil_diagnostics.md),
[`save_diagnostic_plot()`](https://jjmaynard.github.io/soilSIM/reference/save_diagnostic_plot.md),
[`generate_comprehensive_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_comprehensive_diagnostics.md).
The last builds five independently guarded plot categories —
simulated-property histograms, correlation before/after (`corrplot`,
PNG), GP depth-trend lines, property range-violation bars, and component
quality scores — each degrading to an empty list when its inputs or the
Suggests package (`ggplot2`, `corrplot`) are missing. - *Static
reference data*:
[`get_default_quality_weights()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_weights.md)
(four equal 0.25 weights, returned as a list),
[`get_realistic_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/get_realistic_property_ranges.md),
[`get_realistic_gradients()`](https://jjmaynard.github.io/soilSIM/reference/get_realistic_gradients.md)
(not consumed by any check).

## Known limitations

- **Component scores.** The `calculate_*_score()` helpers read result
  locations that the current diagnostics do not populate
  (`coverage_assessment$overall_coverage`,
  `distribution_fidelity$overall_fidelity`,
  `preservation_assessment$overall_preservation`,
  `matrix_quality$overall_quality`,
  `depth_trend_realism$overall_realism_score`,
  `property_constraints$overall_compliance`,
  `pedological_relationships$overall_adherence`), and the GP score is
  taken from the empty scaffold slot `gp_model_validation` rather than
  `gp_models_validation`. In practice the Monte Carlo score is 1.0 or
  0.5 from the convergence flag and the other component scores are `NA`
  (dropped from the mean), so `overall_assessment$quality_score` is
  dominated by that flag. The detailed sub-check results in each
  `*_validation` element are unaffected.
- **Weights.** The default weights are a list, so the overall score is
  an unweighted mean of the available component scores.
- **Simulation-data shape.**
  [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
  needs a long-format simulation data frame plus
  `metadata$distribution_parameters` and
  `correlation_matrices$global_correlation_matrix`;
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
  output has a `[horizon, property, realization]` array and does not
  carry those structures, so passing it directly leaves most Monte
  Carlo/correlation steps at `validation_failed` or empty.
- **Column names in soil-science checks.**
  [`get_realistic_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/get_realistic_property_ranges.md)
  (`clay_total`, `sand_total`, `ph`, `bulk_density`, `om`, `cec`, …) and
  the texture/pedology checks (`sandtotal`, `claytotal`, `silttotal`,
  `cec7`, `om`) use names that differ from the SSURGO `_r` columns, so
  on `_r`-named data those checks find no columns and return `NA`/empty.
- **Flat-only config keys.** In
  [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
  `missing_value_strategy`, `stratify_by_horizon`, `quality_thresholds`,
  and `return_processed_data` are read only from the top level of the
  merged config.
  `get_default_quality_thresholds()$max_missing_percentage` is 20 (a
  percentage) while
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
  compares column missing *fractions*, so the default threshold flags no
  column.
- **Unguarded Shapiro-Wilk.**
  [`compute_property_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_property_statistics.md)
  errors for a property with fewer than three finite or only constant
  values, and that step of
  [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
  is not wrapped in `tryCatch`.
- **Distribution quality in the composite score** is always 1.0 (see
  [`generate_statistical_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_statistical_quality_report.md)),
  and
  [`validate_correlation_matrices()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrices.md)
  never marks a result invalid.

## Internal Connections

    statistics.R
    ========================================================================
    analyze_soil_statistics(use_enhanced_chain=)         [MASTER — statistics.R]
    ├── merge_configurations(default_statistics_config(), analysis_config)   [config.R]
    ├── validate_data_quality()                          [utils.R]
    ├── identify_numeric_soil_properties()
    ├── filter_valid_numeric_properties()
    ├── validate_properties_with_synonyms()              [property-names.R]
    ├── handle_missing_values()                          [utils.R]
    ├── run_comprehensive_correlation_analysis[_safe]()  ← _safe if !use_enhanced_chain
    │   └── safe_correlation()                           [utils.R]
    ├── analyze_property_distributions[_safe]()          ← _safe = descriptive only
    ├── detect_comprehensive_outliers[_safe]()
    │   └── detect_outliers()                            [utils.R]
    ├── compute_property_statistics()
    │   ├── compute_confidence_intervals()               [utils.R]
    │   ├── calculate_skewness() / calculate_kurtosis()
    │   └── shapiro.test()                               [stats]
    ├── validate_statistical_results[_safe]()
    ├── generate_statistical_quality_report[_safe]()
    └── new_soilSIM_statistics()                         [classes.R]

      The enhanced functions below are reachable from analyze_soil_statistics()
      via `use_enhanced_chain = TRUE` (default FALSE runs the "_safe" chain).
      They are also exported and usable standalone.

    run_comprehensive_correlation_analysis()             [exported]
    ├── safe_correlation()                               [utils.R]
    ├── calculate_condition_number()
    ├── compute_stratified_correlations()
    │   └── safe_correlation()                           [utils.R]
    ├── analyze_texture_correlations()
    │   └── ilr_forward()                                [core-distributions.R]
    ├── validate_correlation_matrices()
    │   └── validate_correlation_matrix()                [core-distributions.R]
    └── generate_correlation_summary()

    analyze_property_distributions()                     [exported]
    ├── fit_property_distributions()
    │   ├── distributions_for_properties()
    │   ├── fit_single_distribution()
    │   │   └── fitdistrplus::fitdist()                  [fitdistrplus]
    │   └── rank_distribution_fits()
    ├── perform_distribution_tests()
    │   ├── fit_single_distribution()  (per candidate)
    │   └── fitdistrplus::gofstat()                      [fitdistrplus]
    └── assess_overall_distributions()

    detect_comprehensive_outliers()                      [exported]
    ├── detect_outliers()                                [utils.R]  (per method)
    ├── detect_multivariate_outliers()
    │   └── Matrix::nearPD() / stats::mahalanobis()      [Matrix, stats]
    └── generate_outlier_summary()

    validate_statistical_results()                       [exported]
    ├── validate_correlation_matrices()
    ├── validate_distribution_analysis()   (no-fit, non-zero convergence,
    │                                       non-finite aic/bic/loglik/param_sd)
    ├── validate_outlier_analysis()        (outlier_rate over threshold,
    │                                       non-finite multivariate stats)
    └── calculate_overall_validation_score()

    generate_statistical_quality_report()                [exported]
    ├── calculate_overall_statistics_quality_score()
    ├── calculate_missing_data_improvement()
    ├── assess_correlation_quality()
    ├── assess_distribution_quality()
    ├── assess_outlier_quality()
    └── generate_analysis_recommendations()


    diagnostics.R / diagnostics-checks.R
    ========================================================================
    diagnose_workflow()                          [MASTER — diagnostics.R, exported]
    ├── initialize_validation_structure()
    ├── extract_and_validate_components()
    │   └── validate_data_quality()                       [utils.R]
    ├── execute_validation_pipeline()
    │   ├── diagnose_simulation()          (if simulation_data found)
    │   │   ├── assess_simulation_convergence()
    │   │   ├── diagnose_simulation_coverage()
    │   │   │   ├── assess_property_coverage()
    │   │   │   ├── assess_distributional_coverage()
    │   │   │   │   └── detect_outliers()                 [utils.R]
    │   │   │   └── assess_group_representation()
    │   │   ├── diagnose_distribution_fidelity()
    │   │   │   ├── test_distribution_fidelity()
    │   │   │   ├── compare_distribution_moments()
    │   │   │   ├── compare_distribution_quantiles()
    │   │   │   │    (all three via quantile_from_fit() [core-distributions.R])
    │   │   │   └── detect_outliers()                     [utils.R]
    │   │   └── generate_simulation_diagnostics()          [core-montecarlo.R]
    │   ├── diagnose_correlation_structures()       (if correlation_matrices found)
    │   │   ├── validate_correlation_matrix_quality()
    │   │   │   └── assess_correlation_matrix_properties()
    │   │   ├── diagnose_correlation_preservation()
    │   │   │   ├── safe_correlation()                     [utils.R]
    │   │   │   ├── assess_correlation_differences()
    │   │   │   └── assess_depth_correlation_preservation()
    │   │   ├── diagnose_within_depth_correlations()
    │   │   │   ├── safe_correlation()                     [utils.R]
    │   │   │   ├── assess_correlation_matrix_properties()
    │   │   │   └── assess_correlation_stability_across_depths()
    │   │   └── diagnose_cholesky()
    │   │       └── assess_single_cholesky_decomposition()
    │   ├── diagnose_gp_models()            (if gp_models found)
    │   │   ├── diagnose_gp_performance()
    │   │   │   ├── assess_single_gp_performance()
    │   │   │   │   └── calculate_model_diagnostics()      [core-gp.R]
    │   │   │   └── calculate_overall_gp_performance()
    │   │   ├── diagnose_gp_predictions()
    │   │   │   └── validate_single_gp_predictions()
    │   │   │       └── predict_gp_depth_trends()          [core-gp.R]
    │   │   ├── diagnose_depth_trend_realism()
    │   │   │   ├── assess_trend_realism()
    │   │   │   │   ├── assess_trend_monotonicity()        [core-gp.R]
    │   │   │   │   └── assess_realistic_values()          [core-gp.R]
    │   │   │   └── summarize_constraint_violations()
    │   │   └── perform_gp_cross_validation()
    │   │       └── k_fold_gp_cv()                         [core-gp.R]
    │   ├── diagnose_soil_science_realism()         (if integrated_data / final_data found)
    │   │   ├── diagnose_property_constraints()
    │   │   │   ├── get_default_property_constraints()
    │   │   │   ├── validate_numeric_ranges()              [utils.R]
    │   │   │   ├── assess_cross_property_constraints()
    │   │   │   └── detect_distribution_anomalies()
    │   │   │       └── detect_outliers()                  [utils.R]
    │   │   ├── validate_horizon_characteristics()
    │   │   ├── assess_pedological_relationships()
    │   │   └── validate_simulation_depth_trends()
    │   ├── calculate_workflow_performance()
    │   ├── assess_workflow_quality()
    │   │   ├── calculate_component_quality_scores()
    │   │   │   ├── calculate_monte_carlo_score()
    │   │   │   ├── calculate_correlation_score()
    │   │   │   ├── calculate_gp_model_score()
    │   │   │   └── calculate_soil_science_score()
    │   │   ├── calculate_weighted_quality_score()
    │   │   ├── determine_quality_grade()
    │   │   ├── identify_critical_issues()
    │   │   └── create_quality_assessment()
    │   │       └── calculate_confidence_level()
    │   ├── generate_comprehensive_diagnostics()    (if generate_plots)
    │   │   └── ggplot2 / corrplot (Suggests-only, degrades to empty list)
    │   └── generate_workflow_recommendations()
    ├── finalize_validation_results()
    └── new_soilSIM_diagnostics()                            [classes.R]

    generate_validation_report()                          [internal, standalone]
    ├── validate_parameters()                              [config.R]
    ├── create_report_content()
    │   ├── create_executive_summary()
    │   └── create_detailed_results()
    └── generate_html_report() / generate_pdf_report() / generate_markdown_report()
        └── render_report_as_markdown_lines()
            └── render_value_as_lines()

## Dependencies

**From within soilSIM**: - `R/logging.R` —
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md),
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md),
[`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md). -
`R/config.R` —
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md),
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md). -
`R/property-names.R` —
[`validate_properties()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties.md),
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md). -
`R/utils.R` —
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
[`validate_numeric_ranges()`](https://jjmaynard.github.io/soilSIM/reference/validate_numeric_ranges.md),
[`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md),
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md),
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md),
[`compute_confidence_intervals()`](https://jjmaynard.github.io/soilSIM/reference/compute_confidence_intervals.md),
[`get_default_quality_thresholds()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_thresholds.md),
[`get_package_versions()`](https://jjmaynard.github.io/soilSIM/reference/get_package_versions.md)
(see
[Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md)). -
`R/classes.R` —
[`new_soilSIM_statistics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_statistics.md),
[`new_soilSIM_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_diagnostics.md). -
`R/core-distributions.R` —
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
(isometric log-ratio transform for compositional texture correlation),
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
(singular; the per-matrix check behind
[`validate_correlation_matrices()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrices.md),
plural, in `statistics.R`),
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
(theoretical quantiles from a fitted distribution, used by the Monte
Carlo fidelity checks). - `R/core-gp.R` —
[`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md),
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
`assess_trend_monotonicity()`, `assess_realistic_values()`,
[`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
— consumed only by the GP diagnostics in `diagnostics-checks.R`. -
`R/core-montecarlo.R` —
[`generate_simulation_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_simulation_diagnostics.md),
called from
[`diagnose_simulation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation.md). -
`R/adapter-ssurgo-infill.R` —
[`create_validation_config()`](https://jjmaynard.github.io/soilSIM/reference/create_validation_config.md)
is referenced in the
[`assess_cross_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/assess_cross_property_constraints.md)
documentation for the rule shape.

**External packages**: - `fitdistrplus` (Imports) — `fitdist()` and
`gofstat()`, the basis of
[`fit_single_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fit_single_distribution.md)
/
[`perform_distribution_tests()`](https://jjmaynard.github.io/soilSIM/reference/perform_distribution_tests.md);
guarded with [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)
and a [`stop()`](https://rdrr.io/r/base/stop.html) carrying an install
hint. - `stats` — [`cor()`](https://rdrr.io/r/stats/cor.html),
[`cov()`](https://rdrr.io/r/stats/cor.html),
[`mahalanobis()`](https://rdrr.io/r/stats/mahalanobis.html),
[`chol()`](https://rdrr.io/r/base/chol.html),
[`eigen()`](https://rdrr.io/r/base/eigen.html),
[`quantile()`](https://rspatial.github.io/terra/reference/quantile.html),
[`sd()`](https://rdrr.io/r/stats/sd.html),
[`var()`](https://rdrr.io/r/stats/cor.html),
[`shapiro.test()`](https://rdrr.io/r/stats/shapiro.test.html),
[`ks.test()`](https://rdrr.io/r/stats/ks.test.html),
[`qchisq()`](https://rdrr.io/r/stats/Chisquare.html),
[`weighted.mean()`](https://rspatial.github.io/terra/reference/weighted.mean.html),
[`complete.cases()`](https://rdrr.io/r/stats/complete.cases.html). -
`Matrix` — `nearPD()`, used to repair a non-positive-definite covariance
matrix before Mahalanobis distance computation in
[`detect_multivariate_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_multivariate_outliers.md). -
`dplyr` / `tidyr` —
[`dplyr::filter()`](https://dplyr.tidyverse.org/reference/filter.html)
(depth/bin subsetting in `diagnostics.R`),
[`tidyr::pivot_longer()`](https://tidyr.tidyverse.org/reference/pivot_longer.html)
/
[`dplyr::everything()`](https://tidyselect.r-lib.org/reference/everything.html)
(Monte Carlo diagnostic plot reshaping). - `ggplot2`, `corrplot`
(Suggests-only) — diagnostic plot rendering in
[`generate_comprehensive_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/generate_comprehensive_diagnostics.md);
each plot category checks availability first and degrades to an empty
list. - `rmarkdown`, `tinytex` (Suggests-only) — richer HTML/PDF report
rendering, with a dependency-free fallback in both cases. - `grDevices`,
`graphics` — PDF/PNG output for the report fallback and the correlation
plot.

**Upstream/downstream soilSIM functional groups**: - **Upstream (feeds
this group)**: Data Acquisition & Processing
(`adapter-ssurgo-acquire.R`, `adapter-ssurgo-process.R`,
`adapter-ssurgo-infill.R`) supplies the `processed_data` consumed by
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md). -
**Downstream/consumers (validated by this group, not fed by it)**:
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
and its sub-diagnostics are the quality gate for the Monte Carlo
simulation group (`core-montecarlo.R`), the GP depth-trend modeling
group (`core-gp.R`), and the correlation/multivariate adjustment group
(`core-correlations.R`, `core-gp.R`) — this group consumes their
*output* (`simulation_data`, `gp_models`, `correlation_matrices`) purely
for assessment and does not feed data back into them. No function
outside this group calls into it.

## Data Flow In/Out

**In**: -
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
— a processed SSURGO horizon data frame (post-infilling), with `cokey`,
`hzdept_r`, and numeric `_r` property columns. -
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
— a `workflow_results` list assembled from one or more upstream stages:
`simulation_data` (long data frame) with optional `metadata`,
`integrated_data` (final simulation data for the soil-science checks),
`gp_models` (from GP modeling), `correlation_matrices` (including
`global_correlation_matrix`), `training_data`; plus optionally
`original_data` for before/after comparison.

**Out**: -
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
— a `soilSIM_statistics` report: correlation matrices (global +
optionally stratified/texture-specific), distribution summaries or fits,
outlier flags/counts, per-property descriptive statistics with
confidence intervals, a results-validation block, and an overall quality
report/score. -
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
— a `soilSIM_diagnostics` report: per-subsystem validation blocks (Monte
Carlo, correlation, GP, soil science), workflow performance metrics, an
overall quality score/grade/pass-fail status, optional diagnostic plot
objects/file paths, and a list of textual recommendations — suitable for
`soilSIM:::generate_validation_report()` to render as HTML/PDF/Markdown.

## Usage Example

``` r

library(soilSIM)

# Statistical characterization of processed SSURGO data
stats_result <- analyze_soil_statistics(
  processed_data,
  analysis_config = list(
    stratify_by_horizon = TRUE,
    minimum_observations = 10
  ),
  correlation_methods = c("pearson", "spearman")
)
stats_result$quality_report$overall_quality_score
stats_result$property_statistics$claytotal_r$mean

# Enhanced chain: parametric fits, per-method + multivariate outliers, ILR texture correlations
stats_enhanced <- analyze_soil_statistics(processed_data, use_enhanced_chain = TRUE)
names(stats_enhanced$distribution_analysis$fitted_distributions$om_r)  # families, best AIC first

# End-to-end diagnostics of a completed simulation workflow.
# simulation_df is a long data frame: cokey, simulation_number, hzdept_r, hzdepb_r, property columns.
validation_result <- diagnose_workflow(
  workflow_results = list(
    simulation_data = simulation_df,
    gp_models = gp_models,
    correlation_matrices = list(global_correlation_matrix = cor_matrix),
    training_data = training_df
  ),
  original_data = processed_data,
  generate_plots = FALSE
)

validation_result$overall_assessment$quality_grade    # e.g. "Good"
validation_result$overall_assessment$workflow_status  # "PASSED" or "FAILED"
summary(validation_result)

# Render a report (internal function)
soilSIM:::generate_validation_report(validation_result, output_format = "markdown",
                                     output_file = "validation_report.md")
```
