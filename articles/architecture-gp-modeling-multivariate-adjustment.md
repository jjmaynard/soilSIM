# GP Depth Modeling & Multivariate Adjustment

## Overview

This functional area lives in one file, `R/core-gp.R` (two help-topic
anchors, `gp_modeling` and `multivariate_adjustment`). The first half
prepares NRCS/SSURGO component-horizon data and fits Gaussian Process
(GP) models of how each soil property trends with depth, stratified by
soil group (series, taxonomic class, particle-size class, etc., with
hierarchical fallback to coarser groupings when a stratum is too
sparse). The second half takes Monte Carlo simulation output (see the
Monte Carlo simulation engine module) and, per component (cokey), adds
vertical (depth-to-depth) correlation while preserving the
*within-depth* correlation structure between properties (e.g. clay
vs. bulk density vs. pH).

A GP depth model can supply two separate things, and the two entry paths
use them differently:

| From the GP | Local path (SSURGO simulation) | Regional path (user-driven) |
|----|----|----|
| Mean trend: the predicted value at each depth | Not applied | Depth means move to the prediction |
| Length scale: how fast correlation fades with distance | Sets the depth correlation | Sets the depth correlation |

In the SSURGO simulation pipeline the entry point is the per-cokey local
GP step
([`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
called through
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md)
in `adapter-ssurgo-simulate.R`). It only reorders each depth’s draws
across simulations, so every depth keeps the values, mean and spread it
was simulated with; what changes is which values go together in one
simulated profile. The regional NRCS GP models
([`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md))
and the whole-dataset integrator
([`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md))
are user-driven and have no caller elsewhere in the package.

Two vertical-correlation methods are available, selected via
`config$monte_carlo$vertical_correlation_method` (read by
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md);
the config must be nested as `list(monte_carlo = list(...))`, and a
missing config or key means `"joint_copula"`):

- **`"joint_copula"`** (the default) - draws depth correlation and
  property correlation *simultaneously* from a single
  Kronecker-separable joint distribution
  ([`sample_joint_depth_property_copula()`](https://jjmaynard.github.io/soilSIM/reference/sample_joint_depth_property_copula.md),
  [`apply_copula_to_marginals()`](https://jjmaynard.github.io/soilSIM/reference/apply_copula_to_marginals.md),
  [`preserve_correlation_structure_joint()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure_joint.md)),
  so both are satisfied by construction. The depth kernel’s length-scale
  is reused from the already-fitted GP model
  ([`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
  [`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md)),
  and can optionally be gated against genuine horizon discontinuities
  via OSD-derived boundary distinctness
  (`config$monte_carlo$vertical_correlation_gating = TRUE`, off by
  default pending calibration - see
  [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
  in the profile/component simulation module).
- **`"gp_quantile_retrofit"`** (an explicit opt-out; any value other
  than exactly `"joint_copula"` selects it inside
  [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)) -
  scales each realization at each depth by the GP mean ratio to the
  previous depth and rank-remaps the result onto that depth’s own
  distribution
  ([`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md)),
  so every realization keeps its surface rank at every depth. Real-AOI
  validation found this induces spurious near-perfect (`>0.99`)
  correlation across the entire depth profile regardless of physical
  distance, independent of the GP model’s own fitted smoothness - the
  motivation for the `"joint_copula"` default.

Organic (O) horizons: nothing in this file is organic-specific. The
organic-horizon simulation redesign keeps O horizons in the simulated
data at their true depths, so the local depth-trend adjustment treats
their `hzdept_r` values like any other depths. Training-data preparation
still removes unsuitable horizons with
`is_unsuitable(processed_data, strict_mode = TRUE)` (its
`exclude_organic` argument keeps its default `FALSE`).

### Exported vs. internal

Exported (13):
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md),
[`select_optimal_grouping()`](https://jjmaynard.github.io/soilSIM/reference/select_optimal_grouping.md),
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md),
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md),
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
[`validate_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/validate_gp_models.md),
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md),
[`validate_joint_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/validate_joint_correlation_structure.md),
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md),
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md),
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md).

Everything else in `core-gp.R` is internal (reach it with `soilSIM:::`):
notably
[`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md),
[`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md),
[`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md),
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md),
[`preserve_correlation_structure_joint()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure_joint.md),
[`sample_joint_depth_property_copula()`](https://jjmaynard.github.io/soilSIM/reference/sample_joint_depth_property_copula.md),
[`apply_copula_to_marginals()`](https://jjmaynard.github.io/soilSIM/reference/apply_copula_to_marginals.md),
[`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md),
[`fit_local_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_models.md),
[`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md),
[`export_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/export_gp_models.md),
[`load_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/load_gp_models.md).

The S3 class of the fitted model set is defined in `R/classes.R`:
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
returns an object of class `soilSIM_gp_models` (constructor
[`new_soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_gp_models.md)),
with [`print()`](https://rdrr.io/r/base/print.html),
[`predict()`](https://rdrr.io/r/stats/predict.html)
(`predict(models, new_depths, property, group = NULL)`, a wrapper over
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md))
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

## Core Functions

### Training-data preparation

#### `prepare_nrcs_training_data()`

``` r

prepare_nrcs_training_data(
  nrcs_combined_data,
  grouping_strategy = "auto",
  min_profiles_per_group = 3,
  min_observations_per_group = 15,
  target_min_groups = 3,
  max_depth = 250,
  validation_config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Turn raw combined NRCS component/horizon data into a
cleaned, grouped training set ready for
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md).
**Parameters**:

- `nrcs_combined_data` - combined NRCS data with horizon and component
  information (must contain `cokey`, `hzdept_r`).
- `grouping_strategy` - `"auto"` triggers
  [`select_optimal_grouping()`](https://jjmaynard.github.io/soilSIM/reference/select_optimal_grouping.md);
  otherwise one of `"soil_series"`, `"taxonomic_class"`,
  `"particle_size"`, `"soil_grtgroup"`, `"soil_suborder"`,
  `"soil_order"`, `"none"`.
- `min_profiles_per_group` / `min_observations_per_group` - minimum
  distinct `cokey`s / total rows a group must have to be considered
  adequate.
- `target_min_groups` - minimum number of adequate groups the
  auto-selector wants to find before accepting a strategy.
- `max_depth` - default `DEFAULT_MAX_DEPTH_CM` (250); horizons with
  `hzdepb_r` beyond this (cm) are dropped.
- `validation_config` - quality-threshold config passed to
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md);
  defaults to `default_config("validation")`.
- `verbose` - temporarily raises the log level to INFO for the call.

**Returns**: A data frame (arranged by `cokey`, `hzdept_r`) with the
input columns plus standardized property columns (`clay_pct`,
`sand_pct`, `silt_pct`, `pH`, `organic_matter`, `bulk_density`, `cec`,
`awc`), `unsuitable_horizon`, `depth_midpoint`, and `soil_group`; only
rows belonging to groups with at least `min_observations_per_group` rows
remain. **Algorithm**: Runs
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
(a failed check only logs a warning), standardizes property names via
`standardize_property_names(target_standard = "ssurgo")`, computes the
`unsuitable_horizon` flag with
`is_unsuitable(processed_data, strict_mode = TRUE)` (precomputed because
the function needs the data frame as a named argument) and filters those
horizons out, auto-selects a grouping strategy if requested, reconciles
`hzdept_r`/`hzdepb_r` (a missing `hzdept_r` comes from `_l`/`_h`
midpoints, a missing `hzdepb_r` is `hzdept_r + 10`; rows with
`hzdept_r >= 0` and `hzdepb_r <= max_depth` remain), coalesces synonym
columns into the eight standard property names via
[`safe_coalesce()`](https://jjmaynard.github.io/soilSIM/reference/safe_coalesce.md)
(e.g. `claytotal_r`/`clay_r`/`clay` -\> `clay_pct`,
`ph1to1h2o_r`/`pH_r`/`pH`/`ph_r` -\> `pH`, `om_r` -\> `organic_matter`,
`dbovendry_r`/`dbthirdbar_r` -\> `bulk_density`, `cec7_r` -\> `cec`),
assigns `soil_group` via
[`create_soil_groups()`](https://jjmaynard.github.io/soilSIM/reference/create_soil_groups.md),
drops unknown/NA groups and groups below `min_observations_per_group`,
and logs a processing summary (`generate_gp_processing_summary()`).

#### `select_optimal_grouping()`

``` r

select_optimal_grouping(data, min_profiles, min_obs, target_groups,
                        verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Pick the finest available soil-grouping strategy (series
before taxonomic class before particle size, etc.) that yields at least
`target_groups` adequate groups. **Parameters**: `data` - input NRCS
data; `min_profiles`/`min_obs` - per-group thresholds; `target_groups` -
minimum adequate-group count sought. **Returns**: The selected strategy
name (character), or the strategy with the most adequate groups (with a
warning) if none meets the target. **Algorithm**: Iterates the hierarchy
`soil_series (compname) -> taxonomic_class (taxclname) -> particle_size (taxpartsize) -> soil_grtgroup (taxgrtgroup) -> soil_suborder (taxsuborder) -> soil_order (taxorder) -> none`,
skipping strategies whose required column is absent, builds a test
grouping via
[`create_test_grouping()`](https://jjmaynard.github.io/soilSIM/reference/create_test_grouping.md),
computes per-group profile/observation/depth-range statistics (a group
is adequate with `>= min_profiles` cokeys, `>= min_obs` rows and `>= 20`
cm of `hzdept_r` range), and returns the first strategy meeting
`n_adequate_groups >= target_groups`.

#### `validate_training_groups()` (internal)

``` r

validate_training_groups(
  processed_data,
  properties = c("clay_pct", "sand_pct", "pH", "organic_matter"),
  min_profiles = 3,
  min_observations = 15,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Assess whether the grouped training data is adequate for
reliable GP model fitting. **Parameters**: `processed_data` - output of
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md);
`properties` - which columns to check coverage for;
`min_profiles`/`min_observations` - per-group adequacy thresholds.
**Returns**: A list with `overall_adequacy` (logical; `FALSE` when fewer
than two groups are adequate), `group_validation` (per-group adequacy
data frame), `property_coverage` (per-property, per-group coverage data
frames), and `recommendations` (character vector of warnings, e.g.
“Insufficient adequate groups” or low-coverage notices). **Algorithm**:
Summarizes `n_profiles`, `n_observations`, and `depth_range` per
`soil_group`, flags groups meeting all three adequacy criteria, and for
each requested property computes per-group non-NA coverage rate among
adequate groups, emitting a recommendation when overall coverage falls
below 30%.

### GP model fitting

#### `fit_depth_gp_models()` - Master Fitting Function

``` r

fit_depth_gp_models(
  processed_nrcs_data,
  properties = c("clay_pct", "sand_pct", "pH", "organic_matter"),
  min_profiles_per_group = 3,
  min_observations_per_group = 15,
  optimize_hyperparameters = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Build one GP depth-trend model per (property, soil-group)
combination, with automatic hierarchical fallback for undersized groups.
**Parameters**: `processed_nrcs_data` - output of
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md);
`properties` - properties to model (a property missing from the data is
skipped with a warning);
`min_profiles_per_group`/`min_observations_per_group` - adequacy
thresholds used by the fallback grouping; `optimize_hyperparameters` -
whether to run cross-validated correlation-family selection
([`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md))
or fit a single default GP. **Returns**: An object of class
`soilSIM_gp_models` (a named list keyed by property), each element
`list(type = "stratified_grouped", models = <list of per-group model objects>, grouping_summary, model_diagnostics, property, n_groups, total_training_points)`,
plus a `model_summary` element from `create_model_summary()`
(`properties_modeled`, `total_models`, `timestamp`,
`training_data_summary`). **Algorithm**: For each property, calls
[`apply_hierarchical_grouping()`](https://jjmaynard.github.io/soilSIM/reference/apply_hierarchical_grouping.md)
to assign every row a `final_group`: a group that is inadequate for that
property is relabeled through the row’s own taxonomy
(`fallback_particle_<taxpartsize>` -\> `fallback_grtgroup_<taxgrtgroup>`
-\> `fallback_suborder_<taxsuborder>` -\> `fallback_order_<taxorder>`),
rows with no usable taxonomy get `fallback_general`, and any final group
that is still too small (including `fallback_general`) is merged into
`general_pool`. It then summarizes each final group and calls
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md)
per group inside a `tryCatch` (failures are logged via
[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md)
and skipped rather than aborting the whole property).

#### `fit_individual_gp_model()`

``` r

fit_individual_gp_model(data, property, optimize_hyperparameters = TRUE,
                        gp_control = c(20, 10, 2),
                        verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Fit a single 1-D GP regression of a property against depth
for one soil group. **Parameters**: `data` - rows for one group;
`property` - column name to model; `optimize_hyperparameters` - use
[`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md)
(CV-selected correlation family) if `TRUE`, else a plain
[`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html);
`gp_control` - the `control` argument of
[`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html)
(population and iteration counts of its genetic-algorithm hyperparameter
search). The default `c(20, 10, 2)` is far below GPfit’s own default
`c(200*d, 80*d, 2*d)`; for this 1-D, few-point fit it converges to the
same optimum (roughly 5x faster per call). **Returns**: `NULL` if
fitting is not possible (fewer than 3 aggregated depth points, no
variance in values, or no depth range, or an error), otherwise
`list(model = list(gp_model, depth_scaling = list(min, max, range), training_data, n_training_points, property), diagnostics)`.
**Algorithm**: Aggregates to one mean value per `cokey`/depth then per
depth (`mean_value`, `n_profiles`, `sd_value`), filters degenerate rows,
min-max scales depths to `[0,1]` (`depth_scaling` is stored so
predictions can rescale new depths later), fits the GP via
[`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html)
(optionally via the CV wrapper), and computes diagnostics with
[`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md)
(`property`, `n_training_points`, `depth_range`, `value_range`,
`training_rmse`, `log_likelihood`).

#### `predict_gp_depth_trends()`

``` r

predict_gp_depth_trends(gp_model_info, new_depths,
                        verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Predict a fitted GP model’s property values at arbitrary
new depths. **Parameters**: `gp_model_info` - a leaf model (the `model`
element produced by
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md),
or one entry of `fit_depth_gp_models()$<property>$models`; contains
`gp_model` and `depth_scaling`); `new_depths` - numeric vector of depths
to predict at. **Returns**: Numeric vector of fitted means (`Y_hat`, no
uncertainty), same length as `new_depths`; `NA`-filled if the model info
is invalid or prediction errors. **Algorithm**: Rescales `new_depths`
into the `[0,1]` range the model was trained on using the stored
`depth_scaling$min`/`range`, clamps to `[0,1]` (depths outside the
training range therefore extrapolate flat), and calls
[`GPfit::predict.GP()`](https://rdrr.io/pkg/GPfit/man/predict.html).

#### `validate_gp_models()`

``` r

validate_gp_models(gp_models, nrcs_data, validation_depths = seq(0, 200, by = 10),
                   verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Diagnostic pass over an entire fitted GP model set,
checking predictability, trend monotonicity, and realistic value ranges.
**Parameters**: `gp_models` - output of
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md);
`nrcs_data` - original training data (currently unused);
`validation_depths` - depths at which to test predictions. **Returns**:
A list with `model_validation` (per-property, per-group `depths`,
`predictions`, `model_valid`, `prediction_range`, `trend_monotonicity`,
`realistic_values`), `prediction_validation` (reserved, empty),
`overall_assessment` (`total_models`, `valid_models`, `success_rate`,
`validation_passed` = success rate \>= 0.8), and `recommendations`.
**Algorithm**: For every property/group model, predicts at
`validation_depths` via
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
then checks `assess_trend_monotonicity()` (\>=70% of depth-to-depth
diffs share the same sign) and `assess_realistic_values()` (predictions
inside a property-specific range table: clay/sand/silt `[0,100]`, pH
`[2.5,11]`, organic matter `[0,50]`, bulk density `[0.3,3.0]`, CEC
`[0,200]`, AWC `[0,0.5]`; other properties must be in `[0,1000)`),
logging recommendations when models fail or produce unrealistic values.

#### `optimize_gp_hyperparameters()` and `k_fold_gp_cv()` (internal)

``` r

optimize_gp_hyperparameters(X, Y, n_folds = 5, gp_control = c(20, 10, 2))
k_fold_gp_cv(X, Y, n_folds, corr_candidates, gp_control = c(20, 10, 2))
```

**Purpose**: Choose the GP correlation family by k-fold cross-validation
and refit on all data. **Algorithm**:
[`optimize_gp_hyperparameters()`](https://jjmaynard.github.io/soilSIM/reference/optimize_gp_hyperparameters.md)
compares three `GPfit` correlation specs - exponential with power 1.95,
Matern nu = 3/2 and Matern nu = 5/2 - through
[`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
(random folds drawn with
[`sample()`](https://rdrr.io/r/base/sample.html) from the global RNG;
held-out RMSE per fold), picks the lowest mean RMSE, and refits on the
full data (default correlation if that refit errors). Cross-validation
runs only when `n >= 2 * n_folds`; otherwise a single
default-correlation model is fitted. The result carries a `cv_results`
attribute (`folds`, `corr_candidates`, `best_candidate`,
`mean_rmse_by_candidate`; `best_candidate` is `NA` when CV was skipped).
With five folds this is about 16 `GP_fit()` calls per fit.
[`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)
is shared with
[`perform_gp_cross_validation()`](https://jjmaynard.github.io/soilSIM/reference/perform_gp_cross_validation.md)
in `diagnostics-checks.R`.

### Matrix-form adjustment and correlation diagnostics

#### `adjust_simulation_depthwise()`

``` r

adjust_simulation_depthwise(simulated_list, gp_models, depths, primary_property = NULL,
                            verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: A correlation-preserving adjustment operating directly on
`[depth x simulation]` matrices rather than long-format simulation data
frames. **Parameters**: `simulated_list` - named list of
`[depths x simulations]` matrices, one per property; `gp_models` - named
list of fitted GP models per property (leaf models with `gp_model` /
`depth_scaling`, or raw `GPfit` objects that are predicted on the
unscaled `depths`); `depths` - depth vector matching matrix rows (at
least two); `primary_property` - reference property whose surface-depth
values define the reference quantiles (defaults to the first property).
**Returns**: A named list of adjusted matrices, same shape as
`simulated_list`. **Algorithm**: Validates that all matrices share
dimensions and that every property has a corresponding GP model,
predicts GP means at each depth (via
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md)
for nested models or
[`GPfit::predict.GP()`](https://rdrr.io/pkg/GPfit/man/predict.html)
directly, falling back to
[`rowMeans()`](https://rdrr.io/r/base/colSums.html) on prediction
failure), then depth-by-depth (from depth 2 onward) computes the GP
ratio between consecutive depth means (`1` if either mean is `NA` or the
previous mean is 0; not clamped here), forms the target
`prev_adjusted * gp_ratio`, and rank-remaps it onto the current depth’s
own original values
(`quantile(curr_values, probs = ecdf(adjusted)(adjusted))`; a depth with
zero variance keeps its original values). The reference-quantile term
built from `primary_property`’s surface values cancels algebraically in
the arithmetic, so `primary_property` has no numeric effect; the net
effect is that each realization keeps its surface rank at every depth,
which carries the surface cross-property correlation through. Logs a
check of the maximum correlation-matrix difference (original vs.
adjusted) at the first five depths, warning if it exceeds 0.1. This is
the matrix-based sibling of
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md),
which follows the same rank-carry-over idea inside the long-format
pipeline (with a `[0.1, 10]` ratio clamp).

#### `validate_correlation_preservation()` (internal)

``` r

validate_correlation_preservation(original_list, adjusted_list, depths,
                                  verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Quantify how much the depth-wise correlation matrix between
properties changed between `original_list` and `adjusted_list` (the
matrix-format counterparts used by
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md)).
**Returns**: A data frame with one row per depth (`depth_idx`,
`depth_value`, `max_cor_difference`, `mean_cor_difference`, the latter
averaged over the upper triangle of the correlation-difference matrix).
**Algorithm**: For each depth, extracts a `[simulations x properties]`
slice from both lists, computes `cor(..., use = "complete.obs")` for
each, and records the max/mean absolute difference; wrapped in per-depth
`tryCatch` so one bad depth does not abort the whole validation.

#### `validate_joint_correlation_structure()`

``` r

validate_joint_correlation_structure(
  simulated_list,
  target_property_corr = NULL,
  target_depth_corr = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: A diagnostic helper for the joint depth x property
correlation structure. Unlike
[`validate_correlation_preservation()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_preservation.md),
which only checks cross-property correlation and only at the first five
depths (via
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md)),
this checks BOTH halves of the joint structure - cross-property
correlation at *every* depth, and depth-lag (across-depth,
within-property) correlation for *every* property - against optional
known target matrices. **Parameters**: `simulated_list` - named list of
`[depths x simulations]` matrices; `target_property_corr` - optional
`k x k` target property-correlation matrix; `target_depth_corr` -
optional `n_depths x n_depths` target depth-correlation matrix.
**Returns**: A list with `achieved_property_correlation` (one matrix per
depth), `property_correlation_max_diff` (per depth),
`achieved_depth_correlation` (one matrix per property),
`depth_correlation_max_diff` (per property), and
`overall_property_max_diff`/ `overall_depth_max_diff` summary values.
All-`NA` diffs (not an error) when no targets are supplied.
**Algorithm**: Loops over every depth computing
[`cor()`](https://rdrr.io/r/stats/cor.html) across properties, and over
every property computing [`cor()`](https://rdrr.io/r/stats/cor.html)
across depths (via `cor(t(matrix))`), comparing each against the
corresponding target when supplied (maximum absolute difference).

### Depth-correlation kernel (joint copula)

#### `extract_depth_length_scale()`

``` r

extract_depth_length_scale(gp_model_list, depth_scaling = NULL, target_corr = exp(-1))
```

**Purpose**: Derive a real-units (cm) depth length-scale from an
already-fitted `GPfit` model, for the joint-copula method’s
depth-correlation kernel - reuses the GP’s own fitted smoothness rather
than introducing a new estimation step. **Parameters**:
`gp_model_list` - either the full list
[`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md)
returns (`list(gp_model, depth_scaling, ...)`) or a raw `GPfit`-classed
`"GP"` object; `depth_scaling` - only needed when `gp_model_list` is a
raw `GP` object without its own; `target_corr` - the correlation value
defining “range” (default `exp(-1) ~= 0.368`). **Returns**: A single
numeric length-scale in real depth units (or scaled `[0,1]` units if no
`depth_scaling` is available), or `NA_real_` on a `NULL`/malformed model
or a failed root search (mirroring
[`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md)’s
own `NULL`-on-failure contract). **Algorithm**: Evaluates the fitted
model’s own correlation function numerically via
[`GPfit::corr_matrix()`](https://rdrr.io/pkg/GPfit/man/corr_matrix.html)
and solves via
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) for the
scaled-`[0,1]`-units distance at which it crosses `target_corr`
(bracketing by doubling the upper bound up to ten times), then rescales
by `depth_scaling$range`. Works generically across GPfit’s correlation
families (exponential, Matern) without hand-deriving a closed-form
inverse per family.

#### `build_depth_correlation_kernel()` (internal)

``` r

build_depth_correlation_kernel(
  depths,
  length_scale,
  kernel = c("exponential", "matern"),
  nu = 1.5,
  boundary_distinctness = NULL,
  distinctness_range = c(min = 1, max = 10),
  min_gate_weight = 0.05
)
```

**Purpose**: Build the `n_depths x n_depths` depth-correlation matrix
(`R_depth`) for the joint-copula method, from real Euclidean depth
*distances* (handles uneven horizon spacing), with optional
discontinuity gating against genuine horizon boundaries. **Parameters**:
`depths` - numeric depth values (need not be sorted); `length_scale` - a
positive length-scale (typically from
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md)) -
non-finite/non-positive degrades to the identity matrix (no depth
correlation); `kernel` - `"exponential"` or `"matern"` (smoothness
`nu`); `boundary_distinctness` - optional per-depth OSD `bound_sd`
vector (same length as `depths`; see
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)),
interpreted as the distinctness of the boundary immediately above each
depth in sorted order; `distinctness_range`/`min_gate_weight` - map
`bound_sd` to a gating strength (defaults span
[`aqp::hzDistinctnessCodeToOffset()`](https://ncss-tech.github.io/aqp/reference/hzDistinctnessCodeToOffset.html)’s
abrupt-to-diffuse range; the weight floor keeps a small residual
correlation). **Returns**: A symmetric, unit-diagonal, positive-definite
`length(depths) x length(depths)` correlation matrix, repaired via
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
(`core-distributions.R`). **Algorithm**: Builds the plain distance-decay
kernel (`exp(-dist/length_scale)` for exponential, a Matern-nu form via
`besselK` for matern), then - when `boundary_distinctness` is supplied -
compounds per-boundary gate weights across every boundary strictly
between two depths via cumulative log-sums
(`exp(-|log_cum[i] - log_cum[j]|)`), so a sharp boundary anywhere along
the path suppresses correlation between the depths on either side of it,
not just adjacent pairs. Missing `bound_sd` for a given boundary
degrades to no gating for that boundary only; `NULL`/all-`NA`
`boundary_distinctness` skips gating entirely, reproducing the plain
kernel exactly.

#### `sample_joint_depth_property_copula()` (internal)

``` r

sample_joint_depth_property_copula(R_depth, R_prop, n_sims, seed = NULL)
```

**Purpose**: Draw the standard-normal joint field underlying the
`"joint_copula"` method - rows (depths) correlated per `R_depth`,
columns (properties) correlated per `R_prop`, simultaneously.
**Parameters**: `R_depth` - `n_depths x n_depths` correlation matrix
(e.g. from
[`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md));
`R_prop` - `k x k` property-correlation matrix; `n_sims` - number of
realizations; `seed` - optional integer passed to
[`set.seed()`](https://rdrr.io/r/base/Random.html) (modifies the global
RNG;
[`preserve_correlation_structure_joint()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure_joint.md)
never passes it). **Returns**: A `c(n_depths, k, n_sims)`
standard-normal array. **Algorithm**: The separable/Kronecker-MVN
sampling identity `Z = L_depth %*% Eps %*% t(L_prop)`
(`L_depth <- t(chol(R_depth))`, `L_prop <- t(chol(R_prop))`), which
achieves `Cov(vec(Z)) = R_prop (x) R_depth` without ever materializing
the full Kronecker product. Vectorized across all `n_sims` via
array-reshape + single-matrix-multiply passes (no per-realization loop).
Errors if `n_sims < 1` or a matrix is not positive definite.

#### `apply_copula_to_marginals()` (internal)

``` r

apply_copula_to_marginals(Z, property_matrices, gp_predictions = NULL)
```

**Purpose**: Convert the standard-normal joint sample into actual
property values - a Gaussian copula, mapping each cell onto that
depth/property’s own already-simulated marginal distribution.
**Parameters**: `Z` - array from
[`sample_joint_depth_property_copula()`](https://jjmaynard.github.io/soilSIM/reference/sample_joint_depth_property_copula.md);
`property_matrices` - named list of `[depth x simulation]` matrices in
the same property order as `Z`’s second dimension; `gp_predictions` -
optional per-property depth-trend mean vectors; when supplied (and the
mean is finite and the depth’s values have positive variance), that
property’s marginal is re-centered onto the GP-predicted mean via a pure
location shift (shape/spread preserved). **Returns**: Named list of
`n_depths x n_sims` matrices, same shape as `property_matrices`.
**Algorithm**: `u = pnorm(Z[i, p, ])`;
`quantile(target_values, probs = u)` against that depth’s own
already-simulated values (optionally recentered first). No variation at
a depth/property (`var() == 0` or `NA`, e.g. an all-`NA` column on messy
field data) falls through to the values unchanged rather than erroring.

#### `preserve_correlation_structure_joint()` (internal)

``` r

preserve_correlation_structure_joint(
  property_matrices,
  gp_predictions,
  depths,
  primary_property,
  verbose = getOption("ssurgo.verbose", FALSE),
  gp_models = NULL,
  boundary_distinctness = NULL,
  kernel = c("exponential", "matern")
)
```

**Purpose**: The default vertical-correlation method - a drop-in for
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md)
(identical required-parameter shape/order) that draws depth correlation
and property correlation *simultaneously* rather than retrofitting one
after the other. `primary_property` is accepted for signature
compatibility but unused - no single reference property is needed.
**Parameters**: Same required parameters as
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md),
plus `gp_models` - optional fitted GP models keyed by property, used to
derive the depth kernel’s length-scale via
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
averaged across every property with a usable fit (falls back to a
full-depth-range length-scale, `diff(range(depths))`, when no models are
supplied); `boundary_distinctness` - optional per-depth `bound_sd` for
discontinuity gating (passed through to
[`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md));
`kernel` - `"exponential"` or `"matern"`. **Returns**: List of adjusted
property matrices, same contract as
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md) -
degrades gracefully to the unadjusted matrices (with a warning) on
insufficient dimensions (fewer than two depths) or a sampling/mapping
failure. **Algorithm**: Estimates `R_prop` empirically from the surface
(first) depth’s already-drawn values, made positive definite with
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
(identity on a single property or an estimation failure), builds
`R_depth` via
[`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md),
draws the joint sample via
[`sample_joint_depth_property_copula()`](https://jjmaynard.github.io/soilSIM/reference/sample_joint_depth_property_copula.md)
(unseeded: reproducible only through the caller’s
[`set.seed()`](https://rdrr.io/r/base/Random.html)), and maps it onto
the real marginals via
[`apply_copula_to_marginals()`](https://jjmaynard.github.io/soilSIM/reference/apply_copula_to_marginals.md).
The property correlation used at every depth is therefore the
surface-depth correlation.

### Quantile-retrofit method

#### `preserve_correlation_structure()` (internal)

``` r

preserve_correlation_structure(property_matrices, gp_predictions, depths, primary_property,
                               verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: The `"gp_quantile_retrofit"` vertical-correlation algorithm
(the long-format pipeline’s counterpart to
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md)),
selected only by an explicit
`config$monte_carlo$vertical_correlation_method = "gp_quantile_retrofit"`.
**Parameters**: `property_matrices` - named list of
`[depth x simulation]` matrices; `gp_predictions` - named list of
per-depth GP mean vectors; `depths` - depth vector; `primary_property` -
reference property (falls back to the first property if missing from
`property_matrices`). **Returns**: Named list of adjusted matrices, same
shape as `property_matrices` (the input is returned unchanged with a
warning for fewer than two depths). **Algorithm**: Computes an ECDF of
the primary property’s surface-depth (`depths[1]`) values to fix
per-simulation `reference_quantiles`; for each property with a matching,
depth-length GP prediction vector, walks depths 2..n computing a
safety-clamped GP ratio (`calculate_safe_gp_ratio()`, clamped to
`[0.1, 10]`), forms `previous_adjusted_value * gp_ratio`
(`apply_quantile_adjustment()`, `NA` where the reference quantile is
`NA`), then remaps the result onto the current property’s original ECDF
(`correct_distribution_shape()`) to preserve its marginal shape.
Properties lacking a usable GP prediction are passed through unchanged.
**Known limitation** (the motivation for the `"joint_copula"` default):
each realization keeps the same percentile at every depth for the life
of the profile - confirmed on real AOI data to induce spurious
near-perfect (`>0.99`) correlation across the entire depth profile,
independent of the GP model’s own fitted smoothness.

### Single-cokey and whole-dataset adjustment

#### `apply_gp_depth_trends()`

``` r

apply_gp_depth_trends(
  cokey_data,
  gp_predictions,
  properties,
  preserve_correlations = TRUE,
  primary_property = NULL,
  verbose = getOption("ssurgo.verbose", FALSE),
  config = NULL,
  gp_models = NULL,
  adjust_means = TRUE
)
```

**Purpose**: Core single-cokey routine that reshapes long-format
simulation rows into matrices, applies the vertical-correlation
adjustment (correlation-preserving or independent), and reshapes back.
This is the dispatch point for which vertical-correlation method is
used. **Parameters**: `cokey_data` - long-format rows for one cokey
(`hzdept_r`, `simulation_number`, property columns); `gp_predictions` -
named list of depth-indexed GP mean predictions per property (one value
per sorted unique depth); `properties` - properties to adjust;
`preserve_correlations` - dispatch to a correlation-preserving method
(needs \>=2 properties, or more than one draw under `"joint_copula"`)
vs.
[`apply_individual_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_individual_adjustments.md);
`primary_property` - reference property for the `"gp_quantile_retrofit"`
method’s quantile ordering (unused by `"joint_copula"`); `config` -
optional nested Monte Carlo config whose
`monte_carlo$vertical_correlation_method` selects `"joint_copula"`
(default) or `"gp_quantile_retrofit"`, and whose
`monte_carlo$vertical_correlation_gating` (default `FALSE`) separately
controls discontinuity gating under `"joint_copula"`; `gp_models` -
named list of fitted GP models (as
[`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md)
returns), keyed by property, so the `"joint_copula"` depth kernel can
reuse each property’s fitted length-scale - ignored under
`"gp_quantile_retrofit"`. **Returns**: `cokey_data` with adjusted
property columns merged back in (unchanged if there are fewer than 2
rows, fewer than 2 valid depths or unique depths, no
`simulation_number`, or no properties overlap with `gp_predictions`).
**Algorithm**: Filters to valid depths, builds `[depth x simulation]`
matrices via
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md),
dispatches to
[`preserve_correlation_structure_joint()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure_joint.md)
(default) or
[`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md)
(any other method value) - or
[`apply_individual_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_individual_adjustments.md)
when `preserve_correlations = FALSE` or there is nothing to reorder -
converts the result back to long format via
[`convert_to_long_format()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_long_format.md),
and merges the adjusted values into `cokey_data` via
[`merge_adjusted_data()`](https://jjmaynard.github.io/soilSIM/reference/merge_adjusted_data.md)
(matched on `hzdept_r` + `simulation_number`). Under `"joint_copula"`
with gating enabled, extracts a per-unique-depth `boundary_distinctness`
vector from `cokey_data$bound_sd` when present (first non-`NA` value at
each depth; see
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)).
Every stage is wrapped in
`tryCatch`/[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md)
so a failure at any step degrades to returning the
unmodified/partially-modified data rather than aborting.

#### `apply_depth_gp_to_simulation()` - Master Integration Function (internal)

``` r

apply_depth_gp_to_simulation(
  simulation_results,
  gp_models = NULL,
  cokey_mapping = NULL,
  integration_method = "hybrid",
  preserve_correlations = TRUE,
  properties = NULL,
  parallel = FALSE,
  n_cores = NULL,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Whole-dataset entry point that applies GP depth-trend
adjustment (NRCS-model-based and/or locally-fit) to every cokey in a
simulation result, with validation and rich metadata. **Parameters**:
`simulation_results` - a list whose `simulation_data` element is a
long-format data frame with `cokey`, `hzdept_r`, `simulation_number` and
property columns (optional `metadata` element); `gp_models` - fitted
NRCS GP models from
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
(optional); `cokey_mapping` - output of
[`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md)
(optional); `integration_method` - `"nrcs_gp"` (NRCS models only;
adjusts nothing unless both `gp_models` and `cokey_mapping` are
supplied), `"local_gp"` (per-cokey local GP only), or `"hybrid"` (NRCS
adjustment followed by a local GP fitted on the already-adjusted data;
local-only when no models/mapping are supplied);
`preserve_correlations` - whether to run a correlation-preserving
method; `properties` - properties to adjust, or `NULL` to auto-detect
via
[`detect_simulation_properties()`](https://jjmaynard.github.io/soilSIM/reference/detect_simulation_properties.md);
`parallel`/`n_cores` - parallel dispatch across cokeys; `config` -
defaults to `default_config("full")`; its `validation` section supplies
the data-quality thresholds and the whole list is passed to the
per-cokey GP steps, so a nested
`monte_carlo$vertical_correlation_method` reaches
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md).
**Returns**: A list: `integrated_data` (final adjusted long-format data
frame), `original_simulation_data`, `integration_metadata` (method,
properties processed, `use_nrcs_gp`/`use_local_gp`,
`n_cokeys_processed`, `n_cokeys_successful`, `success_rate`, processing
time, `parallel`, timestamp, R and package versions),
`validation_results` (from
[`validate_integration_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_integration_results.md)),
`original_metadata`; also carries `success_rate`, `processing_time`, and
`validation_passed` as attributes. **Algorithm**: Validates parameters
and simulation-data quality, auto-detects/validates properties, decides
`use_nrcs_gp`/`use_local_gp` from `integration_method` and whether GP
models/mapping were supplied, splits the data by cokey, then dispatches
per-cokey work to `process_cokeys_parallel()` (when `parallel = TRUE`
and more than one cokey) or `process_cokeys_sequential()` (each calling
[`process_single_cokey()`](https://jjmaynard.github.io/soilSIM/reference/process_single_cokey.md),
which applies
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md)
then/or
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
per cokey inside a `tryCatch`), combines successful per-cokey results
with `combine_and_validate_results()` (stops if none succeeded), runs
[`validate_integration_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_integration_results.md),
and packages everything via `create_integration_results()`. Cokeys with
fewer than two rows, or whose processing errors, return `NULL` and are
absent from `integrated_data`.

#### `apply_nrcs_trend_adjustments()`

``` r

apply_nrcs_trend_adjustments(
  cokey_data, gp_models, model_group, properties,
  preserve_correlations = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE),
  config = NULL
)
```

**Purpose**: Adjust one cokey’s simulated properties toward
NRCS-model-derived depth trends for its matched GP model group.
**Parameters**: `cokey_data` - simulation rows for one cokey;
`gp_models` - fitted NRCS GP models; `model_group` - the GP model group
name for this cokey (from
[`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md)
/
[`match_simulations_to_nrcs_models()`](https://jjmaynard.github.io/soilSIM/reference/match_simulations_to_nrcs_models.md));
`properties` - simulation property names to adjust;
`preserve_correlations` - passed through to
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md);
`config` - optional nested Monte Carlo config, passed through to
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
so `"joint_copula"` is reachable via the NRCS/regional path the same way
it is via the local-GP path. **Returns**: Adjusted `cokey_data`
(unchanged if no properties map to an NRCS property name, fewer than 2
unique depths exist, or no predictions could be obtained).
**Algorithm**: Maps simulation property names to NRCS model names via
[`get_nrcs_property_mapping()`](https://jjmaynard.github.io/soilSIM/reference/get_nrcs_property_mapping.md)
(see below), obtains per-depth GP predictions for the matched group via
[`get_nrcs_gp_predictions()`](https://jjmaynard.github.io/soilSIM/reference/get_nrcs_gp_predictions.md)
(falling back to the cokey’s own per-depth means when no matching NRCS
model exists for a property/group), collects the actual fitted NRCS
model objects (`gp_models[[nrcs_prop]]$models[[model_group]]`, re-keyed
by the simulation property name) for the `"joint_copula"` depth kernel,
then calls
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md).

[`get_nrcs_property_mapping()`](https://jjmaynard.github.io/soilSIM/reference/get_nrcs_property_mapping.md)
(internal) is a hard-coded proxy table: `sandtotal`/`sand_total`/
`silttotal`/`silt_total` -\> `sand_pct`;
`claytotal`/`clay_total`/`bulk_density_third_bar`/`db` -\> `clay_pct`;
`ph` -\> `pH`;
`cec`/`soc`/`om`/`water_retention_third_bar`/`water_retention_15_bar`
-\> `organic_matter`. Only these four regional models exist by default,
and properties not in the table (for example `dbovendry`, `wthirdbar`,
`wfifteenbar`, `rfv`, `ph1to1h2o`, `cec7`) receive no NRCS adjustment
(under `"hybrid"` they still receive the local GP step).

#### `apply_local_gp_adjustments()`

``` r

apply_local_gp_adjustments(
  cokey_data,
  properties,
  preserve_correlations = TRUE,
  min_depths = 3,
  config = NULL,
  gp_control = c(20, 10, 2),
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Reorder one cokey’s draws across depths using GP models
fitted *locally* from that cokey’s own data. This is the GP step of the
SSURGO simulation pipeline (`min_depths = 2` there) and the local half
of `"local_gp"`/`"hybrid"` integration. **Parameters**: `min_depths` -
minimum unique depths required to attempt local GP fitting (default 3);
`config` - `NULL` becomes `default_config("validation")` (no
`monte_carlo` section, so the `"joint_copula"` default applies); a
supplied nested config is passed through to
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md);
`gp_control` - as for
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md).
**Returns**: Adjusted `cokey_data` (unchanged if too few unique depths,
no local models fit, or no valid predictions generated). **Texture**:
when the data hold sand, silt and clay in percent
(`sand_total`/`silt_total`/`clay_total` or
`sandtotal`/`silttotal`/`claytotal`) and any of them is requested, all
three are adjusted together as ILR coordinates. Each depth keeps its own
compositions, reordered across simulations, so adjusted rows sum to 100.
With `preserve_correlations = FALSE` texture is left unchanged.
**Algorithm**: Fits per-property local GP models via
[`fit_local_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_models.md),
generates predictions at the cokey’s unique depths via
`generate_local_predictions()`, and applies them via
[`apply_local_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_depth_trends.md)
(which calls
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
with the config, the fitted local models and `adjust_means = FALSE`).
Draws are only reordered across simulations, so each depth keeps its
values; the predicted means are not applied.

#### `fit_local_gp_models()` (internal)

``` r

fit_local_gp_models(cokey_data, properties, config = NULL, gp_control = c(20, 10, 2),
                    verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Fit a small 1-D GP per property using only the current
cokey’s own depth-aggregated data. **Returns**: Named list of fitted
model objects (`gp_model`, `depth_scaling`, `training_data`,
`n_training_points`, `property`), only for properties present in the
data with \>= 3 aggregated depth points and non-zero variance.
**Algorithm**: For each property, aggregates via
`aggregate_property_by_depth()` (mean by `hzdept_r`), checks variance,
and fits via
[`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md)
(min-max depth scaling + `GPfit::GP_fit(control = gp_control)`; `NULL`
if all depths are identical).

#### `apply_local_depth_trends()` (internal)

``` r

apply_local_depth_trends(
  cokey_data, local_predictions, unique_depths,
  preserve_correlations = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE),
  config = NULL, gp_models = NULL
)
```

**Purpose**: Thin wrapper applying locally-fit GP predictions via the
same
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
machinery used for NRCS predictions (errors return `cokey_data`).
**Parameters**: `config`/`gp_models` - passed straight through to
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md);
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
already has both the fitted `local_gp_models` and its own `config` in
scope, so this is how `"joint_copula"` reaches this call site with a
real length-scale to reuse rather than the fallback. `unique_depths` is
unused.

#### Other integration helpers (internal)

- `match_simulations_to_nrcs_models(cokey, cokey_mapping, fallback_group = "general_pool")` -
  looks up a single cokey’s NRCS GP model group in a precomputed
  mapping; returns `fallback_group` if `cokey_mapping` is `NULL`, no row
  matches, or the match is `NA`.
- `extract_nrcs_depth_trends(gp_models, properties, depths = seq(0, 200, by = 10))` -
  tidy depth-trend curves for every (property, group) model of the
  `"stratified_grouped"` properties, for reporting/plotting: a named
  list (by property) of data frames with columns `depth`,
  `predicted_value`, `group`, `property`.
- [`get_nrcs_gp_predictions()`](https://jjmaynard.github.io/soilSIM/reference/get_nrcs_gp_predictions.md)
  / `get_local_property_means()` - per-property prediction retrieval
  with fallback ([`approx()`](https://rdrr.io/r/stats/approxfun.html)
  interpolation when the depth count differs).
- `generate_local_predictions()` -
  [`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md)
  over a set of locally fitted models.
- [`detect_simulation_properties()`](https://jjmaynard.github.io/soilSIM/reference/detect_simulation_properties.md) -
  intersects `predefined_properties("laboratory")` and a hard-coded
  simulation-column-name list (`sandtotal`, `claytotal`, `silttotal`,
  `dbovendry`, `wthirdbar`, `wfifteenbar`, `ph`, `cec`, `om`, `soc`,
  `rfv`, …) with the data’s columns.
- `process_cokeys_parallel()` - calls
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  (`R/parallel.R`;
  [`future.apply::future_lapply`](https://future.apply.futureverse.org/reference/future_lapply.html)
  on
  [`future::multisession`](https://future.futureverse.org/reference/multisession.html),
  `n_cores = NULL` meaning cores - 1, `future_seed = TRUE` because
  `GPfit`’s genetic-algorithm search uses the RNG) with a sequential
  fallback if dispatch fails. Workers pick up `soilSIM` only when it is
  installed and attached
  ([`library(soilSIM)`](https://jjmaynard.github.io/soilSIM/)), not when
  loaded with `devtools::load_all()`. `process_cokeys_sequential()`
  loops with
  [`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md).
- [`process_single_cokey()`](https://jjmaynard.github.io/soilSIM/reference/process_single_cokey.md) -
  per-cokey worker (`NULL` for \< 2 rows or on error; NRCS step, then
  local step, both given `config`); `combine_and_validate_results()` /
  `create_integration_results()` - result assembly and metadata.
- [`apply_individual_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_individual_adjustments.md) -
  the non-correlation-preserving path used by
  [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
  when `preserve_correlations = FALSE`, or when there is nothing to
  reorder (one draw, or one property under `"gp_quantile_retrofit"`):
  each property is scaled independently by the `[0.1, 10]`-clamped GP
  ratio with no cross-property linkage.
- `calculate_safe_gp_ratio()` (clamped consecutive-depth ratio),
  `apply_quantile_adjustment()` and `correct_distribution_shape()` (the
  per-depth steps inside
  [`preserve_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/preserve_correlation_structure.md)).

### Reshaping

#### `convert_to_property_matrices()`

``` r

convert_to_property_matrices(simulation_data, properties, unique_depths, sim_numbers,
                             verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Reshape a long-format simulation data frame into one
`[depth x simulation]` matrix per property. **Returns**: Named list of
matrices (only for properties present with at least one non-`NA` value).
**Algorithm**: For each property, fills `matrix(NA, n_depths, n_sims)`
with a vectorized [`match()`](https://rdrr.io/r/base/match.html) of each
cell’s `hzdept_r`/`simulation_number` key against the data (the first
matching row wins).

#### `convert_to_long_format()` (internal)

``` r

convert_to_long_format(adjusted_matrices, unique_depths, sim_numbers, original_data, properties,
                       verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Inverse of
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md) -
reshape adjusted matrices back into a long-format data frame carrying
original row metadata (whichever of `cokey`, `compname`, `mukey`,
`hzdept_r`, `hzdepb_r`, `simulation_number`, `unique_id` exist).
**Returns**: Long-format data frame with one row per depth x simulation
combination that had a matching original row (vectorized first-match
lookup); an empty frame on failure.

#### `merge_adjusted_data()` (internal)

Writes adjusted values into a copy of `cokey_data`: an adjusted row
updates a property only when its (`hzdept_r`, `simulation_number`) key
matches exactly one original row and its own value is non-`NA`; the last
of several adjusted rows sharing a key wins. Rows that match nothing
(for example rows with an `NA` depth) keep their original values.

### Post-integration validation

#### `validate_integration_results()` (internal)

``` r

validate_integration_results(original_data, integrated_data, properties,
                             preserve_correlations = TRUE,
                             verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Post-hoc quality check comparing pre- and post-integration
data. **Returns**: A list with `data_integrity` (row-count preservation,
missing-value increase per property, from `validate_data_integrity()`),
`correlation_preservation` (max/mean correlation differences at up to
the first 3 unique depths with more than 10 rows, from
`validate_correlation_preservation_integration()`, only computed when
`preserve_correlations` and \>=2 properties), `trend_realism`
(extreme-jump - a difference beyond three standard deviations of the
differences - and out-of-range checks per property, from
`validate_depth_trends()`), and `overall_assessment` (`integrity_score`,
`correlation_score`, `trend_score`, `overall_score` = their mean,
`validation_passed` = `overall_score >= 0.8`).

#### `correct_distribution_shapes()` (internal, not called by the pipeline)

``` r

correct_distribution_shapes(adjusted_data, original_data, properties, config = NULL,
                            verbose = getOption("ssurgo.verbose", FALSE))
```

**Purpose**: Post-adjustment cleanup pass that clamps each property to a
realistic range, optionally remaps its distribution shape back toward
the original, and enforces cross-property constraints (texture
sum-to-100). **Algorithm**: For each property, looks up
`get_property_constraints()` (range + whether to preserve distribution
shape), applies `apply_range_constraints()` (clamp), applies
`correct_property_distribution()` (ECDF quantile remap back onto
`original_data`) when the constraint calls for it, then applies
[`apply_cross_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/apply_cross_property_constraints.md)
(rescales the
`sand_total`/`sandtotal`/`clay_total`/`claytotal`/`silt_total`/`silttotal`
columns so each row’s sum is 100 whenever it is \> 0). Constraint
ranges: texture `[0,100]`, bulk density (`bulk_density`, `dbovendry`,
`db`) `[0.3,3.0]`, `ph` `[2.5,11]`, water retention (`wthirdbar`,
`wfifteenbar`, `water_retention_*`) `[0,70]`, `rfv` `[0,95]`.

### Single-cokey convenience wrapper

#### `simulate_soil_properties()` (internal)

``` r

simulate_soil_properties(
  target_cokey,
  nrcs_gp_models = NULL,
  cokey_mapping = NULL,
  sim_data,
  correlation_matrices,
  txt_correlation_matrices,
  n_simulations = 100,
  use_nrcs_gp = !is.null(nrcs_gp_models),
  preserve_correlations = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: End-to-end single-cokey convenience wrapper: generate Monte
Carlo realizations for one component, then apply either NRCS GP or local
GP depth-trend adjustment with correlation preservation, in one call.
**Parameters**: `target_cokey` - the cokey to simulate;
`nrcs_gp_models`/`cokey_mapping` - fitted NRCS GP models and their
cokey-to-group mapping (optional; enables NRCS-GP mode); `sim_data` -
processed per-horizon simulation input for this cokey (and others -
filtered internally);
`correlation_matrices`/`txt_correlation_matrices` - genhz-keyed (or
flat) correlation matrices; `n_simulations` - number of Monte Carlo
realizations; `use_nrcs_gp` - use NRCS GP models (defaults to `TRUE` iff
`nrcs_gp_models` supplied) vs. locally-fit GP models;
`preserve_correlations` - whether to run the correlation-preserving
adjustment path. **Returns**: A long-format data frame of enhanced
simulations for `target_cokey`, with `validation`, `n_simulations`,
`use_nrcs_gp`, and `preserve_correlations` attached as attributes (empty
data frame if the cokey has no data). **Algorithm**: Filters `sim_data`
to `target_cokey`; picks a single flat correlation matrix via
[`select_simulation_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/select_simulation_correlation_matrix.md)
(using the cokey’s modal `genhz` group, falling back to
`txt_correlation_matrices` or to empirically-estimated correlations);
calls
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
and flattens its `[horizon, property, realization]` array to long format
via
[`flatten_simulation_array_to_long()`](https://jjmaynard.github.io/soilSIM/reference/flatten_simulation_array_to_long.md);
then, if NRCS GP models and a cokey mapping are supplied and
`use_nrcs_gp` is `TRUE`, looks up the cokey’s `gp_model_group` (falling
back to `"fallback_general"`) and calls
[`apply_nrcs_gp_adjustments_with_correlations()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_gp_adjustments_with_correlations.md),
otherwise calls
[`apply_local_gp_adjustments_with_correlations()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments_with_correlations.md)
(both wrappers infer the properties with
[`infer_simulation_properties()`](https://jjmaynard.github.io/soilSIM/reference/infer_simulation_properties.md) -
the numeric, non-structural columns - and do not pass a `config`);
finally runs `validate_enhanced_simulations()` (row-count match) and
attaches the result as an attribute.

### Grouping, matching, persistence and other helpers (internal)

#### `match_soils_to_gp_models()`

``` r

match_soils_to_gp_models(
  simulated_cokeys,
  nrcs_combined_data,
  gp_models,
  property = "clay_pct",
  matching_strategy = "exact_cokey",
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Purpose**: Map every simulated cokey to the GP model group (from
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md))
that should be used to adjust its depth trend. **Parameters**:
`simulated_cokeys` - cokeys needing a mapping; `nrcs_combined_data` -
source NRCS data carrying taxonomic columns; `gp_models` - fitted models
keyed by property (an unknown `property` is an error); `property` -
which property’s model groups to match against; `matching_strategy` -
currently only `"exact_cokey"` (hierarchical taxonomic matching)
performs matching. **Returns**: A two-column data frame, `sim_cokey` and
`gp_model_group` (`"pooled_model"` for every cokey if
`gp_models[[property]]$type` is not `"stratified_grouped"`).
**Algorithm**: Builds a distinct lookup of taxonomic columns
(`compname`, `taxclname`, `taxpartsize`, `taxgrtgroup`, `taxsuborder`,
`taxorder`) from `nrcs_combined_data`, left-joins it onto the target
cokeys, then calls
[`apply_matching_hierarchy()`](https://jjmaynard.github.io/soilSIM/reference/apply_matching_hierarchy.md)
to fill `gp_model_group` in priority order (`compname` exact match -\>
`taxclname` exact match -\> fallback-prefixed particle size/great
group/suborder/order matches -\> `"fallback_general"` -\>
`"general_pool"` -\> first available group as last resort). With no
usable taxonomic columns every cokey gets the first available group.
Logs a per-group match-count summary and warns about any still-unmatched
cokeys.

#### Grouping, summary and persistence helpers

- [`create_soil_groups()`](https://jjmaynard.github.io/soilSIM/reference/create_soil_groups.md)
  (assigns `soil_group` from the chosen taxonomy column, `"unknown"` if
  missing; `"none"` -\> `"all_soils"`),
  [`create_test_grouping()`](https://jjmaynard.github.io/soilSIM/reference/create_test_grouping.md)
  /
  [`apply_hierarchical_grouping()`](https://jjmaynard.github.io/soilSIM/reference/apply_hierarchical_grouping.md)
  /
  [`apply_matching_hierarchy()`](https://jjmaynard.github.io/soilSIM/reference/apply_matching_hierarchy.md)
  (grouping and matching mechanics used by the functions above),
  `generate_gp_processing_summary()` (logging only),
  `create_model_summary()` (builds the `model_summary` metadata block).
- [`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md)
  (training RMSE from predictions at the scaled training depths;
  `log_likelihood` only when the model carries one),
  `assess_trend_monotonicity()` / `assess_realistic_values()` (used by
  [`validate_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/validate_gp_models.md)).
- [`select_simulation_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/select_simulation_correlation_matrix.md)
  and
  [`flatten_simulation_array_to_long()`](https://jjmaynard.github.io/soilSIM/reference/flatten_simulation_array_to_long.md)
  (Monte Carlo input-shaping helpers for
  [`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)).
- `export_gp_models(gp_models, output_path, include_training_data = FALSE)`
  / `load_gp_models(input_path)` - RDS persistence of a fitted GP model
  set (metadata: timestamp, R version; the aggregated `training_data` of
  each group model is removed unless `include_training_data = TRUE`);
  [`export_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/export_gp_models.md)
  returns `TRUE`/`FALSE`,
  [`load_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/load_gp_models.md)
  returns the stored model set.
- `validate_data_integrity()` /
  `validate_correlation_preservation_integration()` /
  `validate_depth_trends()` /
  `calculate_overall_validation_score_integration()` /
  `log_validation_summary()` / `check_missing_values_increase()` -
  components of
  [`validate_integration_results()`](https://jjmaynard.github.io/soilSIM/reference/validate_integration_results.md);
  `get_property_constraints()` / `apply_range_constraints()` /
  `correct_property_distribution()` /
  [`apply_cross_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/apply_cross_property_constraints.md) -
  components of
  [`correct_distribution_shapes()`](https://jjmaynard.github.io/soilSIM/reference/correct_distribution_shapes.md);
  `aggregate_property_by_depth()` /
  [`fit_local_gp_model_single()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_model_single.md) -
  used by
  [`fit_local_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_local_gp_models.md).

## Internal Connections

    fit_depth_gp_models() [MASTER, fitting]
    ├── apply_hierarchical_grouping()
    ├── fit_individual_gp_model()  (per property x final_group)
    │   ├── optimize_gp_hyperparameters()
    │   │   └── k_fold_gp_cv() -> GPfit::GP_fit() / GPfit::predict.GP()
    │   ├── GPfit::GP_fit()        [if optimize_hyperparameters = FALSE]
    │   └── calculate_model_diagnostics() -> GPfit::predict.GP()
    ├── create_model_summary()
    └── new_soilSIM_gp_models()    [classes.R]

    prepare_nrcs_training_data()
    ├── validate_data_quality(), standardize_property_names(), is_unsuitable(), safe_coalesce()  [utils.R]
    ├── select_optimal_grouping() -> create_test_grouping()   [if grouping_strategy = "auto"]
    ├── create_soil_groups()
    └── generate_gp_processing_summary()

    predict_gp_depth_trends()  <- validate_gp_models(), extract_nrcs_depth_trends(),
                                  get_nrcs_gp_predictions(), generate_local_predictions(),
                                  adjust_simulation_depthwise(), predict.soilSIM_gp_models [classes.R],
                                  diagnostics.R / diagnostics-checks.R

    match_soils_to_gp_models()
    └── apply_matching_hierarchy()
            (consumed downstream by match_simulations_to_nrcs_models())

    simulate_soil_properties() [single-cokey convenience path]
    ├── select_simulation_correlation_matrix()
    ├── simulate_monte_carlo()        [Monte Carlo module]
    ├── flatten_simulation_array_to_long()
    ├── apply_nrcs_gp_adjustments_with_correlations() -> apply_nrcs_trend_adjustments()
    ├── apply_local_gp_adjustments_with_correlations() -> apply_local_gp_adjustments()
    └── validate_enhanced_simulations()

    apply_depth_gp_to_simulation() [MASTER, whole-dataset path]
    ├── detect_simulation_properties()
    ├── process_cokeys_parallel() [run_parallel_lapply] / process_cokeys_sequential()
    │   └── process_single_cokey()                 (per cokey)
    │       ├── match_simulations_to_nrcs_models()
    │       ├── apply_nrcs_trend_adjustments()
    │       │   ├── get_nrcs_property_mapping()
    │       │   ├── get_nrcs_gp_predictions()
    │       │   │   └── predict_gp_depth_trends()
    │       │   └── apply_gp_depth_trends()        [see below]
    │       └── apply_local_gp_adjustments()       [also called by adjust_one_cokey_depth_trend()
    │           │                                   in adapter-ssurgo-simulate.R]
    │           ├── fit_local_gp_models() -> aggregate_property_by_depth(), fit_local_gp_model_single() -> GPfit::GP_fit()
    │           ├── generate_local_predictions() -> predict_gp_depth_trends()
    │           └── apply_local_depth_trends() -> apply_gp_depth_trends()
    ├── combine_and_validate_results()
    ├── validate_integration_results()
    │   ├── validate_data_integrity()
    │   ├── validate_correlation_preservation_integration()
    │   ├── validate_depth_trends() -> get_property_constraints()
    │   └── calculate_overall_validation_score_integration()
    └── create_integration_results()

    apply_gp_depth_trends() [dispatch point]
    ├── convert_to_property_matrices()
    ├── "joint_copula" (default) -> preserve_correlation_structure_joint()
    │   ├── extract_depth_length_scale()   (per property with a fitted model; mean)
    │   ├── build_depth_correlation_kernel() -> ensure_positive_definite_matrix()
    │   ├── sample_joint_depth_property_copula()
    │   └── apply_copula_to_marginals()
    ├── "gp_quantile_retrofit" -> preserve_correlation_structure()
    │   ├── calculate_safe_gp_ratio()
    │   ├── apply_quantile_adjustment()
    │   └── correct_distribution_shape()
    ├── (no correlation preservation / nothing to reorder) -> apply_individual_adjustments()
    ├── convert_to_long_format()
    └── merge_adjusted_data()

### Full GP + Integration Pipeline

    NRCS Combined Data (SSURGO components/horizons)
    ↓
    prepare_nrcs_training_data()
    ├── quality validation, name standardization, unsuitable-horizon filtering
    ├── auto grouping strategy selection [select_optimal_grouping()]
    └── property coalescing + soil_group assignment
    ↓
    fit_depth_gp_models()
    ├── hierarchical fallback grouping [apply_hierarchical_grouping()]
    └── per-group GP fitting [fit_individual_gp_model() -> GPfit::GP_fit()]
    ↓
    GP Models (soilSIM_gp_models: by property x soil group) ─────┐
                                                                  │
    Monte Carlo Simulation Output (long format)                   │
    (simulate_monte_carlo() / SSURGO simulation, separate module) │
    ↓                                                             │
    match_soils_to_gp_models() ◄──────────────────────────────────┘
    ↓ (cokey -> gp_model_group mapping)
    apply_depth_gp_to_simulation() [MASTER]
    ├── per-cokey NRCS GP adjustment  [apply_nrcs_trend_adjustments()]
    ├── per-cokey local GP adjustment [apply_local_gp_adjustments()]
    │   └── both funnel through apply_gp_depth_trends()
    │       ├── reshape to matrices [convert_to_property_matrices()]
    │       ├── vertical-correlation adjustment
    │       │   [preserve_correlation_structure_joint() (default)
    │       │    or preserve_correlation_structure() ("gp_quantile_retrofit")]
    │       └── reshape back to long format [convert_to_long_format()]
    ↓
    combine_and_validate_results() + validate_integration_results()
    ↓
    Final Results: GP-depth-adjusted, correlation-preserving realizations per cokey
    ↓
    Statistics & Diagnostics (validation, summarization) [downstream module]

In the SSURGO simulation pipeline only the local branch is used:
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
-\>
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md)
-\>
[`adjust_one_cokey_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/adjust_one_cokey_depth_trend.md)
-\>
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md).

## Key Integration Points

### 1. Method dispatch inside `apply_gp_depth_trends()`

``` r

vertical_correlation_method <- config$monte_carlo$vertical_correlation_method %||% "joint_copula"
vertical_correlation_gating <- isTRUE(config$monte_carlo$vertical_correlation_gating)

if (preserve_correlations && length(property_matrices) >= 2) {
  if (identical(vertical_correlation_method, "joint_copula")) {
    preserve_correlation_structure_joint(
      property_matrices, gp_predictions, unique_depths, primary_property,
      gp_models = gp_models, boundary_distinctness = boundary_distinctness
    )
  } else {
    preserve_correlation_structure(property_matrices, gp_predictions, unique_depths, primary_property)
  }
} else {
  apply_individual_adjustments(property_matrices, gp_predictions, unique_depths)
}
```

### 2. Rank-carrying quantile retrofit (`gp_quantile_retrofit`, and `adjust_simulation_depthwise()`)

``` r

# preserve_correlation_structure()
gp_ratio <- calculate_safe_gp_ratio(gp_means, i)          # clamped to [0.1, 10]
adjusted_curr <- apply_quantile_adjustment(
  reference_quantiles, curr_values, prev_values, gp_ratio, n_sims
)                                                          # == prev_values * gp_ratio
adjusted_matrix[i, ] <- correct_distribution_shape(curr_values, adjusted_curr)
```

### 3. GP model group lookup feeding NRCS adjustment

``` r

# process_single_cokey()
model_group <- match_simulations_to_nrcs_models(cokey, cokey_mapping)
result_data <- apply_nrcs_trend_adjustments(
  result_data, gp_models, model_group, properties, preserve_correlations, config = config
)
```

### 4. Wrapper delegation for the single-cokey convenience path

``` r

# apply_nrcs_gp_adjustments_with_correlations()
properties <- infer_simulation_properties(simulation_data)
apply_nrcs_trend_adjustments(
  cokey_data = simulation_data,
  gp_models = nrcs_gp_models,
  model_group = model_group,
  properties = properties,
  preserve_correlations = preserve_correlations
)
```

### 5. Depth-scaled GP prediction shared by every consumer

``` r

# predict_gp_depth_trends() - called from get_nrcs_gp_predictions(), generate_local_predictions(),
# extract_nrcs_depth_trends(), validate_gp_models() and adjust_simulation_depthwise()
scaled_depths <- (new_depths - scaling$min) / scaling$range
scaled_depths <- pmax(0, pmin(1, scaled_depths))
predictions <- GPfit::predict.GP(gp_model_info$gp_model, xnew = as.matrix(scaled_depths))
```

## Dependencies

**External packages**:

- `GPfit` -
  [`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html) /
  [`GPfit::predict.GP()`](https://rdrr.io/pkg/GPfit/man/predict.html)
  are the GP regression engine (single covariate: scaled depth);
  [`GPfit::corr_matrix()`](https://rdrr.io/pkg/GPfit/man/corr_matrix.html)
  is used to evaluate the fitted correlation function in
  [`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md).
- `future` / `future.apply` - cokey-level parallel dispatch in
  `process_cokeys_parallel()` through the shared
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  helper
  ([`future::multisession`](https://future.futureverse.org/reference/multisession.html);
  the caller’s plan is restored on exit).
- `dplyr` - pervasive for grouping/summarizing/filtering/joining.
- Base `stats` - [`ecdf()`](https://rdrr.io/r/stats/ecdf.html),
  [`quantile()`](https://rdrr.io/r/stats/quantile.html),
  [`pnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html),
  [`cor()`](https://rdrr.io/r/stats/cor.html),
  [`var()`](https://rdrr.io/r/stats/cor.html),
  [`sd()`](https://rdrr.io/r/stats/sd.html),
  [`approx()`](https://rdrr.io/r/stats/approxfun.html) implement the
  quantile-mapping, copula and diagnostics machinery.

**soilSIM dependencies (inputs)**:

- Monte Carlo simulation output
  ([`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)’s
  array via
  [`flatten_simulation_array_to_long()`](https://jjmaynard.github.io/soilSIM/reference/flatten_simulation_array_to_long.md),
  or a long-format `simulation_data`) is the primary upstream input to
  [`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)
  (single cokey) and
  [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)
  (whole dataset); the SSURGO simulation pipeline supplies long-format
  draws to
  [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md).
- [`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
  (`core-distributions.R`) repairs the depth kernel and the
  property-correlation matrix; the Cholesky factors of both are taken
  inside
  [`sample_joint_depth_property_copula()`](https://jjmaynard.github.io/soilSIM/reference/sample_joint_depth_property_copula.md).
- Shared utility functions (validation, logging, configuration, error
  handling) -
  [`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md),
  [`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md),
  [`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
  [`validate_properties()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties.md),
  [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
  [`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md),
  [`safe_coalesce()`](https://jjmaynard.github.io/soilSIM/reference/safe_coalesce.md),
  [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
  [`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
  [`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md),
  [`get_package_versions()`](https://jjmaynard.github.io/soilSIM/reference/get_package_versions.md),
  [`auto_detect_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/auto_detect_soil_properties.md) -
  are defined elsewhere in the package.
- [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
  (`core-simulation.R`) attaches the `bound_sd` column that the optional
  discontinuity gating reads.

**Downstream consumers**:

- The `integrated_data`/`validation_results` produced by
  [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)
  feed the Statistics & Diagnostics group (percentile/summary statistics
  computation and the broader validation-diagnostics workflow).
  [`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
  [`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md),
  [`calculate_model_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_model_diagnostics.md),
  `assess_trend_monotonicity()` and `assess_realistic_values()` are also
  used by the GP diagnostics in `diagnostics.R` /
  `diagnostics-checks.R`.

## Data Flow In/Out

**In**:

- NRCS/SSURGO combined component-horizon data (`cokey`,
  `hzdept_r`/`hzdepb_r`, taxonomic columns, raw property columns) -\>
  [`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md).
- Monte Carlo realizations (long-format simulation data frame with
  `cokey`, `hzdept_r`, `simulation_number`, and per-property columns; or
  the raw `[horizon, property, realization]` array from
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md),
  or `[depth x simulation]` matrices) -\>
  [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
  /
  [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)
  /
  [`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)
  /
  [`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md).
- Fitted GP models
  ([`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
  output) and a cokey-to-group mapping
  ([`match_soils_to_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/match_soils_to_gp_models.md)
  output) -\> the NRCS integration entry points.
- Correlation matrices (flat or genhz-keyed) -\>
  [`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)
  (consumed only to pick which matrix to hand to the Monte Carlo
  generator).
- Optional nested `config$monte_carlo$vertical_correlation_method` /
  `vertical_correlation_gating` (produced by
  [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md)).

**Out**:

- A fitted GP model set
  ([`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)’s
  return value: per-property, per-group models + diagnostics + summary),
  optionally persisted via the internal
  [`export_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/export_gp_models.md)
  /
  [`load_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/load_gp_models.md).
- GP-depth-adjusted, correlation-preserving realizations per cokey - a
  long data frame (same rows as the input) from
  [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
  /
  [`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md)
  /
  [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md),
  a single-cokey long data frame with validation attributes
  ([`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)),
  or a whole-dataset result list
  ([`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)’s
  `integrated_data` + `integration_metadata` + `validation_results`).

## Behavior Notes and Limitations

- The `"joint_copula"` random draws are not seeded inside the package
  functions; reproducibility comes from the caller’s
  [`set.seed()`](https://rdrr.io/r/base/Random.html) (or
  `simulate_ssurgo_mapunit_draws(seed = )`). `GPfit`’s genetic-algorithm
  search and
  [`k_fold_gp_cv()`](https://jjmaynard.github.io/soilSIM/reference/k_fold_gp_cv.md)’s
  fold assignment also use the global RNG (fitted results are stable
  across runs but not bit-identical).
- `"gp_quantile_retrofit"`: each realization keeps its surface
  percentile at every depth, producing near-perfect depth correlation
  (see above).
- Property correlation in the copula is estimated from the surface-depth
  draws only and applied at every depth; the depth kernel uses a single
  length-scale (the mean over properties with a fitted GP model).
- In `"hybrid"` mode the local GP is fitted on data already adjusted by
  the NRCS step.
- [`process_single_cokey()`](https://jjmaynard.github.io/soilSIM/reference/process_single_cokey.md)
  returns `NULL` for cokeys with fewer than two rows, so those rows are
  absent from
  [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)’s
  `integrated_data`.
- [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)
  computes `n_cokeys_successful`/`success_rate` from the number of list
  entries (including `NULL` entries), so failed cokeys can be counted as
  successes in the reported metadata.
- The local GP needs at least 3 aggregated depth points; cokeys with
  exactly two depths pass the `min_depths = 2` gate of the SSURGO
  pipeline but are returned unchanged.
- The NRCS property mapping is a proxy table (silt uses the sand model,
  bulk density uses the clay model, CEC/SOC/OM/water retention use the
  organic-matter model).

## Usage Example

``` r

# 1. Prepare NRCS training data and fit stratified GP depth-trend models
nrcs_training <- prepare_nrcs_training_data(
  nrcs_combined_data,
  grouping_strategy = "auto",
  max_depth = 200
)

gp_models <- fit_depth_gp_models(
  nrcs_training,
  properties = c("clay_pct", "sand_pct", "pH", "organic_matter"),
  optimize_hyperparameters = TRUE
)

predict(gp_models, new_depths = seq(0, 150, by = 10), property = "clay_pct")

# 2. Map the simulation's cokeys onto GP model groups (internal function)
cokey_mapping <- soilSIM:::match_soils_to_gp_models(
  simulated_cokeys = unique(sim_long$cokey),
  nrcs_combined_data = nrcs_combined_data,
  gp_models = gp_models,
  property = "clay_pct"
)

# 3. Integrate a long-format simulation with the fitted GP models (internal function).
#    sim_long has cokey, hzdept_r, simulation_number and property columns.
integrated <- soilSIM:::apply_depth_gp_to_simulation(
  simulation_results = list(simulation_data = sim_long),
  gp_models = gp_models,
  cokey_mapping = cokey_mapping,
  integration_method = "hybrid",
  preserve_correlations = TRUE,
  parallel = FALSE
)

final_realizations <- integrated$integrated_data

# Exported per-cokey routes (one cokey's long-format rows):
adjusted <- apply_local_gp_adjustments(
  cokey_data, properties = c("claytotal", "sandtotal"),
  config = list(monte_carlo = list(vertical_correlation_method = "joint_copula"))
)
```
