# soilSIM Master Reference

*A single, code-verified description of the whole `soilSIM` R package: what it is, how the code is
organized, what every function does, how the functions connect, and every use case it supports.*

Written for: scientists and developers who are new to the package and want the whole picture before
diving into one area. State of the code described: `soilSIM` 0.4.0 plus the unreleased organic-horizon
redesign (development version, September 2026). Everything here was checked against the R source in
`R/`; where an older document disagrees with the code, the code wins.

**How to use this document**

| If you want to... | Read |
|---|---|
| Understand the idea and the architecture | [1. What soilSIM is](#1-what-soilsim-is) and [2. Repository map](#2-repository-map) |
| Find the function you should call | [3. Public API at a glance](#3-public-api-at-a-glance) |
| Learn what a specific function does, its inputs, outputs, callers | [4. Subsystem reference](#4-subsystem-reference) |
| See how the pieces are wired into pipelines | [5. How everything connects](#5-how-everything-connects) |
| Decide what the package can do for your problem | [6. Use cases](#6-use-cases) |
| Look up settings, options, constants, caches | [7. Configuration and options](#7-configuration-and-options-reference) |
| Know what does not work or is approximate | [8. Known limitations](#8-known-limitations-and-open-issues) |
| Find the right vignette or developer doc | [9. Documentation map](#9-documentation-map) |
| Look up any function by name | [Appendix A](#appendix-a-alphabetical-function-index) |

## Contents

1. [What soilSIM is](#1-what-soilsim-is)
2. [Repository map](#2-repository-map)
3. [Public API at a glance](#3-public-api-at-a-glance)
4. [Subsystem reference](#4-subsystem-reference)
   - 4.1 SSURGO adapter: acquisition, processing, infilling
   - 4.2 SSURGO simulation adapter, SOLUS100 adapter, raster cache, raster-native distribution fitting
   - 4.3 Bayesian fusion core
   - 4.4 Distribution fitting, ILR/texture, correlations, Monte Carlo engine
   - 4.5 Gaussian-process depth-trend modeling and multivariate depth adjustment
   - 4.6 Profile, component and horizon-depth simulation; available water storage
   - 4.7 Statistics, correlation analysis, workflow diagnostics
   - 4.8 Support layer: utilities, logging, configuration, I/O, parallel, constants, S3 classes
5. [How everything connects](#5-how-everything-connects)
6. [Use cases](#6-use-cases)
7. [Configuration and options reference](#7-configuration-and-options-reference)
8. [Known limitations and open issues](#8-known-limitations-and-open-issues)
9. [Documentation map](#9-documentation-map)
- [Appendix A: alphabetical function index](#appendix-a-alphabetical-function-index)

---

## 1. What soilSIM is

### 1.1 The problem

Soil property maps and soil survey tables carry uncertainty that most downstream models ignore.
SSURGO (the US soil survey database) reports, for each map-unit component and horizon, a **low,
representative, and high** value (`_l`, `_r`, `_h`) rather than a single number. SOLUS100 (a gridded
100 m machine-learning soil product) reports a prediction with a prediction interval. The two products
disagree in place and have different strengths: SSURGO is polygon-based expert knowledge, SOLUS100 is
continuous spatial modeling. `soilSIM` turns each product's uncertainty into a **probability
distribution**, simulates realizations from it that respect how properties co-vary, and **fuses** two
sources with Bayes' rule to produce a posterior that is tighter than either.

### 1.2 The method in five steps

1. **Fit a distribution to a percentile triplet.** A `(low, representative, high)` triplet, or any
   set of percentiles, is converted into a fitted distribution (triangular, uniform, normal, lognormal,
   beta, metalog, or a piecewise-linear CDF; family chosen explicitly or automatically from the
   triplet's skew).
2. **Simulate correlated realizations.** Properties are drawn jointly through a Gaussian copula
   whose correlation matrix comes from the data, a user matrix, or bundled KSSL laboratory reference
   matrices. Sand, silt and clay are simulated in **isometric-log-ratio (ILR) coordinates** so every draw
   sums to 100 percent.
3. **Impose depth structure.** Gaussian-process (GP) models of property-versus-depth trends, and a
   Kronecker-separable depth x property copula, give realizations realistic vertical behavior instead of
   independent horizons.
4. **Simulate the profile itself.** Component percentages, horizon boundaries and thicknesses can
   be perturbed using soil-series (OSD) distinctness information, and water retention can be derived
   through the ROSETTA/Van Genuchten route.
5. **Fuse sources.** Two distributions for the same quantity (a prior and a likelihood) are combined:
   exactly (conjugate normal-normal, beta, gamma), or generally (grid KDE, metalog, ILR for texture), on
   plain numbers or on whole `terra::SpatRaster` grids, cell by cell.

### 1.3 Architecture: a generic core plus data-source adapters

The package is deliberately **data-source-agnostic**. The statistical machinery names no data
product; it operates on any low/representative/high triplet or prior/likelihood pair. Two concrete
**adapters** shape a data product into that generic form:

- **SSURGO adapter**: tabular acquisition (`soilDB` Soil Data Access queries), cleaning, infilling
  and simulation. It is the *prior* side of the raster fusion pipeline.
- **SOLUS100 adapter**: raster fetch (`soilDB::fetchSOLUS()`) with trapezoidal depth-window averaging.
  It is the *likelihood* side.

New products (for example HWSD or SoilGrids) are intended to plug in as further adapters that reuse
the same core; see use case U16 in [6. Use cases](#6-use-cases).

```
   ORCHESTRATORS   run_fusion(), run_fusion_group(), run_fusion_multiproperty()  (orchestrate-fusion.R)
   (glue a whole  simulate_ssurgo_mapunit_draws(), infill_ssurgo_data()               (adapter-ssurgo-simulate.R)
    pipeline)      fetch_ssurgo_data(), diagnose_workflow(), simulate_monte_carlo()
                                    |
   ADAPTERS        SSURGO: adapter-ssurgo-acquire.R / -process.R / -infill.R / -simulate.R
   (data-source    SOLUS100: adapter-solus.R            AWS model: model-aws.R
    specific)      (further adapters would plug in here)
                                    |
   CORE            core-distributions.R, core-distributions-raster.R, core-correlations.R,
   (data-source    core-montecarlo.R, core-gp.R, core-simulation.R, core-fusion.R,
    agnostic)      statistics.R, diagnostics.R, diagnostics-checks.R
                                    |
   SUPPORT         utils.R, logging.R, config.R, io.R, parallel.R, constants.R, classes.R,
   (shared,        geometry.R, property-names.R, cache.R, soilSIM-package.R, sysdata.rda
    leaf)
```

Each layer calls only the layers below it (with two narrow documented reaches from support into the
SSURGO adapter). The core is where the science lives; the adapters are where data quirks live.

### 1.4 Vocabulary used throughout

| Term | Meaning |
|---|---|
| **AOI** | Area of interest: a WKT polygon (EPSG:4326) for SSURGO downloads, or a `terra::SpatVector` (projected, typically EPSG:5070) for raster work. |
| **mukey / cokey / chkey** | SSURGO map-unit key / component key / horizon key. A map unit contains several components (soils); a component has horizons. |
| **`_l` / `_r` / `_h`** | SSURGO low / representative / high value columns for a property, e.g. `claytotal_l`, `claytotal_r`, `claytotal_h`. |
| **Percentile triplet** | Three values that pin a distribution: `l`, `r`, `h`, interpreted as probabilities `lh_percentile` (default 0.05 / 0.5 / 0.95 for l/r/h). |
| **Percentile list / percentile rasters** | A named list of single-layer `SpatRaster`s (`P05`, `P25`, ... for SSURGO; `P025`, `P50`, `P975` for SOLUS) plus the matching `probs` vector: the raster form of a fitted distribution. |
| **Prior / likelihood / posterior** | Two sources' distributions for one quantity and their Bayesian combination. In the raster pipeline SSURGO is the prior, SOLUS100 the likelihood. |
| **Draws / realizations** | Monte Carlo samples. `simulation_number` indexes a replicate; `n_realizations` is how many. |
| **ILR** | Isometric log-ratio transform; maps a 3-part composition (sand, silt, clay) to two unconstrained coordinates `ilr1`, `ilr2` and back, so simulated texture always sums to 100. |
| **genhz** | Generalized master horizon (A, B, C, E, O, ...), derived from `hzname` by `classify_genhz()`, used to look up KSSL reference correlations. |
| **KSSL** | USDA Kellogg Soil Survey Laboratory data; bundled correlation matrices (`R/sysdata.rda`) serve as reference correlations. |
| **Copula** | A device that couples arbitrary marginal distributions through a correlation matrix: draw correlated normals, map to uniforms, apply each property's own quantile function. |
| **GP** | Gaussian process; models a property as a smooth function of depth; used for trends and the depth length-scale. |
| **OSD** | Official Series Description; supplies horizon-boundary distinctness for perturbing depths. |
| **Exported vs internal** | Only user-facing building blocks are exported; most orchestrators are documented but internal and are called as `soilSIM:::name()`. |

### 1.5 Status of the package

Version 0.4.0 removed all deprecated pre-0.2 names (a breaking change), and an unreleased
organic-horizon redesign keeps organic (O) horizons at their true depths with organic-appropriate
estimates. The exported API is 126 objects (124 functions plus constants) and 16 registered S3 methods;
the rest (about 460 functions) is internal. The test suite has 19 test files with about 540
`test_that` blocks (about 2,300 passing expectations at the last full run).

---

## 2. Repository map

### 2.1 Top level of `soilSIM/`

| Path | What it holds |
|---|---|
| `R/` | 28 source files, about 31,600 lines, 590 top-level function definitions ([2.2](#22-r-source-files)). |
| `NAMESPACE`, `DESCRIPTION` | Generated exports (126 `export()`, 16 `S3method()`); dependencies (`terra`, `soilDB`, `aqp`, `GPfit`, `dplyr`, `tidyr`, `Hmisc`, `Matrix`, `fitdistrplus`, `digest`, `future`, `future.apply`, ...). |
| `man/` | 517 generated Rd help pages (exported and internal). |
| `vignettes/` | 11 user vignettes (real-data walkthroughs) and `vignettes/articles/` with 11 generated architecture articles (copies of `docs/`). |
| `docs/` | The developer reference: `00_overview.md` and ten group documents `01`-`10`, and this master reference. |
| `tests/testthat/` | 19 test files (one per `R/` area) and `helper-fixtures.R` (synthetic data builders). |
| `inst/extdata/` | Nine cached `.rds` real-data snapshots (SSURGO Amador area, Salinas Valley fusion results, ROSETTA example, depth-simulation output) used by the vignettes so they build offline. |
| `R/sysdata.rda` | Internal data: KSSL reference correlation matrices by generalized horizon. |
| `data-raw/` | Provenance scripts: `build_kssl_reference_correlations.R`, `build_vignette_data.R` (live-network snapshot builder), `benchmark_performance.R`, `generate_architecture_articles.R`. Not shipped in the built package. |
| `_pkgdown.yml`, `pkgdown/` | Website configuration; reference groups are driven by roxygen `@family` tags. |
| `NEWS.md`, `README.Rmd`/`README.md`, `CONTRIBUTING.md` | Change log, landing page, naming/style rules. |
| `planning-docs/` | Internal tracking documents (git-ignored): design plans, known-issues tracker, audit notes. |

### 2.2 R source files

Layer: S = support, C = core, A = adapter, O = orchestrator/model. "Fns" = top-level functions defined in
the file; "Exp" = how many of them (or exported constants) are exported.

| File | Layer | Lines | Fns | Exp | Role |
|---|---|---|---|---|---|
| `adapter-ssurgo-acquire.R` | A | 1800 | 17 | 0 | Soil Data Access download, restriction flags, component recovery, on-disk cache |
| `adapter-ssurgo-process.R` | A | 994 | 14 | 3 | Horizon/component cleaning and quality reporting |
| `adapter-ssurgo-infill.R` | A | 3533 | 50 | 14 | Six-strategy infilling hierarchy, Saxton-Rawls water retention, organic-horizon estimates, validation rules |
| `adapter-ssurgo-simulate.R` | A/O | 859 | 14 | 5 | SSURGO map-unit Monte Carlo draws, percentile rasters (the prior side) |
| `adapter-solus.R` | A | 388 | 8 | 5 | SOLUS100 fetch and depth-window averaging (the likelihood side) |
| `model-aws.R` | O | 235 | 4 | 1 | ROSETTA + Van Genuchten available water storage |
| `core-distributions.R` | C | 1478 | 41 | 16 | Percentile-triplet fitting, quantile functions, ILR transforms, composition groups |
| `core-distributions-raster.R` | C | 313 | 13 | 10 | The same fits and quantile functions on `SpatRaster` inputs |
| `core-correlations.R` | C | 181 | 4 | 1 | Correlation-matrix repair, KSSL reference matrices |
| `core-montecarlo.R` | C | 3123 | 51 | 2 | Correlated Monte Carlo engine and constraints |
| `core-gp.R` | C | 4935 | 76 | 13 | GP depth-trend fitting, prediction, copula depth adjustment, integration |
| `core-simulation.R` | C | 1682 | 21 | 2 | Component composition, cokey horizon simulation, profile-depth simulation |
| `core-fusion.R` | C | 2683 | 49 | 20 | Scalar and raster Bayesian fusion, texture fusion, per-pixel AWC |
| `orchestrate-fusion.R` | O | 433 | 6 | 0 | The fusion run and the three `run_fusion*` orchestrators over it |
| `statistics.R` | C | 2197 | 43 | 14 | Descriptive statistics, correlation, distribution, outlier analysis |
| `diagnostics.R` | C | 1238 | 16 | 1 | Workflow-level diagnostics and reports |
| `diagnostics-checks.R` | C | 2130 | 56 | 0 | The individual check/score helpers behind the diagnostics |
| `cache.R` | S | 289 | 14 | 5 | Disk cache for raster/percentile/tabular results (30-day TTL) |
| `utils.R` | S | 1827 | 41 | 3 | Horizon classification, data-quality validation, helpers |
| `logging.R` | S | 287 | 5 | 0 | Quiet-by-default logging |
| `config.R` | S | 330 | 4 | 1 | Default configuration and merging |
| `io.R` | S | 237 | 4 | 0 | Robust CSV/Excel reading and writing |
| `parallel.R` | S | 100 | 1 | 0 | The single `future`-based parallel helper |
| `classes.R` | S | 342 | 22 | 6 | S3 result classes and their methods |
| `constants.R` | S | 84 | 0 | 0 | Package-wide constants |
| `geometry.R` | S | 763 | 11 | 1 | WKT/geometry validation |
| `property-names.R` | S | 453 | 7 | 3 | Property synonym resolution |
| `soilSIM-package.R` | S | 180 | 1 | 0 | Package documentation, `.onLoad`, `globalVariables` |

Note: `aqp` (`SoilProfileCollection`), `terra` (rasters), `soilDB` (Soil Data Access, OSD, SOLUS,
ROSETTA) and `GPfit` are the main external engines; Suggests include `ggplot2`, `corrplot`,
`truncnorm`, `readxl`/`openxlsx`, `httr`, `soiltexture`.

### 2.3 Tests and vignettes

Every functional area has a `test-<area>.R`. Tests that need the network use `skip_if_offline()`;
raster tests use small synthetic rasters from `helper-fixtures.R`. The eleven vignettes use cached real
data from `inst/extdata/` for evaluated chunks and show the live-fetch calls in `eval = FALSE`
chunks: see [9. Documentation map](#9-documentation-map).

---

## 3. Public API at a glance

The 126 exports, grouped by what you want to do. Functions marked *(I)* are **internal** orchestrators
that a user normally needs: they are not exported, so call them as `soilSIM:::name()`.

### 3.1 Get and prepare SSURGO data

| Function | What it does |
|---|---|
| `process_ssurgo_data()` | Main entry point: clean horizon and component tables (soil-aware outlier policy, standardized names). |
| `process_ssurgo_horizons()`, `process_ssurgo_components()` | The horizon-level and component-level halves of the cleaning step. |
| `process_soil_properties_comprehensive()` | Full property infilling pipeline (foundation properties, then water retention, then the rest). |
| `infill_missing_property_data()`, `infill_water_retention_saxton_rawls_integrated()` | Infill one property's gaps; estimate 1/3-bar and 15-bar water retention from texture and bulk density (Saxton-Rawls). |
| `impute_rfv_values()`, `learn_property_ranges()`, `clean_property_data()` | Rock-fragment imputation for a row; learn plausible ranges from data; the shared value cleaner. |
| `is_unsuitable()`, `classify_horizon_material()`, `summarize_unsuitable_horizons()` | Flag bedrock/pan/restrictive (and optionally organic) horizons; classify a horizon as organic, mineral or restrictive; summarize flagged horizons. |
| `default_property_config()`, `create_custom_property_config()`, `create_validation_config()`, `add_range_rule()`, `add_relationship_rule()`, `apply_validation_rules()`, `property_contextual_ranges()` | Per-property behavior and validation rules. |
| `available_properties()`, `predefined_properties()`, `default_property_synonyms()`, `distributions_for_properties()` | The property vocabulary and synonyms. |
| `fetch_ssurgo_data()` *(I)*, `download_ssurgo_tabular()` *(I)*, `infill_ssurgo_data()` *(I)* | Download (WKT AOI, cached) and infill in one call. |
| `validate_data_quality()` | Score a data frame's completeness/consistency. |

### 3.2 Fit distributions and simulate

| Function | What it does |
|---|---|
| `fit_percentile_triplet()`, `quantile_from_fit()` | Fit a distribution to `(l, r, h)`; evaluate its quantile function. |
| `fit_normal_triplet()`, `fit_beta_mle_newton()`, `fit_metalog_linear()`, `quantile_triangular()`, `quantile_beta()`, `quantile_normal()`, `quantile_linear_cdf()`, `quantile_metalog_linear()`, `resolve_property_family()` | Family-specific fitters and quantile functions; automatic family choice from skew. |
| `ilr_forward()`, `ilr_inverse()` | Sand/silt/clay to ILR coordinates and back (sum-to-100 guaranteed). |
| `simulate_monte_carlo()` | The correlated Monte Carlo engine; returns a `soilSIM_simulation`. |
| `default_monte_carlo_config()` | Defaults for the engine (distribution family, texture composition group, correlation and vertical-correlation options, thresholds). |
| `ensure_positive_definite_matrix()`, `validate_correlation_matrix()`, `classify_genhz()` | Correlation-matrix repair/validation; horizon-name to master-horizon class (for KSSL correlations). |
| `simulate_component_composition()` | Simulate component percentages (`sim_comppct`) for a map unit. |
| `remove_organic_layer()` | Opt-in: strip a thin organic layer and re-anchor depths to the mineral surface. |
| `compare_percentile_methods()` | Compare percentile-sampling methods on a percentile set. |

### 3.3 Depth trends and depth structure

| Function | What it does |
|---|---|
| `prepare_nrcs_training_data()`, `select_optimal_grouping()` | Build a GP training set and choose a grouping strategy. |
| `fit_depth_gp_models()`, `fit_individual_gp_model()`, `predict_gp_depth_trends()`, `validate_gp_models()` | Fit regional GP models per property/group (returns `soilSIM_gp_models`); predict; validate. |
| `apply_gp_depth_trends()`, `apply_nrcs_trend_adjustments()`, `apply_local_gp_adjustments()` | Apply GP trends to simulated data (one dispatch point; regional-model and per-component variants). |
| `adjust_simulation_depthwise()` | Multi-property depth adjustment preserving cross-property correlation. |
| `convert_to_property_matrices()`, `extract_depth_length_scale()`, `validate_joint_correlation_structure()` | Reshape long data to depth-by-simulation matrices; get a real-units depth length-scale from a fit; validate the joint correlation structure. |

### 3.4 Fuse two sources (scalar and raster)

| Function | What it does |
|---|---|
| `fuse_normal_normal()`, `fuse_beta()`, `fuse_gamma()`, `fuse_distribution()`, `fuse_bivariate_normal()` | Closed-form fusion of a prior and likelihood (also work on `SpatRaster`s). |
| `convert_normal_to_lognormal()`, `convert_lognormal_to_normal()`, `convert_moments_to_beta()`, `convert_moments_to_gamma()`, `convert_beta_to_moments()`, `convert_gamma_to_moments()` | Moment conversions used by the fusion routes. |
| `update_prior()` | General grid-KDE posterior from arbitrary prior/likelihood samples. |
| `fuse_property()` (S3 generic), `new_percentile_rasters()`, `fuse_adaptive()`, `resolve_property_dist()`, `align_percentile_probs()` | Raster fusion entry points and helpers (default method for plain vectors, `percentile_rasters` method for rasters). |
| `fit_normal_raster()`, `fit_beta_mom_raster()`, `fit_beta_mle_newton_raster()`, `fit_gamma_mom_raster()`, `fit_metalog_linear_raster()`, `check_metalog_feasibility_raster()`, `quantile_*_raster()` | Raster-native fits and quantile functions. |
| `remarginalize_ensemble_to_posterior()`, `remarginalize_awc()` | Per-pixel posterior draws and per-pixel available water capacity. |
| `run_fusion()` *(I)*, `run_fusion_group()` *(I)*, `run_fusion_multiproperty()` *(I)* | One-call SSURGO x SOLUS100 fusion over an AOI (one property; a texture group; many properties and depth windows). |

### 3.5 SSURGO and SOLUS100 raster adapters, cache

| Function | What it does |
|---|---|
| `fetch_ssurgo_mukey_raster()`, `simulate_ssurgo_mapunit_draws()`, `fetch_ssurgo_percentiles()`, `property_to_sim_column()`, `SSURGO_SIM_PROPERTY_COLUMNS` | The prior side: map-unit key raster, simulated draws, percentile rasters, id-to-column mapping. |
| `fetch_solus_percentiles()`, `fetch_solus_percentiles_multiproperty()`, `fetch_solus_low_pred_high()`, `closest_solus_depth_slice()`, `solus_depth_window_weights()` | The likelihood side: SOLUS100 percentile rasters for a depth window. |
| `build_cache_key()`, `cache_get()`, `cache_set()`, `CACHE_TTL_SECONDS`, `unwrap_nested_rasters()` | The disk cache (30-day TTL) and raster (de)serialization. |

### 3.6 Statistics, diagnostics, water storage

| Function | What it does |
|---|---|
| `analyze_soil_statistics()` | Main statistics entry point; returns a `soilSIM_statistics`. |
| `compute_property_statistics()`, `compute_stratified_correlations()`, `run_comprehensive_correlation_analysis()`, `analyze_texture_correlations()`, `analyze_property_distributions()`, `fit_property_distributions()`, `detect_comprehensive_outliers()`, `identify_numeric_soil_properties()` | The individual analysis steps. |
| `default_statistics_config()`, `validate_statistical_config()`, `validate_statistical_results()`, `generate_statistical_quality_report()` | Statistics configuration and QA. |
| `diagnose_workflow()`, `default_diagnostics_config()` | End-to-end workflow diagnostics (returns `soilSIM_diagnostics`). |
| `van_genuchten()` | Evaluate the Van Genuchten water-retention curve. `compute_aws()` *(I)* and `simulate_vg_aws()` *(I)* give ROSETTA-based available water storage. |

### 3.7 Configuration and result objects

| Function | What it does |
|---|---|
| `default_config()` | The baseline configuration list. |
| `new_soilSIM_simulation()`, `new_soilSIM_statistics()`, `new_soilSIM_gp_models()`, `new_soilSIM_fusion()`, `new_soilSIM_diagnostics()`, `new_soilSIM_property_config()` | Constructors for the classed results (print/summary/plot/predict methods are registered S3 methods). |

Not exported but frequently referenced: `simulate_cokey_generalized()`, `simulate_profile_depths()`,
`simulate_and_perturb_soil_profiles()`, `apply_depth_gp_to_simulation()`, `fuse_property_adaptive()`,
`fuse_texture_group()`, `infill_soil_property()`, `generate_validation_report()`. All are documented in
[4. Subsystem reference](#4-subsystem-reference).

---

## 4. Subsystem reference

Each subsection describes one area: its purpose, the data flow through its functions, a table with **every**
function in its files (exported or internal, what it does, key inputs and returns, callers and callees),
design notes, configuration read, the handoff contract with neighboring areas, and the use cases it serves.
"Exp" is `Y` (exported), `N` (internal, call as `soilSIM:::name()`), or `S3` (method).

### 4.1 SSURGO adapter: acquisition, processing, infilling (plus geometry and property-name helpers)
**Files:** `R/adapter-ssurgo-acquire.R`, `R/adapter-ssurgo-process.R`, `R/adapter-ssurgo-infill.R`, `R/geometry.R`, `R/property-names.R`. **Layer:** adapter (with support helpers for AOI/geometry validation and property-name validation). **Exported:** 21 of 99 functions.

#### Purpose and role in the package
This area turns a WKT area of interest (AOI) into a clean, gap-free, horizon-level SSURGO table that the generic Monte Carlo / fusion core can consume. It queries NRCS Soil Data Access (SDA) for the mapunit -> component -> horizon (chorizon) hierarchy, including the low / representative / high (`_l/_r/_h`) value for each property, rock-fragment volume (chfrags) and restriction/texture tables. It then cleans the values (string parsing, range limits, soil-aware outlier removal), flags horizons that cannot be used as soil material (`unsuitable_horizon`), and fills missing values with a six-strategy recovery hierarchy (horizon-name match, depth weighting, within-component interpolation, cross-component interpolation, pedotransfer / related-property estimates, group mean). Missing `_l/_h` bounds are then completed from learned or contextual spreads so every property has a usable percentile triplet. The scientific idea is conservative imputation: real reported values are never replaced, only NA cells are filled, and every filled cell records its method in the `infill_method` audit column. Organic (O) material is treated as real soil material with organic-appropriate pedotransfer estimates (Adams-style bulk density mixing, a bulk-density-driven fibric-to-sapric water-retention proxy, organic CEC/pH/rock-fragment defaults) instead of being discarded. Downstream, the output feeds distribution fitting and Monte Carlo simulation (percentile triplets per property) and the per-cokey Gaussian-process depth models. The geometry and property-name files are validators used by the acquisition entry point (and, for property names, by core modules): WKT/geometry checks and property-name lookup/synonym validation.

#### Data flow
```
WKT AOI (EPSG:4326)
 -> download_ssurgo_tabular()                       [internal, not exported]
      validate_download_inputs_ssurgo()
         -> validate_parameters() -> validate_wkt_geometry() [geometry.R] -> validate_properties_with_synonyms() [property-names.R]
      check_ssurgo_cache() --hit--> early return (empty recovery placeholders)
      build_ssurgo_property_lookup()                (15 rows incl. "rfv")
      process_aoi_and_get_mukeys_working()          (bbox in EPSG:5070; soilDB::mukey.wcs unless mukey_raster given)
      execute_ssurgo_query_working()                (soilDB::SDA_query; one row per horizon x chfrags class [x restriction x texture])
      aggregate_rock_fragment_volume_working()      (all chfrags records summed per chkey; no chfrags rows => 0/0/0)
      add_restriction_indicators_working()          (flags + unsuitable_horizon via is_unsuitable(exclude_organic = FALSE))
      fetch_ssurgo_all_components_working() -> recover_missing_horizon_components()
                                                    -> synthesize_component_horizons_from_siblings()
      validate_data_quality() -> cache_ssurgo_data() -> create_download_metadata()
   => list(ssurgo_data, mu, metadata, validation_results, cache_info,
           components_missing_horizons, components_recovered)
 -> process_ssurgo_data()  [exported; optional cleaning/standardisation stage]
      process_ssurgo_horizons() + process_ssurgo_components() -> prepare_ssurgo_for_infill()
      generate_processing_quality_report()
   => list(processed_data, horizon_data, component_data, processing_metadata, validation_results, quality_report)
 -> process_soil_properties_comprehensive()  [exported; called via infill_ssurgo_data() in the simulate area]
      Phase 1: sandtotal, claytotal, silttotal, dbovendry, om, rfv  -> process_single_property()
      Phase 2: infill_water_retention_saxton_rawls_integrated(), then generic pass for remaining wthirdbar/wfifteenbar gaps
      Phase 3: all other requested properties (ph1to1h2o, cec7, caco3, ec, ecec, gypsum, sar, ...)
      process_single_property() -> infill_soil_property()  or  infill_rfv_property_integrated() (rfv)
   => df + attributes processing_log, processing_time, properties_processed
 -> Monte Carlo core (percentile triplets <prop>_l/_r/_h)

infill_soil_property() order:
  ensure_infilling_columns -> clean_property_data -> is_unsuitable(exclude_organic = TRUE)
  -> default_property_config -> [fast path: infill_property_range_values only, if no gaps]
  (steps 1-4, 6 and the range infill run separately for organic and mineral rows)
  -> group_modify(process_property_group) [Strategies 1-3 via infill_missing_property_data]
  -> cross_component_property_interpolation [4, whole frame] -> related_property_estimation [5, whole frame]
  -> group_modify(process_property_group_fallback) [6, apply_group_fallback_mean]
  -> infill_property_range_values (fills _l/_h)
```

#### Function reference

##### Acquisition entry points and query builders (`adapter-ssurgo-acquire.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `download_ssurgo_tabular` | N | Master SSURGO download: validates inputs, checks the cache, resolves the AOI to mukeys, runs one SDA query, aggregates rock fragments, adds restriction flags, recovers components lacking horizons, validates, caches, and returns everything with metadata. Sets and restores the log option. | `aoi_wkt`, `properties` (15 base names incl. `"rfv"`), `include_restrictions = TRUE`, `cache_dir = NULL`, `force_download = FALSE`, `validate_data = TRUE`, `mukey_raster = NULL`, `verbose = getOption("ssurgo.verbose", FALSE)` -> list: `ssurgo_data`, `mu` (SpatRaster), `metadata`, `validation_results`, `cache_info`, `components_missing_horizons`, `components_recovered` | Calls `validate_download_inputs_ssurgo`, `check_ssurgo_cache`, `build_ssurgo_property_lookup`, `process_aoi_and_get_mukeys_working`, `execute_ssurgo_query_working`, `aggregate_rock_fragment_volume_working`, `add_restriction_indicators_working`, `fetch_ssurgo_all_components_working`, `recover_missing_horizon_components`, `cache_ssurgo_data`, `create_download_metadata`; used by `fetch_ssurgo_data`, `simulate_ssurgo_mapunit_draws` |
| `fetch_ssurgo_data` | N | Convenience wrapper: downloads with restrictions and validation on, then drops horizons deeper than `max_depth` and adds `preparation_metadata`. Its default `properties` are short synonym names that the SQL builder cannot match, so pass full base names. | `aoi_wkt`, `properties`, `max_depth = DEFAULT_MAX_DEPTH_CM` (NULL skips filter), `cache_dir = NULL`, `verbose = FALSE` -> same list as `download_ssurgo_tabular` with depth-filtered `ssurgo_data` | Calls `download_ssurgo_tabular`; no callers in `R/` (vignettes, data-raw) |
| `build_ssurgo_property_lookup` | N | Static table mapping each supported property to its SQL SELECT expressions (`_l/_r/_h`); the `rfv` row aliases `chf.fragvol_*` to `rfv_*`. | none -> data.frame(`Property`, `SSURGO_Label_Low`, `SSURGO_Label_Rep`, `SSURGO_Label_High`), 15 rows | Used by `download_ssurgo_tabular`, `predefined_properties` |
| `process_aoi_and_get_mukeys_working` | N | Converts the WKT to a terra polygon, projects to EPSG:5070 and collapses it to its bounding box; fetches the mukey raster from `soilDB::mukey.wcs` (or reuses `mukey_raster`) and lists unique mukeys. | `aoi_wkt`, `verbose = FALSE`, `mukey_raster = NULL` -> `list(aoi, mu, mukey_list)`; errors re-raised with `stop()` | Used by `download_ssurgo_tabular` |
| `execute_ssurgo_query_working` | N | Builds and runs the SDA SQL (mapunit INNER JOIN component INNER JOIN chorizon LEFT JOIN chfrags, optionally LEFT JOIN corestrictions and, via the representative chtexturegrp record, chtexture, with layered textures collapsed to one value per horizon and one restriction record kept per horizon) for the requested properties. Property names are matched exactly against the lookup. | `mukey_list`, `properties`, `ssurgo_lookup`, `include_restrictions = TRUE`, `verbose` -> horizon-grain data.frame (`data.frame()` on zero rows); `stop()` on query failure | Calls `soilDB::SDA_query`; used by `download_ssurgo_tabular` |
| `fetch_ssurgo_all_components_working` | N | Queries the component table alone (no chorizon join) so components without horizon rows can be identified. Best effort: failure returns an empty frame. | `mukey_list`, `verbose = FALSE` -> data.frame(`mukey, cokey, compname, comppct_l/r/h`) | Used by `download_ssurgo_tabular` |
| `aggregate_rock_fragment_volume_working` | N | Sums `rfv_l/_r/_h` over every chfrags record (identified by `chfragskey`) into one total per `chkey`; totals capped at 95. A chorizon with no chfrags rows is set to exactly 0/0/0. | `ssurgo_data`, `verbose = FALSE` -> data.frame with aggregated `rfv_*`; returned unchanged if rfv columns, `chkey` or `chfragskey` are absent | Used by `download_ssurgo_tabular` |
| `add_restriction_indicators_working` | N | Adds restriction, cemented-layer and organic-horizon indicator columns and then `unsuitable_horizon` from `is_unsuitable()` (default `exclude_organic = FALSE`, with a regex fallback inside tryCatch). | `ssurgo_data` (needs `resdept_l/r, reskind, texcl, lieutex, hzname, desgnmaster, hzdept_r`), `verbose` -> data.frame plus `missing_required_properties, restriction_top, hz_below_restriction, has_reskind_restriction, is_cemented, horizon_suggests_restriction, organic_horizon, texture_suggests_restriction, is_potentially_restrictive, unsuitable_horizon` | Calls `is_unsuitable`; used by `download_ssurgo_tabular` |

##### Component recovery (`adapter-ssurgo-acquire.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `recover_missing_horizon_components` | N | Finds components present in `all_components` but absent from the horizon data, and synthesizes profiles for them from same-named sibling components in the AOI. Coerces `chkey` to character before binding synthetic rows. | `ssurgo_data`, `all_components`, `verbose = FALSE` -> `list(ssurgo_data, components_missing_horizons, components_recovered (mukey, cokey, compname, n_sibling_cokeys_used))`; empty placeholders when nothing to do | Calls `synthesize_component_horizons_from_siblings`; used by `download_ssurgo_tabular` |
| `synthesize_component_horizons_from_siblings` | N | Builds a synthetic horizon profile for one component by averaging sibling rows within each `classify_genhz(hzname)` group (O/A/E/B/C/Cr/R): numeric columns are averaged, character columns take the modal value. Tags rows `infill_method = "component_aoi_average"`, `component_synthesized = TRUE`, `chkey = "synth_<cokey>_<genhz>"`. | `target_component`, `sibling_horizons` -> data.frame sorted by `hzdept_r` (0 rows if nothing classifiable) | Used by `recover_missing_horizon_components` |

##### Acquisition validation, cache and metadata (`adapter-ssurgo-acquire.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_download_inputs_ssurgo` | N | Validates parameter types, the WKT/geometry (bounds, area, complexity) and property names before any network call. | `aoi_wkt`, `properties`, `include_restrictions = TRUE`, `strict_geometry = TRUE`, `max_area_deg2 = 100` -> list `valid, errors, warnings, corrected_parameters, validation_metadata, message` | Calls `validate_parameters`, `validate_wkt_geometry`, `validate_properties_with_synonyms`; used by `download_ssurgo_tabular` |
| `validate_download_inputs_ssurgo_with_config` | N | Same validation, but reads `strict_geometry`, `max_area_deg2`, `generate_plots` from a config file or `default_config("validation")`; may enable DEBUG logging and produce a diagnostic report. | `aoi_wkt`, `properties`, `include_restrictions = TRUE`, `config_file = NULL`, `log_validation = TRUE` -> validation list as above | Calls `load_configuration`, `validate_wkt_geometry`, `validate_properties_with_synonyms`, `diagnose_ssurgo_download`; no callers in `R/` |
| `diagnose_ssurgo_download` | N | Turns a validation result into a report (status PASSED/FAILED/ERROR, error/warning counts, geometry and property summaries). | `validation_results` -> list `summary, details, [geometry_summary], [property_summary]` | Used by `validate_download_inputs_ssurgo_with_config` |
| `check_ssurgo_cache` | N | Looks for a cached `.rds` for the AOI/properties/restriction combination and returns it if not older than `max_age_days` and structurally complete. | `aoi_wkt`, `properties`, `include_restrictions`, `cache_dir`, `max_age_days = 30`, `verbose` -> NULL or `list(cache_hit, cache_file, timestamp, age_days, data, mu, metadata)` | Calls `generate_ssurgo_cache_key`; used by `download_ssurgo_tabular` |
| `cache_ssurgo_data` | N | Writes `list(data, mu, metadata)` to `<cache_dir>/<key>.rds`, creating the directory. | `data`, `mu`, `aoi_wkt`, `properties`, `include_restrictions`, `cache_dir`, `compress = TRUE`, `verbose` -> `list(cached, cache_file, cache_key, file_size_bytes)` or `list(cached = FALSE, error)` | Calls `generate_ssurgo_cache_key`; used by `download_ssurgo_tabular` |
| `generate_ssurgo_cache_key` | N | Builds a filename-safe key from digests of the WKT and sorted properties plus a restrictions suffix. | `aoi_wkt`, `properties`, `include_restrictions` -> string `ssurgo_<8>_<8>_with_restrictions\|no_restrictions` | Used by `check_ssurgo_cache`, `cache_ssurgo_data` |
| `create_download_metadata` | N | Assembles the run metadata (timing, counts, bbox area, validation pass flag, R version, data source). | `start_time`, `end_time`, `aoi_wkt`, `properties`, `include_restrictions`, `mukey_count`, `data_rows`, `unique_cokeys`, `spatial_result`, `validation_results`, recovery frames -> list including `duration_seconds`, `aoi_area_m2`, `validation_passed` | Used by `download_ssurgo_tabular` |

##### Processing and standardisation (`adapter-ssurgo-process.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `process_ssurgo_data` | Y | Main cleaning entry point: builds the horizon view, the component view and a combined infill-ready table, then validates and scores the result. Options are merged over defaults (all TRUE): `detect_unsuitable, advanced_cleaning, standardize_names, remove_invalid, calculate_derived, validate_logic, preserve_compatibility`. | `raw_data`, `processing_options = list()`, `validate_results = TRUE`, `max_depth = DEFAULT_MAX_DEPTH_CM`, `verbose` -> list `processed_data, horizon_data, component_data, processing_metadata, validation_results, quality_report` | Calls `process_ssurgo_horizons`, `process_ssurgo_components`, `prepare_ssurgo_for_infill`, `validate_data_quality`, `generate_processing_quality_report`; no callers in `R/` (vignettes, tests) |
| `process_ssurgo_horizons` | Y | Horizon pipeline in fixed order: standardize names, flag `unsuitable_horizon`, per-property `clean_property_data`, drop invalid horizons, add derived columns, compute stats. | `raw_data`, `detect_unsuitable`, `advanced_cleaning`, `standardize_names`, `remove_invalid`, `calculate_derived` (all TRUE), `max_depth`, `verbose` -> `list(processed_data, processing_stats)` | Calls `standardize_property_names`, `is_unsuitable`, `identify_soil_property_columns_working`, `clean_property_data`, `remove_invalid_horizons_working_compatible`, `calculate_derived_horizon_properties_working`, `calculate_property_completeness_working`; used by `process_ssurgo_data` |
| `process_ssurgo_components` | Y | Component pipeline: selects known component columns as distinct rows, standardizes names, drops invalid components, adds `is_major_component` and a taxonomy flag. | `raw_data`, `standardize_names = TRUE`, `remove_invalid = TRUE`, `verbose` -> `list(processed_data, processing_stats)`; empty frame with WARN if no known component column | Calls `standardize_property_names`, `remove_invalid_components_working`, `calculate_component_stats_working`; used by `process_ssurgo_data` |
| `prepare_ssurgo_for_infill` | N | Builds the combined `processed_data` from `raw_data`: flags unsuitable horizons, cleans each identified property, ensures essential columns, filters by depth and sorts by `cokey, hzdept_r`. The two prior-stage result arguments are unused. | `raw_data`, `horizon_processing`, `component_processing`, `options`, `verbose` -> data.frame | Calls `is_unsuitable`, `identify_soil_property_columns_working`, `clean_property_data`, `ensure_essential_columns_working`; used by `process_ssurgo_data` |
| `clean_ssurgo_property_data` | N | Deprecated shim: warns via `.Deprecated` and forwards to `clean_property_data` with `outlier_policy = "aggressive_iqr"`. | `df`, `property_name`, `validation_config`, `generate_report`, `verbose` -> as `clean_property_data` | Calls `clean_property_data`; tests only |
| `identify_soil_property_columns_working` | N | Returns the base names of `*_r` columns present that belong to a fixed 14-property list (texture, `dbovendry`, `dbthirdbar`, `ph1to1h2o`, `cec7`, `om`, `rfv`, `wthirdbar`, `wfifteenbar`, `awc`, `ksat`, `fragvol`). The chemistry set (`caco3, ec, ecec, gypsum, sar`) is not in it. | `df` -> character vector | Used by `process_ssurgo_horizons`, `prepare_ssurgo_for_infill`, `calculate_property_completeness_working` |
| `calculate_property_completeness_working` | N | Fraction of non-NA `_r` values per identified property. | `df` -> named list of fractions | Used by `process_ssurgo_horizons` |
| `remove_invalid_horizons_working_compatible` | N | Keeps rows with non-NA depths, `hzdept_r >= 0`, `hzdepb_r > hzdept_r`, `hzdepb_r <= max_depth`, `hzdept_r < max_depth` and a non-empty `cokey`. Horizons straddling `max_depth` are dropped, not truncated. | `df`, `max_depth = DEFAULT_MAX_DEPTH_CM`, `verbose` -> filtered data.frame | Used by `process_ssurgo_horizons` |
| `remove_invalid_components_working` | N | Drops components with missing/empty `cokey` or `comppct_r` outside 0-100 (NA kept). | `df`, `verbose` -> data.frame | Used by `process_ssurgo_components` |
| `calculate_component_stats_working` | N | Adds `is_major_component` (`comppct_r >= 15`) and, if `taxclname` exists, `has_taxonomic_classification`. | `df`, `verbose` -> data.frame | Used by `process_ssurgo_components` |
| `calculate_derived_horizon_properties_working` | N | Adds `hzthk_r` (if absent), `hz_midpoint` (always recomputed) and `awc_r = wthirdbar_r - wfifteenbar_r` (if absent). | `df`, `verbose` -> data.frame | Used by `process_ssurgo_horizons` |
| `ensure_essential_columns_working` | N | Creates `cokey` (`missing_<i>`) and `hzname` (`"Unknown"`) if absent and coerces depth columns to numeric. | `df` -> data.frame | Used by `prepare_ssurgo_for_infill` |
| `generate_processing_quality_report` | N | Weighted quality score from validation score (0.40), row retention (0.25), mean horizon completeness (0.25) and component retention (0.10), renormalized over available signals, with a grade (Excellent/Good/Acceptable/Needs Improvement/Poor/Unknown). | `original_data`, `processed_data`, `horizon_stats`, `component_stats`, `validation_results` -> list `overall_quality_score, quality_grade, data_retention_rate, processing_summary, horizon_processing, component_processing, validation_summary, compatible_with_infill` | Used by `process_ssurgo_data` |
| `compute_mukey_horizon_quantiles` | N | Reporting utility: per (mukey, top depth) 5/50/95 percentiles and 90% interval width of simulated property columns, plus a modal USDA texture class and probability when `soiltexture` is installed. | `hz_data` (needs `mukey, hzdept_r, hzdepb_r`; simulated columns such as `sand_total, clay_total, db, wr_3b, rfv, ph, cec, soc`; `simulation_number` for texture probability) -> data.frame; errors if no property columns exist | No callers in `R/` |

##### Infilling orchestration and per-property core (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `process_soil_properties_comprehensive` | Y | Property-infilling orchestrator: Phase 1 foundation properties, Phase 2 water retention (Saxton-Rawls then generic), Phase 3 all others; optional filtering; attaches a processing log. | `df`, `properties = NULL` (auto-detect), `max_depth`, `water_retention_method = c("saxton_rawls","generic")`, `remove_unsuitable = FALSE`, `remove_incomplete = FALSE`, `required_properties = NULL`, `verbose` -> `df` with attributes `processing_log, processing_time, properties_processed` | Calls `auto_detect_soil_properties`, `validate_properties_with_synonyms`, `ensure_infilling_columns`, `process_single_property`, `infill_water_retention_saxton_rawls_integrated`, `apply_data_filtering`, `generate_processing_summary`; used by `infill_ssurgo_data` |
| `infill_soil_property` | N | Six-strategy infill for one property; `"rfv"` dispatches to the RFV routine first. Cleans, recomputes `unsuitable_horizon` with `exclude_organic = TRUE`, fills NA cells only, then fills `_l/_h`. | `df`, `property_name`, `property_config = NULL`, `max_depth`, `verbose` -> `df` with infilled `<prop>_r/_l/_h`, `unsuitable_horizon`, `infill_method`, `property_data_complete` | Calls `ensure_infilling_columns`, `clean_property_data`, `default_property_config`, `process_property_group`, `cross_component_property_interpolation`, `related_property_estimation`, `process_property_group_fallback`, `infill_property_range_values`, `infill_rfv_property_integrated`; used by `process_single_property` |
| `process_single_property` | N | Wraps `infill_rfv_property_integrated` (rfv) or `infill_soil_property` and records before/after missing counts. | `df`, `property_name`, `max_depth`, `verbose` -> `list(data, log = list(property, initial_missing, final_missing, filled))` | Used by `process_soil_properties_comprehensive` |
| `auto_detect_soil_properties` | N | Lists which of `sandtotal, claytotal, silttotal, dbovendry, rfv, cec7, ph1to1h2o, om, wthirdbar, wfifteenbar` have `_r` columns (chemistry set not included). | `df` -> character vector | Used by `process_soil_properties_comprehensive` and GP fitting in `core-gp.R` |
| `ensure_infilling_columns` | N | Adds `infill_method = ""`, `cokey` (`comp_<compname>` or `missing_<i>`), `hzname = "Unknown"` if absent; coerces depths numeric. | `df`, `verbose = FALSE` -> data.frame | Used by `infill_soil_property`, `process_soil_properties_comprehensive`; a comment in acquire refers to it |
| `determine_grouping_column` | N | Picks the group key: `"cokey"`, else `"compname"`, else NULL. | `df` -> string or NULL | Used by `infill_soil_property` |
| `apply_data_filtering` | N | Optionally drops `unsuitable_horizon` rows and rows failing `complete.cases` on the required `<prop>_r` columns. | `df`, `remove_unsuitable`, `remove_incomplete`, `required_properties`, `all_properties`, `verbose` -> filtered data.frame | Used by `process_soil_properties_comprehensive` |
| `generate_processing_summary` | N | Logs an INFO summary of the per-property processing log. | `processing_log`, `df`, `start_time`, `end_time` -> log output only | Used by `process_soil_properties_comprehensive` |

##### Cleaning and parsing (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `clean_property_data` | Y | Single property-value cleaner: parses strings, converts types, nulls non-finite values; for `_r` only, optional rule check (counts violations), outlier flagging (flagged cells set NA) and always `apply_basic_range_limits`. `_l/_h` are only converted. | `df`, `property_name`, `outlier_policy = c("soil_aware","aggressive_iqr","none")`, `validation_config = NULL`, `generate_report = FALSE`, `verbose` -> `list(data)` or `list(data, report)` | Calls `advanced_string_parser_vectorized`, `vectorized_type_conversion`, `detect_statistical_outliers_soil_aware`, `apply_basic_range_limits`, `validate_numeric_ranges`, `detect_outliers`; used by `infill_soil_property`, `process_ssurgo_horizons`, `prepare_ssurgo_for_infill`, `clean_ssurgo_property_data` |
| `advanced_string_parser_vectorized` | N | Parses text values: ranges to mean, `<n` to 0.5n, `>n` to 1.5n, qualitative terms via a lookup, percent strings, plain numbers. | character vector -> `list(values, metadata = list(parsing_types, confidence_scores, success_rate))` | Calls `parse_single_string_advanced`; used by `clean_property_data` |
| `parse_single_string_advanced` | N | Parses one string with the rules above and returns value, type and confidence. | one string -> list of value, type, confidence | Used by `advanced_string_parser_vectorized` |
| `vectorized_type_conversion` | N | Converts factor/character/other to numeric (character: strips everything except digits, `.`, `-`). | vector -> numeric vector | Used by `clean_property_data` |
| `detect_statistical_outliers_soil_aware` | N | Flags outliers with property-aware rules (pH outside 2.5-11.5, texture outside 0-100, bulk density below a 0.3 floor (0.05 for organic rows) or above 3.5, otherwise IQR factor 5); "insufficient_data" below 10 values. | `values`, `df`, `property_name` -> list(outliers, method_used, statistics) | Used by `clean_property_data` |
| `apply_basic_range_limits` | N | Sets values outside hardcoded physical bounds to NA; ceilings for water retention, AWC, CEC and the bulk-density floor are relaxed for organic rows marked in `is_organic`. | `values`, `property_name`, `is_organic = NULL` -> numeric vector | Used by `clean_property_data` |

##### Property configuration and validation rules (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `default_property_config` | Y | Returns the default configuration for a property as a `soilSIM_property_config` object (type, units, typical range, fallback spread, related properties, options). | `property_name` -> classed list | Calls `.default_property_config_raw`, `new_soilSIM_property_config`; used by `infill_soil_property`, `infill_rfv_property_integrated` |
| `.default_property_config_raw` | N | Plain-list defaults by property type: texture, bulk_density, water_retention, rock_fragments, cec, ph, organic_matter, generic (incl. chemistry properties). | `property_name` -> list | Used by `default_property_config` |
| `create_custom_property_config` | Y | Builds a custom config; warns on an unknown type and validates the range. | `property_name`, `property_type = "generic"`, `units = "unknown"`, `typical_range = NULL`, `fallback_range = 5`, `related_properties = NULL`, `special_options = NULL` -> classed config | Calls `new_soilSIM_property_config`; no callers in `R/` |
| `validate_property_config` | N | Checks a config has `type`, `units`, positive numeric `fallback_range` and a well-formed `typical_range`. | `config`, `property_name` -> TRUE or `stop()` | No callers in `R/` |
| `rfv_range_category` | N | Classifies a rock-fragment value as none/low/moderate/high/very_high/extreme. | `rfv_value` -> string | No callers in `R/` |
| `apply_property_constraints` | N | Clamps values to the config `typical_range` then type-specific bounds. | `values`, `property_config` -> numeric | No callers in `R/` |
| `create_validation_config` | Y | Creates an empty pluggable validation-rule set. | none -> list(range_rules, relationship_rules, conditional_rules, custom_rules) | Extended by `add_range_rule`, `add_relationship_rule`; consumed by `apply_validation_rules` |
| `add_range_rule` | Y | Adds a min/max rule for one property. | `config`, `property`, `min_val`, `max_val`, `severity = "error"` -> config | No callers in `R/` |
| `add_relationship_rule` | Y | Stores a relationship rule (e.g. texture sum) across several properties; stored but never evaluated. | `config`, `properties`, `relationship_type`, `expected_sum = NULL`, `tolerance = 0.1` -> config | No callers in `R/` |
| `apply_validation_rules` | Y | Evaluates only range rules whose property matches; returns a logical violation flag per value. | `values`, `property_name`, `validation_config` -> `list(violations, rules_applied)` | No callers in `R/` |
| `summarize_unsuitable_horizons` | Y | Counts unsuitable horizons and lists their horizon-name types; errors if `unsuitable_horizon` is absent. | `df`, `hzname_col = "hzname"` -> `list(n_unsuitable, horizon_types)` | No callers in `R/` |

##### Range (`_l/_h`) infilling (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `infill_property_range_values` | N | Fills missing `_l/_h` where `_r` exists on suitable horizons, taking the first available estimate (horizon-learned, depth-learned, overall-learned, contextual, fallback); clamps to `typical_range` and enforces `_l <= _r <= _h`. | `df`, `property_name`, `property_config` -> `df` | Calls `learn_property_ranges`, `property_contextual_ranges`, `calculate_property_lower_bound`, `calculate_property_upper_bound`; used by `infill_soil_property`, `infill_rfv_property_integrated` |
| `learn_property_ranges` | Y | Learns median lower/upper spreads from complete rows by horizon name, depth zone (0-30, 30-100, 100-200 cm) and overall. Returns only a default spread when `_l/_h` columns are missing. | `df`, `property_name`, `property_config` -> named list of `lower_spread_median, upper_spread_median, sample_size` | Used by `infill_property_range_values` |
| `property_contextual_ranges` | Y | Hardcoded contextual spread tables by config type (texture, bulk density by A/B/C, water retention, rock-fragment bands, generic). `df` is unused. | `df`, `property_name`, `property_config` -> list | Used by `infill_property_range_values` |
| `calculate_property_lower_bound` | N | Per-row lower bound: `max(r - spread, typical_range[1] or 0)` using the first available spread source. | row values, learned ranges, contextual ranges, config -> numeric | Calls `get_contextual_spread`; used by `infill_property_range_values` |
| `calculate_property_upper_bound` | N | Per-row upper bound: `min(r + spread, typical_range[2])`. | as above -> numeric | Calls `get_contextual_spread`; used by `infill_property_range_values` |
| `get_contextual_spread` | N | Contextual spread for texture and bulk density (A/B/C first letter); otherwise the fallback range. | horizon name, config, contextual table -> numeric | Used by the two bound functions |

##### Recovery strategies 1-6 (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `infill_missing_property_data` | Y | Runs Strategies 1-3 on one group in order, each only while cells remain; recomputes a mismatched mask with a warning. | `group`, `property_name`, `problematic_mask`, `property_config` -> group with filled `_r` and `infill_method` | Calls `infill_property_by_horizon_name`, `depth_weighted_property_infill`, `within_component_property_interpolation`; used by `process_property_group` |
| `infill_property_by_horizon_name` | N | Strategy 1: fills from suitable horizons with a similar standardized name (similarity > 0.5), as a single value or similarity-weighted mean. | group, property, mask -> group | Calls `standardize_horizon_name`, `calculate_horizon_similarity`; used by `infill_missing_property_data` |
| `depth_weighted_property_infill` | N | Strategy 2: weights `1/(1+d)` over suitable horizons whose midpoint is within 20 cm. | group, property, mask -> group | Used by `infill_missing_property_data` |
| `within_component_property_interpolation` | N | Strategy 3: linear interpolation (`approx`, `rule = 2`) on bottom depth among suitable horizons; needs at least 2 valid values. | group, property, mask -> group | Used by `infill_missing_property_data` |
| `cross_component_property_interpolation` | N | Strategy 4 on the whole frame: weighted mean of suitable rows from other components within 15 cm midpoint; called on one material class at a time. | `df`, `r_col` -> `df` | Used by `infill_soil_property` |
| `related_property_estimation` | N | Strategy 5 on the whole frame: type-specific pedotransfer / relationship estimates (texture closure, water retention, CEC, pH, organic matter, bulk density), with organic-material branches (organic matter is never estimated for organic rows). Rock fragments and generic types pass through unchanged. | `df`, `property_name`, `property_config` -> `df` | Calls `is_organic_material`, `compute_saxton_rawls`, `estimate_organic_bulk_density`, `estimate_organic_water_retention`; used by `infill_soil_property` |
| `apply_group_fallback_mean` | N | Strategy 6: fills remaining suitable NAs with a thickness-weighted mean of the group (called on one material class at a time). | group, property, config -> group | Calls `calculate_depth_weighted_mean`; used by `process_property_group_fallback` |
| `calculate_depth_weighted_mean` | N | Thickness-weighted mean of suitable non-NA rows (plain mean if thickness invalid; NA if none). | `group`, `property_col` -> numeric | Used by `apply_group_fallback_mean` |
| `process_property_group` | N | Per-group wrapper for Strategies 1-3: ensures `unsuitable_horizon` (`exclude_organic = TRUE`), builds the mask (NA, suitable, `hzdepb_r <= max_depth`), calls `infill_missing_property_data` and sets `property_data_complete`. | `group`, `property_name`, `property_config`, `max_depth`, `verbose` -> group | Used by `infill_soil_property` |
| `process_property_group_fallback` | N | Per-group wrapper for Strategy 6. | group, property, config, max_depth -> group | Calls `apply_group_fallback_mean`; used by `infill_soil_property` |
| `standardize_horizon_name` | N | Upper-cases, trims, strips trailing digits and non-word characters (except `/`); NA becomes "". | string -> string | Used by `infill_property_by_horizon_name`, `calculate_horizon_similarity` |
| `calculate_horizon_similarity` | N | 1.0 if identical, 0 if either is empty, 0.8-1.0 when the first letter matches; the "related groups" 0.6 branch is unreachable in practice. | `hz1`, `hz2` -> numeric 0-1 | Used by `infill_property_by_horizon_name` |

##### Rock-fragment volume, water retention and organic estimates (`adapter-ssurgo-infill.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `infill_rfv_property_integrated` | N | RFV-specific infill: organic rows with NA rfv get 0.5 (l 0, h 3); other suitable in-depth rows go one by one through `impute_rfv_values`; then `_l/_h` completion. It re-spreads `_l/_h` of every suitable row, not only missing ones. | `df`, `max_depth`, `verbose` -> `df` with `rfv_l/_r/_h`, tags `rfv:related_organic_near_zero` / `rfv_specialized` | Calls `is_organic_material`, `is_unsuitable`, `impute_rfv_values`, `infill_property_range_values`; used by `infill_soil_property`, `process_single_property` |
| `impute_rfv_values` | Y | One-row RFV imputation: NA becomes a texture-informed default (0.5 or 2.0); exact 0 stays (0,0,0); `0 < r <= 0.01` becomes 0.1 (0.05, 0.5); otherwise clamp `r` to 0.1-85 and set `_l/_h` to +-30%. | `row` (data.frame or list) -> one-row data.frame | Used by `infill_rfv_property_integrated` |
| `infill_water_retention_saxton_rawls_integrated` | Y | Estimates `wthirdbar`/`wfifteenbar` (+ `_l/_h`) from sand, silt, clay, bulk density (and rfv/om) with Saxton-Rawls on suitable in-depth rows; leaves reported values alone unless `overwrite = TRUE`. | `df`, `max_depth`, `add_ranges = TRUE`, `overwrite = FALSE`, `verbose` -> `df` (unchanged if texture/db columns are missing) | Calls `compute_saxton_rawls`, `is_unsuitable`; used by `process_soil_properties_comprehensive` |
| `compute_saxton_rawls` | N | Scalar Saxton-Rawls field capacity / wilting point converted to volumetric percent with rock-fragment correction; `_l/_h` are +-15%. Inputs clamped (bulk density 0.6-2.5, rfv 0-95, om 0.1-50). | `sand_pct, clay_pct, silt_pct, bulk_density, rfv_pct = 0, om_pct = 2` -> list `field_capacity, wilting_point, *_l/_h, available_water_capacity` | Calls `.saxton_rawls_gravimetric`; used by `infill_water_retention_saxton_rawls_integrated`, `related_property_estimation`, `core-fusion.R` |
| `.saxton_rawls_gravimetric` | N | Shared Saxton-Rawls core returning saturation and gravimetric field capacity / wilting point; used by the scalar and raster paths. | `s, cl, omf` -> list(theta_s, fc_g, wp_g) | Used by `compute_saxton_rawls`, `saxton_rawls_raster` (core-fusion) |
| `estimate_organic_bulk_density` | N | Adams-style harmonic mass-fraction mix of organic (0.11) and mineral (1.45) particle densities. | `om_pct` -> bulk density (g/cm3, 3 dp) | Used by `related_property_estimation` |
| `estimate_organic_water_retention` | N | Organic water retention from bulk density (0.05-0.35 mapped fibric to sapric): 1/3 bar 85 to 60%, 15 bar 45 to 25%. Documented approximation. | `db`, `property_name` -> percent | Used by `related_property_estimation` |

##### WKT and geometry validation (`geometry.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_wkt_geometry` | N | Single WKT validation entry: string check, terra parse, validity, bbox and vertex count, approximate area in deg^2 (m^2 / 111000^2), complexity warnings, context check, bounds warning and min/max area checks (max is a warning or error per `max_action`). | `wkt_string`, `crs = "epsg:4326"`, `validation_context = "geographic"`, `area_limits = list(min = 0.0001, max = 100, max_action = "warn")`, `complexity_limits = list(max_vertices = 1000, max_parts = 100)`, `bounds_check`, `strict_mode = TRUE`, `return_geometry = FALSE` -> list `valid, errors, warnings, geometry_stats` (`bbox, area_deg2, area_value, area_units, geometry_type, n_vertices, complexity_validation`), optional `geometry` | Calls `validate_wkt_string`, `validate_geometry_validity`, `validate_geometry_complexity`, `validate_geographic_context`, `validate_projected_context`; used by `validate_download_inputs_ssurgo`, `validate_download_inputs_ssurgo_with_config` |
| `validate_wkt_string` | N | Syntax-level WKT checks: empty/non-character is an error, unrecognized keyword warns, unbalanced parentheses error, > 100000 characters warns. | `wkt_string` -> list `valid, errors, warnings` | Used by `validate_wkt_geometry` |
| `parse_wkt_geometry` | N | Parses WKT into a terra vector and returns geometry statistics (type, counts, bbox, CRS, validity, area). | `wkt_string`, `crs` -> list with geometry and stats | Standalone; no callers in `R/` |
| `validate_geometry_validity` | N | Checks `terra::is.valid`; invalid is an error in strict mode, otherwise a warning, and advises `terra::makeValid` when it would fix it. | `geom`, `strict_mode = TRUE` -> list `valid, errors, warnings` | Used by `validate_wkt_geometry` |
| `validate_geometry_area` | N | Compares geometry area (bbox degrees or m^2) against min/max limits with warn/error actions. | `geom`, `area_limits`, `context = "general"` -> validation list | Standalone; no callers in `R/` |
| `validate_geometry_complexity` | N | Checks vertex and part counts against limits and computes a complexity score; warnings only. | `geom`, `complexity_limits` -> list with `complexity_stats` | Calls `compute_complexity_score`; used by `validate_wkt_geometry` |
| `validate_coordinate_bounds` | N | Checks that geometry coordinates fall in a bounds box; violations are errors. | `geom`, `bounds_check`, `context = "general"` -> validation list | Standalone; no callers in `R/` |
| `default_diagnostics_config` | Y | Returns default geometry-validation parameter sets by context: geographic (0.0001-100 deg^2, 1000 vertices / 100 parts, +-180/+-90), projected (1 m^2 to 1e12 m^2, 10000/1000), custom (5000/500), else 1000/100 with no area or bounds. Despite the name it holds geometry-validation defaults. `crs` is unused. | `context`, `crs` -> list `area_limits, complexity_limits, bounds_check` | No callers in `R/` |
| `compute_complexity_score` | N | `(log10(vertices) + log10(parts))` times a geometry-type multiplier (POINT 1 up to GEOMETRYCOLLECTION 2.5), rounded to 2 dp. | `n_vertices`, `n_parts`, `geometry_type` -> numeric | Used by `validate_geometry_complexity` |
| `validate_geographic_context` | N | Warns for non-lon/lat geometry; in strict mode lon/lat out of range is an error; single-point bbox warns. | `geom`, `strict_mode = TRUE` -> validation list | Used by `validate_wkt_geometry` |
| `validate_projected_context` | N | Warns if the geometry is lon/lat or coordinate magnitudes exceed 1e8. | `geom`, `crs`, `strict_mode = TRUE` -> validation list | Used by `validate_wkt_geometry` |

##### Property-name validation and lookup (`property-names.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_properties` | N | Exact-match validation of requested names against `available_properties(property_lookup)`. | `properties`, `property_lookup = "ssurgo"`, `strict_mode = TRUE`, `max_invalid_pct = 50`, `performance_threshold = 10` -> list `valid, errors, warnings, property_stats` (`validation_method = "direct_match"`) | Calls `available_properties`; used by `core-gp.R`, `diagnostics.R` (with `"laboratory"`), `create_property_lookup` |
| `available_properties` | Y | Resolves a lookup spec to a character vector: a single string names a predefined source, a function is called, a vector is used as is, a data frame goes through `extract_properties_from_dataframe`; failures give a warning and `character(0)`. | `property_lookup` -> character vector | Calls `predefined_properties`, `extract_properties_from_dataframe`; used by `validate_properties` |
| `predefined_properties` | Y | Returns the property names of a named source: `"ssurgo"` (15 names from `build_ssurgo_property_lookup`), `"nrcs"`, `"laboratory"`, `"basic"`; unknown gives a warning and `character(0)`. | `source_name` -> character vector | Calls `build_ssurgo_property_lookup`; used by `available_properties`, `core-gp.R` |
| `extract_properties_from_dataframe` | N | Takes property names from the first present column of `property/Property/name/variable/column`, else the first column. | `df` -> character vector | Used by `available_properties` |
| `validate_properties_with_synonyms` | N | Validates names against the SSURGO synonym table (base, `_r/_l/_h`-stripped and alias spellings such as `clay`, `bulk_density`, `ph`, `fc`, `fragvol`); it validates only and does not translate names. `property_lookup` is ignored and `strict_mode` unused. | `properties`, `property_lookup = "ssurgo"`, `strict_mode = TRUE`, `max_invalid_pct = 50`, `performance_threshold = 10` -> list `valid, errors, warnings, property_stats` (incl. `synonym_matches`, `valid_property_names`, `invalid_property_names`) | Used by `validate_download_inputs_ssurgo`, `validate_download_inputs_ssurgo_with_config`, `process_soil_properties_comprehensive`, `core-montecarlo.R`, `statistics.R`, `create_property_lookup` |
| `default_property_synonyms` | Y | Returns default synonym lists: `"ssurgo"` gives the 7 core entries (`claytotal_r, sandtotal_r, silttotal_r, dbovendry_r, ph1to1h2o_r, om_r, cec7_r`); `"nrcs"` and `"laboratory"` small hardcoded lists; else `list()`. | `property_lookup` -> named list | No callers in `R/` |
| `create_property_lookup` | N | Builds a classed `property_lookup` object bundling properties, synonyms, metadata and `get_properties()` / `validate()` closures. | `properties`, `synonyms = NULL`, `metadata = NULL` -> list of class `property_lookup` | Calls `validate_properties`, `validate_properties_with_synonyms`; standalone |

#### Design notes and gotchas
- **Real values are never replaced.** Every strategy targets only NA cells (after `clean_property_data` may null impossible or outlier values); Saxton-Rawls overwrites only with `overwrite = TRUE`. Exception: `impute_rfv_values` rewrites `_l/_h` for every suitable in-depth row (and floors/clamps `_r` for values <= 0.01 and > 85).
- **Organic-horizon handling.** `classify_horizon_material()` (exported, `R/utils.R`) returns `"organic"`, `"mineral"` or `"restrictive"` (restrictive beats organic); organic means an O designation (hzname/`desgnmaster`, including numeric prefixes such as `2Oe`) or `om_r >= ORGANIC_MATERIAL_OM_THRESHOLD` (20). `is_organic_material()` is the internal logical shortcut. `is_unsuitable(exclude_organic = FALSE)` (default) flags O horizons unsuitable, and this default is used at download/processing time (`add_restriction_indicators_working`, `process_ssurgo_horizons`, `prepare_ssurgo_for_infill`), so `unsuitable_horizon` there marks organic layers. The infill layer (`infill_soil_property`, `process_property_group*`, `infill_rfv_property_integrated`, `infill_water_retention_saxton_rawls_integrated`) recomputes the flag with `exclude_organic = TRUE`, treating organic material as real soil to be infilled; after infilling the flag no longer marks organic rows (it still marks R/Cr/Cd, fragipan `x` and cemented layers and, in strict mode, `^C$`, `^C[0-9]`, BC/CB/2C/3C/4C and `hzdept_r > 250`).
- **Organic estimates** (documented approximations pending lab data): bulk density by Adams-style mixing (`estimate_organic_bulk_density`, `_l/_h` = +-20%, floor 0.05); water retention from bulk density (85 to 60% at 1/3 bar, 45 to 25% at 15 bar); CEC `pmin(350, pmax(80, om*2))` (150 if om is missing); pH 5.5 with `_l = 3.5`, `_h = 7.5`; rfv 0.5 (0-3); texture is left NA for organic rows (never invented). Range clamps in `apply_basic_range_limits` and outlier limits are relaxed for organic rows (bulk density floor 0.05; ceilings for 1/3 bar 90, 15 bar 70, AWC 0.7, CEC 400). Horizons borrow only from their own material class, organic rows are excluded from Saxton-Rawls, reported `_l/_h` are kept, and an organic row with no `om_r` and no organic donor stays NA.
- **Rock-fragment volume (rfv).** `rfv` is a default download property (`chf.fragvol_l/r/h AS rfv_l/r/h`). Because the chfrags LEFT JOIN fans out one row per fragment record, `aggregate_rock_fragment_volume_working` sums every record (identified by `chfragskey`, with or without a fragment size) into one total per horizon, capped at 95; a chorizon with no chfrags rows aggregates to exactly 0/0/0 (genuine zero fragments). `impute_rfv_values` passes exact 0 through as (0,0,0), floors only `0 < r <= 0.01` to 0.1, and otherwise applies a +-30% band. `infill_rfv_property_integrated` relies on an existing `unsuitable_horizon` column, so an rfv-only call on freshly downloaded data still sees organic rows as unsuitable; in the orchestrator rfv is processed in Phase 1 after earlier properties have recomputed the flag.
- **Water retention.** `wthirdbar`/`wfifteenbar` go through Saxton-Rawls (`compute_saxton_rawls`, inputs clamped, `_l/_h` +-15% via `SAXTON_RAWLS_RANGE_FRAC`) when sand, silt, clay and bulk density exist; remaining gaps fall to the generic hierarchy, where `related_property_estimation` supplies the organic PTF, Saxton-Rawls for mineral rows, or a crude clay-linear last resort.
- **Strategy scope.** Strategies 1-3 and 6 run per group (`cokey`, else `compname`, else whole frame); Strategies 4 and 5 run on the whole frame (Strategy 4 uses other components within 15 cm). `max_depth` (default 250) gates only which rows are infilled; deeper rows can still be sources. `remove_invalid_horizons_working_compatible` drops (does not truncate) horizons whose bottom exceeds `max_depth`.
- **Strategy 1 similarity** compares only the first letter, so any horizon sharing the master letter (similarity > 0.5) is a source; the 0.6 related-group branch of `calculate_horizon_similarity` cannot trigger.
- **`process_ssurgo_data` max_depth.** `max_depth` applies to `horizon_data`; the combined `processed_data` is filtered by `prepare_ssurgo_for_infill` at `DEFAULT_MAX_DEPTH_CM` (250) because `options` never carries `max_depth`. Validation runs when `validate_results` or `processing_options$validate_logic` is TRUE (default), so `validate_results = FALSE` alone does not skip it. The per-property cleaning list excludes `caco3, ec, ecec, gypsum, sar` (they are cleaned later inside `infill_soil_property`).
- **Property names are matched exactly in the SQL builder** (`execute_ssurgo_query_working` against `build_ssurgo_property_lookup()$Property`) even though `validate_properties_with_synonyms` accepts synonyms; unknown names are silently ignored in the query. Hence `fetch_ssurgo_data()` called with its default short names requests only `rfv`; always pass base names such as `sandtotal`, `claytotal`, `dbovendry`.
- **AOI is a bounding box.** `process_aoi_and_get_mukeys_working` replaces the polygon with its EPSG:5070 bbox, so mukeys and `aoi_area_m2` refer to the bbox. `validate_wkt_geometry` uses a crude m^2 to deg^2 conversion (divide by 111000^2); an invalid geometry in strict mode returns early without `geometry_stats`.
- **Component recovery** is always on: components with no chorizon rows (dropped by the INNER JOIN) get synthesized profiles from same-named siblings, tagged `component_synthesized = TRUE`, `infill_method = "component_aoi_average"`, `chkey = "synth_*"`; `chkey` becomes character whenever any component is recovered.
- **Cache.** `.rds` in `cache_dir`, key from digests of WKT + sorted properties + restrictions flag; 30-day age limit is hardcoded (not exposed by `download_ssurgo_tabular`); independent of `mukey_raster`. A cache hit returns empty `components_missing_horizons`/`components_recovered` frames and the smaller metadata list written by `cache_ssurgo_data`. The `mu` SpatRaster is saved into the RDS, and terra rasters are pointer objects that may not survive `saveRDS`.
- **Side effects.** Network only in `soilDB::mukey.wcs` and `soilDB::SDA_query` (acquire file); disk only for the cache; `set_verbose_logging()` temporarily changes `options(soil_workflow_log_config)` (restored with `on.exit`). No RNG, no `set.seed`, no parallelism anywhere in this area.
- **Zero-row queries.** If the query returns no rows the pipeline continues on an empty frame; restriction indicators are skipped when there are no rows.
- **Unused or standalone helpers.** `validate_property_config`, `rfv_range_category`, `apply_property_constraints`, the validation-rule builders (`create_validation_config`, `add_range_rule`, `add_relationship_rule`, `apply_validation_rules`), `summarize_unsuitable_horizons`, `default_property_synonyms`, `create_property_lookup`, `parse_wkt_geometry`, `validate_geometry_area`, `validate_coordinate_bounds` and `default_diagnostics_config` have no in-package callers. `add_relationship_rule` rules are stored but never evaluated, and `apply_validation_rules` reports `rules_applied` as the count of all range rules.
- **Deprecated shim:** `clean_ssurgo_property_data` warns and forwards to `clean_property_data` with `outlier_policy = "aggressive_iqr"`.
- **Unsuitable rows are excluded twice:** rows with `unsuitable_horizon = TRUE` are neither infilled nor used as infill sources.

#### Configuration and options read
- `getOption("ssurgo.verbose", FALSE)`: default of `verbose` in `download_ssurgo_tabular`, `process_ssurgo_data`, `process_soil_properties_comprehensive`, `infill_soil_property`.
- `options(soil_workflow_log_config)` is set temporarily through `set_verbose_logging()` and restored (`download_ssurgo_tabular`, `process_ssurgo_data`, `process_soil_properties_comprehensive`).
- `validate_download_inputs_ssurgo_with_config` reads `strict_geometry` (fallback TRUE), `max_area_deg2` (fallback 100) and `generate_plots` from `load_configuration(config_file)` or `default_config("validation")`; the first two are not in the default validation config, so the fallbacks normally apply.
- `process_ssurgo_data` merges `processing_options` over its defaults with `merge_configurations()`.
- Constants from `R/constants.R`: `DEFAULT_MAX_DEPTH_CM` (250), `SAXTON_RAWLS_RANGE_FRAC` (0.15), `ORGANIC_MATERIAL_OM_THRESHOLD` (20), `ORGANIC_BULK_DENSITY_FLOOR` (0.05), `ORGANIC_MATTER_PARTICLE_BD` (0.11), `MINERAL_SOIL_PARTICLE_BD` (1.45), `ORGANIC_BD_RANGE_FRAC` (0.2), `ORGANIC_WTHIRDBAR_CEILING` (90), `ORGANIC_WFIFTEENBAR_CEILING` (70), `ORGANIC_AWC_CEILING` (0.7), `ORGANIC_CEC_CEILING` (400).
- Per-call defaults that change results: `max_age_days = 30`, `include_restrictions = TRUE`, `outlier_policy = "soil_aware"`, `water_retention_method = "saxton_rawls"`, `overwrite = FALSE`, geometry `strict_mode = TRUE` and area limits 0.0001-100 deg^2.
- Env vars: none.

#### Handoff contracts
- **Into `download_ssurgo_tabular`:** `aoi_wkt` (character WKT in EPSG:4326, area up to 100 deg^2 by default), `properties` as exact base names from `build_ssurgo_property_lookup()$Property`, optional `mukey_raster` (`terra::SpatRaster` of mukeys for the same AOI) and `cache_dir`.
- **Out of `download_ssurgo_tabular`:** list with `ssurgo_data` (horizon-grain data.frame: `mukey, cokey, compname, comppct_l/r/h, chkey, hzname, hzdept_l/r/h, hzdepb_l/r/h, hzthk_l/r/h`, the requested `<prop>_l/_r/_h`, restriction/texture columns and indicator columns, `unsuitable_horizon`, `infill_method`, `component_synthesized`), `mu`, `metadata`, `validation_results`, `cache_info`, `components_missing_horizons`, `components_recovered`.
- **Into `process_ssurgo_data`:** the `ssurgo_data` frame (needs `cokey, hzname, hzdept_r, hzdepb_r` and property `_r` columns). **Out:** `processed_data` (depth-filtered at 250 cm, sorted by `cokey, hzdept_r`, with `unsuitable_horizon` flagged at `exclude_organic = FALSE`), `horizon_data`, `component_data`, `processing_metadata`, `validation_results`, `quality_report`.
- **Into `process_soil_properties_comprehensive`:** a horizon data frame with `cokey` (or `compname`), `hzname`, `hzdept_r`, `hzdepb_r` and `<prop>_r` (plus `_l/_h`) columns; `properties = NULL` auto-detects from `_r` columns (10-property list, chemistry excluded). **Out:** the same frame with NA cells filled, `<prop>_l/_r/_h` triplets completed, `unsuitable_horizon` recomputed with `exclude_organic = TRUE`, `infill_method` audit strings, `property_data_complete`, and attributes `processing_log`, `processing_time`, `properties_processed`. This is what the Monte Carlo and GP core consume.
- **Validators:** `validate_wkt_geometry` and `validate_properties_with_synonyms` return lists with `valid`, `errors`, `warnings` (plus `geometry_stats` / `property_stats`) and never throw for ordinary bad input.
- **Reused by other areas:** `compute_saxton_rawls` and `.saxton_rawls_gravimetric` (raster fusion path in `core-fusion.R`), `auto_detect_soil_properties` (GP fitting), `validate_properties` (GP and diagnostics).

#### Use cases served
- Download SSURGO tabular data for an AOI with rock fragments, restrictions and component recovery (`download_ssurgo_tabular`, `fetch_ssurgo_data`, both internal) - vignette `data-acquisition-processing.Rmd`, `getting-started-monte-carlo.Rmd`.
- Clean and standardize a raw SSURGO table and get a quality report (`process_ssurgo_data`, `process_ssurgo_horizons`, `process_ssurgo_components`) - `data-acquisition-processing.Rmd`.
- Clean a single property column with soil-aware outlier handling (`clean_property_data`, `default_property_config`, `create_custom_property_config`) - `data-acquisition-processing.Rmd`.
- Fill all gaps in a multi-property horizon table with an auditable six-strategy hierarchy (`process_soil_properties_comprehensive`, `infill_missing_property_data`, `learn_property_ranges`, `property_contextual_ranges`) - `data-acquisition-processing.Rmd`, `getting-started-monte-carlo.Rmd`.
- Estimate water retention from texture and bulk density and impute rock-fragment volume (`infill_water_retention_saxton_rawls_integrated`, `impute_rfv_values`) - `data-acquisition-processing.Rmd`.
- Handle organic (O) horizons as real material during infilling (through `is_unsuitable(exclude_organic = TRUE)` and the organic pedotransfer estimates) and inspect which horizons are unsuitable (`summarize_unsuitable_horizons`).
- Validate an AOI polygon and property names before a download (`validate_wkt_geometry`, `validate_properties_with_synonyms`, `available_properties`, `predefined_properties`, `default_property_synonyms`, `default_diagnostics_config`).
- Cache downloads to disk and re-use them (`cache_dir` argument of `download_ssurgo_tabular`).


### 4.2 SSURGO simulation adapter, SOLUS100 adapter, raster cache, and raster-native distribution fitting
**Files:** `R/adapter-ssurgo-simulate.R`, `R/adapter-solus.R`, `R/cache.R`, `R/core-distributions-raster.R`. **Layer:** adapter (SSURGO, SOLUS100) plus support (cache) plus core (raster-native fitting). **Exported:** 23 of 49 functions (plus 2 exported constants, `CACHE_TTL_SECONDS` and `SSURGO_SIM_PROPERTY_COLUMNS`, and 1 internal constant, `SOLUS_RESTRICTION_CENSOR_CM`).

#### Purpose and role in the package
This area supplies the two data-source sides of the raster fusion pipeline and the plumbing they share. The SSURGO adapter turns a `terra::SpatVector` area of interest (AOI) into a categorical map-unit-key (mukey) raster, Monte Carlo-simulates correlated soil properties for every component of every map unit (by calling the generic core simulators), aggregates them to one or more depth windows, and rasterizes per-mukey percentiles (the "prior", 5 percentiles P05..P95). The SOLUS100 adapter fetches the SOLUS100 prediction and 95% prediction-interval rasters and reduces them to a depth-window average (the "likelihood", 3 percentiles P025, P50, P975). Both adapters return the same "percentile list" shape, `list(values = <named list of single-layer SpatRaster>, probs = <numeric>)`, so downstream fusion is source-agnostic. The disk cache (`cache.R`) stores network results (mukey grid, SSURGO tabular download, percentile lists, whole fusion results) as RDS files with a 30-day TTL, and provides wrap/unwrap and shape-validation helpers because `terra` objects do not survive `saveRDS()` as-is. `core-distributions-raster.R` provides the raster-native distribution fits (Normal, Beta method-of-moments and Newton-Raphson MLE, metalog linear solve): they are pure `terra` arithmetic or vectorized base-R math, never a per-cell optimizer, so a whole raster is fitted at once. Statistical idea: SSURGO percentiles come from an empirical simulated distribution per map unit, SOLUS percentiles come from a model prediction plus interval, and the two are later combined per pixel as prior x likelihood (that step lives in the core fusion area, not here). Consumers of this area are `run_fusion()`, `run_fusion_group()`, `run_fusion_multiproperty()`, `fuse_property_adaptive()`, `fuse_adaptive()` and the per-pixel bridge (`remarginalize_ensemble_to_posterior()`, `remarginalize_awc()`).

#### Data flow
```
aoi_vect (SpatVector, projected e.g. EPSG:5070)
  |
  |-- SSURGO side ---------------------------------------------------------------
  |   fetch_ssurgo_mukey_raster(aoi)            -> mukey raster (factor, layer "mukey")
  |       cache_get/cache_set kind "mukey_grid" (key: mukey_grid_cache_key)
  |       soilDB::mukey.wcs(db = "gssurgo")  [network, cache miss only]
  |   simulate_ssurgo_mapunit_draws(aoi, top, bottom, n_mc, requested_properties, depth_windows, seed)
  |       ssurgo_tabular_cache_key -> cache_get/cache_set kind "ssurgo_tabular"
  |       download_ssurgo_tabular -> infill_ssurgo_data -> classify_genhz
  |       -> attach_osd_boundary_distinctness -> simulate_component_composition
  |       -> build_kssl_fallback_matrix + simulate_cokey_generalized (per cokey)
  |       -> maybe_adjust_soil_data_depth_trend (-> adjust_one_cokey_depth_trend per cokey)
  |       -> aggregate_depth_window_by_replicate (one per window)
  |       => draws data.frame [mukey, cokey, simulation_number, <sim cols>, top, bottom]
  |          (or named list "top-bottom" of them when depth_windows given)
  |   percentiles_from_draws(mukey_raster, draws, property_id, probs)
  |       property_to_sim_column -> quantile per mukey -> rasterize_mukey_percentiles
  |       => list(values = list(P05,P25,P50,P75,P95), probs)
  |   lookup_mukey_draws / lookup_mukey_texture_draws  => raw per-mukey draws (raw-draws fusion)
  |   extract_mukey_joint_ensemble(aoi, depth_windows)
  |       => list(by_mukey, properties, depth_windows, window_names, mukey_raster)
  |   fetch_ssurgo_percentiles = fetch_ssurgo_mukey_raster + simulate_ssurgo_mapunit_draws
  |                              + percentiles_from_draws (one-call prior)
  |
  |-- SOLUS100 side -------------------------------------------------------------
  |   solus_depth_window_weights(top, bottom) -> named weights over 0,5,15,30,60,100,150
  |   fetch_solus_low_pred_high(aoi, var, top, bottom)     [3 x soilDB::fetchSOLUS]
  |       => list(pred, low, high)   (weighted sum over slices, terra::app)
  |   fetch_solus_percentiles(...)  => list(values = list(P025, P50, P975), probs = c(.025,.5,.975))
  |   fetch_solus_low_pred_high_multiproperty / fetch_solus_percentiles_multiproperty  [1 x fetchSOLUS]
  |   fetch_solus_site_level -> fetch_solus_restriction_depth => raster (cm, Inf = no restriction)
  |
  |-- Cache helpers (used by execute_fusion_run in orchestrate-fusion.R) ------
  |   build_cache_key -> cache_get_valid_percentiles
  |   cache_set(key, kind, wrap_percentile_list(x))
  |
  '-- Raster-native fits (called from core-fusion.R fuse_closed_form, fuse_metalog_adapter,
      align_percentile_probs): fit_normal_raster, fit_beta_mle_newton_raster (seeded by
      fit_beta_mom_raster, raster_digamma, raster_trigamma), fit_metalog_linear_raster,
      check_metalog_feasibility_raster, quantile_linear_cdf_raster, quantile_*_raster
```

#### Function reference

##### SSURGO entry points and simulation

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fetch_ssurgo_mukey_raster` | Y | Returns a categorical raster of gSSURGO map-unit keys for the AOI. Reads the disk cache first (unwrapped, an unwrap failure falls through to a re-fetch); on a miss makes exactly one network call, names the layer `"mukey"`, makes it a factor, caches it. | `aoi_vect` -> factor `SpatRaster` named `"mukey"`, or `NULL` if `mukey.wcs()` returns nothing | Calls `mukey_grid_cache_key`, `cache_get`, `cache_set`, `soilDB::mukey.wcs`. Used by `fetch_ssurgo_percentiles`, `extract_mukey_joint_ensemble`, `run_fusion`, `run_fusion_group`, `run_fusion_multiproperty` |
| `simulate_ssurgo_mapunit_draws` | Y | Full SSURGO percentile-prior simulation for one AOI: cached tabular download, infill, genhz, OSD boundary distinctness, component composition, per-cokey correlated simulation, depth-trend adjustment, then thickness-weighted aggregation to one window or a list of windows. Organic horizons are kept at true depth. | `aoi_vect, top_depth, bottom_depth, n_mc = 1000, parallel = FALSE, n_cores = NULL, config = NULL, mukey_raster = NULL, depth_windows = NULL, requested_properties = NULL, seed = NULL` -> draws data frame, named list of data frames (`"top-bottom"`), or `NULL` | Calls `normalize_requested_properties`, `ssurgo_tabular_cache_key`, `cache_get`, `cache_set`, `infill_ssurgo_data`, `maybe_adjust_soil_data_depth_trend`, `aggregate_depth_window_by_replicate`, plus core simulators. Used by `fetch_ssurgo_percentiles`, `extract_mukey_joint_ensemble`, `run_fusion`, `run_fusion_group`, `run_fusion_multiproperty` |
| `fetch_ssurgo_percentiles` | Y | One-call SSURGO "prior": fetches the mukey raster, simulates only the requested property, and rasterizes per-mukey percentiles. Does no caching of its own. | `aoi_vect, property_id, top_depth, bottom_depth, probs = c(.05,.25,.5,.75,.95), n_mc = 1000, parallel, n_cores, requested_properties = NULL (means just property_id), seed` -> percentile list or `NULL` | Calls `fetch_ssurgo_mukey_raster`, `simulate_ssurgo_mapunit_draws`, `percentiles_from_draws`. No in-package callers (used directly by users, vignette `raster-fusion-ssurgo-solus.Rmd`) |
| `extract_mukey_joint_ensemble` | N | Runs the SSURGO simulation once over several depth windows and returns, per mukey, the retained bag of joint realizations as row-aligned matrices (one per window), keeping cross-property and cross-depth structure. Replicates are aligned on `cokey::simulation_number`; a replicate missing from any window is dropped for that mukey. | `aoi_vect, depth_windows` (list of `c(top,bottom)`, bottom > top, else `stop()`), `n_mc, parallel, n_cores, config, mukey_raster, draws_by_window, properties = SSURGO_SIM_PROPERTY_COLUMNS, requested_properties, seed` -> `list(by_mukey, properties, depth_windows, window_names, mukey_raster)` or `NULL` | Calls `fetch_ssurgo_mukey_raster`, `simulate_ssurgo_mapunit_draws`. Consumed by `remarginalize_ensemble_to_posterior`, `remarginalize_awc` (no other direct callers) |
| `SSURGO_SIM_PROPERTY_COLUMNS` | Y | Exported constant: the 15 simulated column names the pipeline depth-trend-adjusts and aggregates. Value: `db, wr_3b, wr_15b, rfv, ph, cec, soc, sand_total, silt_total, clay_total, caco3, ec, ecec, gypsum, sar`. | Character vector, length 15 | Used by `simulate_ssurgo_mapunit_draws` (column selection) and as default `properties` of `extract_mukey_joint_ensemble` |

##### SSURGO helpers

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `infill_ssurgo_data` | N | Thin wrapper that infills whichever of the fixed standard property set (sandtotal, claytotal, silttotal, dbovendry, om, rfv, wthirdbar, wfifteenbar, ph1to1h2o, cec7, caco3, ec, ecec, gypsum, sar) has a `<stem>_r` column, silently (`verbose = FALSE`). | `df` (horizon table), `water_retention_method = c("saxton_rawls","generic")` -> `df` infilled | Calls `process_soil_properties_comprehensive`. Used by `simulate_ssurgo_mapunit_draws` |
| `adjust_one_cokey_depth_trend` | N | Per-cokey unit of work: if the cokey has fewer than `min_depths` distinct non-NA `hzdept_r` it returns the data unchanged, else applies the local GP depth-trend adjustment. | `cokey_data, properties, min_depths, config = NULL` -> adjusted data frame | Calls `apply_local_gp_adjustments`. Used by `maybe_adjust_soil_data_depth_trend` (sequential, parallel and fallback paths) |
| `maybe_adjust_soil_data_depth_trend` | N | Applies the per-cokey depth-trend / vertical-correlation adjustment to the simulated long-format data. Skips with a warning if `GPfit` is not installed; sequential by default, optionally parallel over cokeys. The dominant cost of the simulation. | `sim_long, properties, min_depths = 2, parallel = FALSE, n_cores = NULL, config = NULL, seed = NULL` -> `sim_long` adjusted | Calls `adjust_one_cokey_depth_trend`, `run_parallel_lapply`. Used by `simulate_ssurgo_mapunit_draws` |
| `aggregate_depth_window_by_replicate` | N | Collapses per-horizon simulated rows to one row per replicate for a depth window, using overlap-thickness weights (`weighted.mean`, `na.rm = TRUE`) and depths measured from the true ground surface. Non-overlapping horizons are dropped. | `sim_long, top_depth, bottom_depth, property_cols, replicate_cols = c("mukey","cokey","simulation_number")` -> data frame with `top`, `bottom` set to the window (zero-row slice if nothing overlaps) | Used by `simulate_ssurgo_mapunit_draws` (once per window) |
| `property_to_sim_column` | Y | Fixed lookup from a caller-facing id, SSURGO stem or SOLUS variable name to the short-code column of `simulate_cokey_generalized()` output (e.g. `clay`, `claytotal` -> `clay_total`; `om` -> `soc`; `wthirdbar` -> `wr_3b`; `fragvol` -> `rfv`). `stop()`s on an unknown id. | `property_id` (scalar) -> one column name | Used by `normalize_requested_properties`, `percentiles_from_draws`, `lookup_mukey_draws` |
| `normalize_requested_properties` | N | Resolves a mixed-vocabulary property vector to the canonical 14-name `param_order` subset (`db, wr_3b, wr_15b, ilr1, ilr2, rfv, ph, cec, soc, caco3, ec, ecec, gypsum, sar`), de-duplicated and in that order. Any texture member pulls in both `ilr1` and `ilr2`. `NULL` in gives `NULL` out (simulate everything). Idempotent. | `requested_properties` -> character vector or `NULL` | Calls `property_to_sim_column`. Used by `simulate_ssurgo_mapunit_draws`, `simulate_cokey_generalized` |
| `rasterize_mukey_percentiles` | N | Left-joins per-mukey percentile columns onto the categorical table of the mukey raster (factor-id column stays first) and catalyzes it into one numeric raster per percentile. | `mukey_raster, percentile_by_mukey` (data frame `mukey, P05, ...`) -> named list of single-layer `SpatRaster` | Used by `percentiles_from_draws` |
| `percentiles_from_draws` | N | Quantile-and-rasterize half of `fetch_ssurgo_percentiles`: per mukey `stats::quantile` of one simulated column, names `sprintf("P%02d", round(probs*100))`. Lets one shared simulation feed many properties. | `mukey_raster, draws, property_id, probs = c(.05,.25,.5,.75,.95)` -> `list(values, probs)` or `NULL` if the column is absent | Calls `property_to_sim_column`, `rasterize_mukey_percentiles`. Used by `fetch_ssurgo_percentiles`, `build_ssurgo_prior_source` |
| `lookup_mukey_draws` | N | Raw-draws analogue of `percentiles_from_draws`: for each mukey, the vector of finite simulated values of one property across all cokeys and replicates. | `draws, property_id` -> named list keyed by character mukey, or `NULL` | Calls `property_to_sim_column`. Used by `build_ssurgo_prior_source` |
| `lookup_mukey_texture_draws` | N | Per mukey, an n x 3 matrix (`clay_total, sand_total, silt_total`) of row-aligned complete triplets, preserving the real cross-fraction correlation. | `draws` -> named list of matrices keyed by mukey, or `NULL` if a column is missing or no complete row | Used by `stage1_fuse_texture_group_from_fetched` |

##### SOLUS100 adapter

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `closest_solus_depth_slice` | Y | Snaps a depth window to the native SOLUS slice nearest its midpoint. Public API for single-slice callers; the fusion pipeline itself uses trapezoidal weights instead. | `top_depth, bottom_depth, available_slices = c(0,5,15,30,60,100,150)` -> one numeric slice depth | No in-package callers |
| `solus_depth_window_weights` | Y | Weights so that `sum(w * slice_values)` approximates the depth-average of a piecewise-linear profile over the window (trapezoidal integration, constant extrapolation outside 0-150 cm). Windows entirely outside the span use the nearest slice. `stop()`s on non-finite or `bottom <= top`. Pure, no network. | `top_depth, bottom_depth, available_slices` -> named numeric vector (names = depths), sums to 1 | Used by `fetch_solus_low_pred_high`, `fetch_solus_low_pred_high_multiproperty` |
| `fetch_solus_low_pred_high` | Y | Fetches the needed native slices for one variable via three `soilDB::fetchSOLUS()` calls (prediction, 95% low, 95% high) and reduces each to a weighted-sum depth-average raster. A failed call or missing layers gives a warning and `NULL` for that output type. | `aoi_vect, solus_variable, top_depth, bottom_depth` -> `list(pred, low, high)` (each SpatRaster or `NULL`) | Calls `solus_depth_window_weights`, `soilDB::fetchSOLUS`, `terra::app`. Used by `fetch_solus_percentiles` |
| `fetch_solus_percentiles` | Y | Packages the low/pred/high rasters as a percentile list; `NULL` if any of the three is missing. | `aoi_vect, solus_variable, top_depth, bottom_depth` -> `list(values = list(P025, P50, P975), probs = c(.025,.5,.975))` or `NULL` | Calls `fetch_solus_low_pred_high`. Used by `build_solus_likelihood_source` |
| `fetch_solus_low_pred_high_multiproperty` | N | Batched version: one `fetchSOLUS()` call with vector `variables` and all three output types. A whole-call error returns empty entries for every variable (callers fall back to the scalar path); a missing piece gives `NULL` plus a warning for just that piece. | `aoi_vect, solus_variables, top_depth, bottom_depth` -> named list per variable of `list(pred, low, high)` | Calls `solus_depth_window_weights`. Used by `fetch_solus_percentiles_multiproperty` |
| `fetch_solus_percentiles_multiproperty` | Y | Per-variable percentile lists from the batched fetch (`NULL` per variable if any of low/pred/high is missing). | `aoi_vect, solus_variables, top_depth, bottom_depth` -> named list of percentile lists or `NULL` | Calls `fetch_solus_low_pred_high_multiproperty`. Used by `build_solus_likelihood_source` (once per depth window) |
| `fetch_solus_site_level` | N | Fetches a depth-independent SOLUS variable (`anylithicdpt`, `resdept`) with `depth_slices = "all"`; layer name `<variable>_all_cm_<p\|l\|h>`; no depth weighting. Errors give a warning and all-`NULL`. | `aoi_vect, variable, output_types = all three` -> `list(pred, low, high)` | Calls `soilDB::fetchSOLUS`. Used by `fetch_solus_restriction_depth` |
| `SOLUS_RESTRICTION_CENSOR_CM` | N | Internal constant, `201`: SOLUS100 restriction/bedrock depths are right-censored at 201 cm, so predictions at or above it mean "no restriction detected". | numeric scalar | Used by `fetch_solus_restriction_depth` |
| `fetch_solus_restriction_depth` | N | Prediction-only site-level fetch, recoding cells `>= 201` cm to `Inf` (never truncates a censored cell). Default `anylithicdpt` is hard-bedrock-specific; `resdept` is any restriction kind. Intended input for the `restriction_depth` argument of `remarginalize_awc()`. | `aoi_vect, variable = "anylithicdpt"` -> single-layer raster (cm) or `NULL` | Calls `fetch_solus_site_level`. No in-package callers (used by users, vignette `raster-fusion-perpixel-awc.Rmd`) |

##### Disk cache

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `CACHE_TTL_SECONDS` | Y | Exported constant: default cache lifetime, `30 * 24 * 3600` seconds (30 days). | numeric scalar | Default `ttl_seconds` of `cache_get`, `cache_get_valid_percentiles` |
| `raster_cache_dir` | N | Returns the cache directory, `tools::R_user_dir("soilSIM", "cache")`. | none -> path string | Used by `cache_get`, `cache_set` |
| `build_cache_key` | Y | Builds a filesystem-safe key `raster_<CACHE_SCHEMA_VERSION>_<12-char digest of AOI WKT>_<id>_<top>_<bottom>_<kind>`, with characters outside `[A-Za-z0-9_-]` replaced by `_`. Hashes only the first geometry's WKT. | `aoi_vect, id, top_depth, bottom_depth, kind` -> string | Uses `digest::digest`. Used by `mukey_grid_cache_key`, `ssurgo_tabular_cache_key`, `resolve_fusion_inputs` |
| `mukey_grid_cache_key` | N | Depth-independent key for the mukey grid (id `"mukey"`, depths 0,0, kind `"mukey_grid"`). | `aoi_vect` -> string | Calls `build_cache_key`. Used by `fetch_ssurgo_mukey_raster` |
| `ssurgo_tabular_cache_key` | N | Depth-independent key for the raw SSURGO tabular download (id and kind `"ssurgo_tabular"`, depths 0,0). | `aoi_vect` -> string | Calls `build_cache_key`. Used by `simulate_ssurgo_mapunit_draws` |
| `cache_get` | Y | Reads `<key>.rds` if it exists and its mtime is within the TTL; `NULL` on missing, stale or unreadable file. Does not check shape and does not unwrap rasters. | `key, ttl_seconds = CACHE_TTL_SECONDS` -> cached object or `NULL` | Uses `raster_cache_dir`. Used by `fetch_ssurgo_mukey_raster`, `simulate_ssurgo_mapunit_draws`, `cache_get_valid_percentiles`, `fetch_osd_horizons_cached` |
| `cache_set` | Y | Writes `value` with `saveRDS()` into the cache dir (created if missing); returns `TRUE`, or `FALSE` on a write error. `kind` is unused (documents intent). | `key, kind, value` -> logical | Uses `raster_cache_dir`. Used by `fetch_ssurgo_mukey_raster`, `simulate_ssurgo_mapunit_draws`, `resolve_fusion_inputs`, `fetch_osd_horizons_cached` |
| `wrap_percentile_list` | N | `terra::wrap()` over each raster in `x$values` so a percentile list can be serialized. | percentile list -> same with `PackedSpatRaster` values | Used by `resolve_fusion_inputs` |
| `unwrap_percentile_list` | N | `terra::unwrap()` over each element of `x$values`. | percentile list (packed) -> percentile list | Used by `cache_get_valid_percentiles` |
| `is_valid_percentile_list` | N | TRUE only if `x` has non-empty `values` (all `SpatRaster`) and numeric, finite `probs` in [0,1] of the same length. Protects downstream alignment/fusion from malformed cache hits. | `x` -> logical | Used by `cache_get_valid_percentiles` |
| `cache_get_valid_percentiles` | N | `cache_get` + `unwrap_percentile_list` + validation; any failure or malformed hit returns `NULL` (a miss). | `key, ttl_seconds` -> percentile list or `NULL` | Used by `resolve_fusion_inputs` |
| `wrap_nested_rasters` | N | Recursively wraps every `SpatRaster` in an arbitrarily nested list; other objects untouched. For whole fusion results. | list -> list | Used by `data-raw/build_vignette_data.R` |
| `unwrap_nested_rasters` | Y | Recursively unwraps every `PackedSpatRaster` in a nested list. The public way to read cached fusion `.rds` results. | list -> list of `SpatRaster` | Called in both raster-fusion vignettes |

##### Raster-native distribution fitting

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fit_normal_raster` | Y | Exact Normal fit from low/median/high percentile rasters: `mu` = median raster, `sigma = (p_hi_r - p_lo_r) / (qnorm(p_hi) - qnorm(p_lo))`. | `p_lo_r, p50_r, p_hi_r, p_lo, p_hi` -> `list(mu, sigma)` of SpatRaster | Used by `fuse_closed_form`, `fuse_lognormal_adaptive`, `metalog_moments_raster` (all in `core-fusion.R`) |
| `quantile_normal_raster` | Y | Quantile raster of a Normal fit: `mu + sigma * qnorm(q)`. | `fit, q` -> SpatRaster | No in-package callers |
| `quantile_linear_cdf_raster` | N | Exact piecewise-linear inverse CDF at a fixed quantile: the bracketing pair is chosen once in plain R, then raster arithmetic. `stopifnot(min(probs) <= q <= max(probs))`. | `value_rasters, probs, q` -> SpatRaster | Used by `align_percentile_probs`, `quantile_metalog_linear_with_fallback_raster` |
| `fit_beta_mom_raster` | Y | Method-of-moments Beta from mean and variance rasters: `common = m(1-m)/v - 1`, `alpha = m*common`, `beta = (1-m)*common`. Approximate; used as the Newton seed. | `mean_r, var_r` (unit-interval scale) -> `list(alpha, beta)` | Used by `fit_beta_mle_newton_raster` |
| `quantile_beta_mom_raster` | Y | `qbeta(q, alpha, beta)` per cell via `terra::lapp`, in unit-interval space. | `fit, q` -> SpatRaster | No in-package callers |
| `raster_digamma` | N | `terra::app(r, digamma)` wrapper for the Newton solver. | `r` -> SpatRaster | Used by `fit_beta_mle_newton_raster` |
| `raster_trigamma` | N | `terra::app(r, trigamma)` wrapper for the Newton solver. | `r` -> SpatRaster | Used by `fit_beta_mle_newton_raster` |
| `fit_beta_mle_newton_raster` | Y | Vectorized Beta MLE: rescales each percentile raster to [eps, 1-eps] within `bounds`, seeds from the moment fit (floored at 0.1), then runs `n_iter` fixed Newton-Raphson steps with digamma/trigamma score and Hessian for all cells at once (updates floored at 0.01). | `value_rasters` (>= 3), `bounds = c(lo, hi), n_iter = 15, eps = 1e-6` -> `list(alpha, beta)` in the bounds-scaled [0,1] space | Calls `fit_beta_mom_raster`, `raster_digamma`, `raster_trigamma`. Used by `fuse_closed_form` |
| `quantile_beta_mle_newton_raster` | Y | `qbeta(q, alpha, beta)` per cell in the scaled space (callers rescale to physical units). | `fit, q` -> SpatRaster | No in-package callers |
| `fit_metalog_linear_raster` | Y | Exactly determined linear-solve metalog: number of terms equals the number of interior probs; each coefficient raster is a fixed linear combination of the transformed percentile rasters. Does not reproduce the LP feasibility correction of `rmetalog`. | `value_rasters` (interior only), `probs, bounds, boundedness` (`"u"/"sl"/"su"/"b"`) -> `list(a = <coef rasters>, term)` | Calls `metalog_basis_matrix`, `metalog_to_z`. Used by `fuse_metalog_adapter` |
| `quantile_metalog_linear_raster` | Y | Evaluates the fitted metalog at probability `q`, then maps back from z space. | `fit, q, bounds, boundedness` -> SpatRaster | Calls `metalog_basis_matrix`, `metalog_from_z`. Used by `check_metalog_feasibility_raster`, `quantile_metalog_linear_with_fallback_raster`, `metalog_moments_raster` |
| `check_metalog_feasibility_raster` | Y | Probes the quantile function on a probability grid, one raster at a time, and flags cells where it ever decreases (a probe, not a proof). | `fit, bounds, boundedness, y_grid = seq(0.02, 0.98, by = 0.02)` -> logical SpatRaster (TRUE = infeasible) | Calls `quantile_metalog_linear_raster`. Used by `fuse_metalog_adapter` |
| `quantile_metalog_linear_with_fallback_raster` | Y | Metalog quantile with the linear-CDF quantile substituted on infeasible cells. Building block; not called by the package's fusion routes. | `fit, infeasible_r, full_value_rasters, full_probs, q, bounds, boundedness` -> `list(value, used_fallback)` | Calls `quantile_metalog_linear_raster`, `quantile_linear_cdf_raster`. No in-package callers |

#### Design notes and gotchas
- **Cache scope.** Only the mukey grid and the raw SSURGO tabular download are cached inside this area, both keyed by AOI alone (depth-independent sentinels 0,0). Simulated draws are never cached, so every `simulate_ssurgo_mapunit_draws()` call re-simulates fresh random draws. Percentile lists are cached by `execute_fusion_run` under each source's `cache_kind`; fused results are not cached.
- **Cache key limits.** `build_cache_key()` hashes only the first feature's WKT, ignores CRS metadata, and does not include `resampling` or `prior_fusion_method` (these are encoded only through `kind`). Invalidation is TTL-only (30 days, by file mtime); delete files under `tools::R_user_dir("soilSIM", "cache")` to force a refresh. `cache_set()` does not wrap the `dir.create()` call in `tryCatch`. `cache_get()` does not validate shape; use the `cache_get_valid_*` helpers for percentile lists.
- **terra serialization.** `SpatRaster` does not survive `saveRDS()`; always `wrap`/`unwrap` (`wrap_percentile_list`, `wrap_nested_rasters`). A malformed or unreadable cache hit is treated as a miss.
- **Also used outside fusion.** `cache_get()`/`cache_set()` back `fetch_osd_horizons_cached()` in `R/core-simulation.R` (keys `osd_series_<digest>`).
- **Seed.** `seed` in `simulate_ssurgo_mapunit_draws()` calls `set.seed(seed)` on the global RNG once at the top and, on the parallel depth-trend path, becomes the `future.seed`. Reproducibility is conditional on identical upstream SSURGO data, and a `requested_properties` subset is only distributionally equivalent (not bit-identical) to a full simulation.
- **`requested_properties`.** Restricting the simulation makes it much faster (the GP depth-trend step runs once per kept property). Under `config$monte_carlo$vertical_correlation_method == "gp_quantile_retrofit"` the restriction is ignored with a warning and all properties are simulated. Texture is all-or-nothing (any of sand/silt/clay pulls in `ilr1` and `ilr2`). `fetch_ssurgo_percentiles()` treats `NULL` as "just `property_id`", not "all".
- **Organic horizons and depth datum.** All depth windows are measured from the true ground surface including O horizons; organic horizons are not stripped or re-anchored (`remove_organic_layer()` is not called). A `log_message("WARN", ...)` is emitted if any `hzdept_r` is negative.
- **Aggregation edge cases.** `aggregate_depth_window_by_replicate()` drops zero-overlap replicates (no NA row) and averages over non-NA horizons only (`na.rm = TRUE`). `om` ids resolve to the `soc` column, which is SOC-scale, not OM-scale.
- **AOI CRS.** `simulate_ssurgo_mapunit_draws()` reprojects the AOI to EPSG:4326 before extracting WKT because `download_ssurgo_tabular()` assumes lon/lat. A failing cokey is skipped with a `message()`; the function returns `NULL` if the download is empty or nothing simulated.
- **Chemistry properties.** `caco3, ec, ecec, gypsum, sar` have no KSSL correlation entries, so they are simulated with identity (uncorrelated) rows added by `build_kssl_fallback_matrix()`.
- **Water retention.** `wr_3b`/`wr_15b` map correctly but SOLUS100 has no water-retention variable, so they cannot be fused against SOLUS.
- **Percentile-list shapes differ by source.** SSURGO names `P05,P25,P50,P75,P95` (probs 0.05..0.95), SOLUS names `P025,P50,P975` (probs 0.025, 0.5, 0.975). `align_percentile_probs()` (core fusion) reconciles the two.
- **SOLUS depth handling.** Native slices are single points `0,5,15,30,60,100,150` cm, so windows are trapezoidal depth averages. The same weights are applied to prediction and both interval bounds, which treats the interval as perfectly depth-correlated (mildly conservative). `na.rm = FALSE`: an NA at any contributing slice propagates. The `awc` variable is not valid for `fetchSOLUS()`.
- **Network calls.** `fetch_solus_low_pred_high()` makes 3 `fetchSOLUS` calls; the multiproperty variant makes 1 per window for all variables. `fetch_ssurgo_mukey_raster()` makes 1 `mukey.wcs()` call on a cache miss only. SDA and OSD requests happen inside `simulate_ssurgo_mapunit_draws()` via the tabular download and `attach_osd_boundary_distinctness()`.
- **Parallel.** `parallel = TRUE` uses `future::multisession` via `run_parallel_lapply()` and falls back to sequential if setup errors. `GPfit` missing means the depth-trend step is skipped with a warning.
- **Raster fits.** No per-cell optimizer, RNG or network. Beta functions work in bounds-rescaled [0,1] space and return scaled-space parameters/quantiles. `fit_metalog_linear_raster()` requires interior percentiles only (no p = 0 or 1) and `length(probs)` equals the number of terms. `spline` is deliberately not a raster family. `fit_gamma_mom_raster()` lives in `core-fusion.R`, not here.
- **Documentation mismatch noted.** The roxygen text of `normalize_requested_properties()` mentions a 9-name vocabulary, but the code (and `simulate_cokey_generalized()`) uses 14 names; this section follows the code.

#### Configuration and options read
- `config$monte_carlo$vertical_correlation_method` (`"joint_copula"` when `NULL`, or `"gp_quantile_retrofit"`): read directly in `simulate_ssurgo_mapunit_draws()` (to decide whether `requested_properties` is honored) and passed through `maybe_adjust_soil_data_depth_trend()` to `apply_local_gp_adjustments()`.
- Constants: `CACHE_TTL_SECONDS` (30 days), `SSURGO_SIM_PROPERTY_COLUMNS`, `SOLUS_RESTRICTION_CENSOR_CM` (201).
- Cache location: `tools::R_user_dir("soilSIM", "cache")`; no option or environment-variable override.
- No `getOption()` or `Sys.getenv()` calls in these four files.
- Optional packages: `GPfit` (depth trend), `future`/`future.apply` (parallel), `soilDB` (`mukey.wcs`, `fetchSOLUS`), `digest`, `terra`, `dplyr`.

#### Handoff contracts
- **In (SSURGO/SOLUS adapters):** `aoi_vect` must be a `terra::SpatVector` (projected, e.g. EPSG:5070; not widened to a bbox). Depth bounds are numeric cm with `bottom > top`. `property_id` for SSURGO functions must be a `property_to_sim_column()` id; `solus_variable` must be a `soilDB::fetchSOLUS()` variable name (SSURGO and SOLUS names are resolved by the orchestrators, not by `fetch_ssurgo_percentiles()`).
- **Out (SSURGO):** mukey raster (factor, layer `"mukey"`, `terra::cats()[[1]]` col 1 = factor id, col 2 = mukey as character); draws data frame with columns `mukey, cokey, simulation_number, <present sim columns>, top, bottom` (or named list keyed `"top-bottom"`); percentile list `list(values = <named SpatRasters P05..P95>, probs)`; raw per-mukey draw lists (`lookup_mukey_draws`: named list of numeric vectors; `lookup_mukey_texture_draws`: named list of n x 3 matrices); joint ensemble `list(by_mukey = <mukey> -> list(windows = <"top-bottom" -> [n_replicate x n_property] matrix>, replicate_key = data.frame(cokey, simulation_number)), properties, depth_windows, window_names, mukey_raster)`.
- **Out (SOLUS):** `list(pred, low, high)` rasters, or percentile list `list(values = list(P025, P50, P975), probs = c(.025,.5,.975))`; multiproperty returns a named list of those per variable (with `NULL` entries on failure); restriction depth is a single raster in cm with `Inf` meaning no restriction.
- **Cache contract:** cache values for percentile lists must be stored with `wrap_percentile_list()` and read with `cache_get_valid_percentiles()`; whole results saved to a file with `wrap_nested_rasters()` and read with `unwrap_nested_rasters()`. Keys always come from `build_cache_key()`.
- **Raster fits:** inputs are lists of aligned `SpatRaster`s (same grid) with matching probabilities; the fit objects are plain lists (`mu/sigma`, `alpha/beta`, `a/term`) consumed by the matching `quantile_*_raster()` functions.

#### Use cases served
- Build a SSURGO percentile prior raster for one property and depth window with `fetch_ssurgo_percentiles()` and a SOLUS100 likelihood with `fetch_solus_percentiles()`, then fuse with `fuse_adaptive()` (vignette `raster-fusion-ssurgo-solus.Rmd`, section "The same fusion with exported functions only").
- Run a full single-property or texture-group fusion through the internal orchestrators, which use this area for fetching and caching (`raster-fusion-ssurgo-solus.Rmd`), and read cached results back with `unwrap_nested_rasters()`.
- Simulate SSURGO draws for several depth windows from one Monte Carlo pass with `simulate_ssurgo_mapunit_draws(depth_windows = ...)`, restricted to specific properties through `requested_properties`, with an optional `seed` for reproducibility.
- Retain a per-mukey joint ensemble with `extract_mukey_joint_ensemble()` for per-pixel re-marginalization and AWC (`raster-fusion-perpixel-awc.Rmd`).
- Get a depth-aware bedrock/restriction raster with `fetch_solus_restriction_depth()` and pass it to `remarginalize_awc(restriction_depth = )` (`raster-fusion-perpixel-awc.Rmd`).
- Convert a depth window to SOLUS slice weights (`solus_depth_window_weights()`) or a single slice (`closest_solus_depth_slice()`) for custom SOLUS extractions.
- Fit Normal, Beta or metalog distributions to percentile rasters directly with the `fit_*_raster()` / `quantile_*_raster()` functions (vignette `raster-native-fitting-fusion.Rmd`).
- Inspect or manage the disk cache (`build_cache_key()`, `cache_get()`, `cache_set()`, `CACHE_TTL_SECONDS`).


### 4.3 Bayesian fusion core: scalar updating, raster-native fusion, texture-group fusion, per-pixel ensembles and orchestration
**Files:** `R/core-fusion.R` (three internal sections: scalar primitives, raster-native fusion, per-pixel bridge) and `R/orchestrate-fusion.R` (`execute_fusion_run`, `resolve_fusion_inputs`, `run_fusion`, `run_fusion_group`, `run_fusion_multiproperty`). **Layer:** core, with the orchestrators above it. **Exported:** 20 of 49 functions (plus 2 registered S3 methods that are among the 49, and 3 internal `FUSE_*` constants; 27 functions are internal, reachable as `soilSIM:::name`).

#### Purpose and role in the package
This area is the Bayesian-fusion engine of soilSIM: it combines a "prior" belief about a soil property (for example the SSURGO map-unit Monte Carlo ensemble) with a second, independent belief (the "likelihood", for example a SOLUS100 prediction interval or field measurements) into a posterior that is narrower than either input. It consumes (a) plain numbers, parameter lists or sample vectors (scalar tier), (b) named lists of single-layer percentile-value `terra::SpatRaster`s plus a probability vector (raster tier), and (c) for the orchestrators, an AOI polygon plus a `property_config`. It produces posterior parameter rasters (`mu`/`sigma`, `alpha`/`beta` or `shape`/`rate`) with a `percentiles` list (`P1`..`P99`), and, at the per-pixel bridge, per-pixel re-marginalized ensembles and available-water-capacity (AWC) distributions.

The statistics come in tiers. Tier 1 is the conjugate Normal x Normal product: multiplying two Gaussian densities gives a Gaussian whose precision (1/variance) is the sum of the input precisions and whose mean is the precision-weighted mean of the input means. Tier 2 is same-family Beta or Gamma density multiplication: the kernels multiply, so Beta(a1,b1) x Beta(a2,b2) is proportional to Beta(a1+a2-1, b1+b2-1) and Gamma(k1,r1) x Gamma(k2,r2) is proportional to Gamma(k1+k2-1, r1+r2); this needs sums above 1 to be a proper density, otherwise callers fall back to a Normal-moment fusion followed by a method-of-moments conversion back to the family. Strictly positive right-skewed properties are fused as a Lognormal by moment-matching to log space, applying Tier 1 there and converting back. Metalog (a flexible quantile-parameterized family) is reduced to a Normal-equivalent mean/sd by quadrature and then fused with Tier 1. Tier 3 is fully general: each side is turned into a kernel density on a shared grid, the two densities are multiplied and renormalized, and percentiles and moments are read off the discrete posterior (no distributional assumption). Texture (clay/sand/silt sum to 100) is fused jointly in isometric-log-ratio (ILR) space, where the composition becomes an unconstrained 2-D vector; two bivariate Normals are fused by adding precision matrices and the result is mapped back with `ilr_inverse`, which sums to the total by construction.

Prior-side construction has two routes. The `percentile` route reconstructs a prior distribution from the SSURGO percentile knots (linear-CDF reconstruction via `sim_linear_cdf_batch` for the KDE route, or a fitted family for closed form). The `raw_draws` route uses each map unit's real Monte Carlo draws instead (per-mukey resample for the KDE route, per-mukey family fit for closed form, per-mukey joint texture resample for the ILR route); it is a prior-side-only improvement, because the SOLUS likelihood has no draws. The per-pixel bridge then takes the per-mukey joint ensemble and, for every SOLUS pixel, rank-transforms each mukey's draws to uniform probabilities and pushes them through the pixel's fused posterior inverse CDF, so every pixel's marginal equals its posterior while the ensemble's rank (Spearman) copula across properties and depth windows is preserved; `remarginalize_awc` then turns those realizations into an AWC distribution via Saxton-Rawls pedotransfer.

#### Data flow
```
SCALAR TIER (plain vectors / lists; also works elementwise on SpatRasters)
  fuse_property (S3 generic, dispatch on class of `prior`)
    .default : both numeric vectors -> update_prior(prior, lik, grid_resolution, n)      -> numeric vector of samples
               both lists           -> fuse_distribution(prior, lik, family)
                                         -> fuse_normal_normal | fuse_beta | fuse_gamma -> list(mu,sigma)|list(alpha,beta,feasible)|list(shape,rate,feasible)
    .percentile_rasters (list tagged by new_percentile_rasters) -> fuse_property_adaptive (raster tier)
  fuse_texture_group_from_triplets(prior_triplets, lik_triplets, z_prior, z_lik)
     = estimate_ilr_moments_mc x2 -> fuse_bivariate_normal -> sample_ilr_posterior
     -> list(posterior_samples [n x 3, sums to total], ilr_mu, ilr_Sigma)

RASTER TIER (input: named list of percentile SpatRasters + probs; e.g. P05..P95 SSURGO, P025,P50,P975 SOLUS)
  fuse_property_adaptive(prior_rasters, prior_probs, lik_rasters, lik_probs, property_config, threshold_cells = 80000, ...)
    1 align_percentile_probs            -> common probs (narrower-range side wins; other side re-interpolated)
    2 resolve_property_dist             -> dist = normal|beta|gamma|lognormal|metalog (+ dist_source, skew_proxy)
    3 dispatch:
        normal/beta/gamma -> fuse_adaptive: ncell <= threshold ? fuse_general_kde : fuse_closed_form
        lognormal         -> fuse_lognormal_adaptive (small AOI: fuse_adaptive general; large: log-space Normal fusion)
        metalog           -> fuse_metalog_adapter (always closed form)
    -> list(posterior = list(<params>, percentiles = list(P1..P99)), route, route_detail, n_fallback_cells, dist, dist_source, skew_proxy)

TEXTURE GROUP (raster)
  fuse_texture_group(fetched[3 members]) -> terra::app(fuse_texture_group_batch -> fuse_texture_group_batch_core)
     -> 5 layers mu1,mu2,S11,S12,S22 -> ilr_inverse (value) + texture_group_percentiles_raster (percentiles)
     -> named list by member id: list(posterior = list(value, ilr_mu, ilr_Sigma, percentiles), dist = "texture_ilr", route = "closed_form_ilr_group")

ORCHESTRATION (fetch + cache + align + fuse)
  run_fusion / run_fusion_group / run_fusion_multiproperty   (orchestrate-fusion.R)
     -> execute_fusion_run(aoi, configs, depth_windows, prior_source, likelihood_source, groups)
        prior_source      = build_ssurgo_prior_source()      (fetch: mukey raster + one simulation + draws)
        likelihood_source = build_solus_likelihood_source()  (fetch: batched or scalar SOLUS percentiles)
     -> resolve_fusion_inputs: cached percentiles, else source$fetch() once, then cache under source$cache_kind
     -> per leaf stage1_fuse_prior_likelihood / per group stage1_fuse_texture_group_from_fetched
     -> result[[property_id]][["<top>-<bottom>"]]

PER-PIXEL BRIDGE
  extract_mukey_joint_ensemble()  +  run_fusion_multiproperty(simplify = TRUE) posteriors
     -> remarginalize_ensemble_to_posterior (posterior_percentile_probs, invert_posterior_cdf_raster)
     -> remarginalize_awc (.awc_block -> saxton_rawls_raster) -> list(awc_cm = P.. rasters, n_kept, windows_used, n_tiles)
```

#### Function reference

##### Scalar conjugate primitives and converters (vectorized; work on numbers, vectors and SpatRasters)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fuse_normal_normal` | Y | Conjugate Normal x Normal posterior: precision = 1/s1^2 + 1/s2^2, sigma = sqrt(1/precision), mu = precision-weighted mean. Posterior sigma never exceeds the smaller input sigma and the operation is symmetric in prior/likelihood. | `prior_mu, prior_sigma, lik_mu, lik_sigma` (equal length) -> `list(mu, sigma)` | Used by `fuse_distribution`, `fuse_closed_form`, `fuse_lognormal_adaptive`, `fuse_metalog_adapter`; in core-montecarlo.R by `fuse_one_property_prior`. |
| `convert_normal_to_lognormal` | Y | Moment-matches a raw-space mean/sd to the log-space Normal parameters (sigma_log = sqrt(log(1+(sigma/mu)^2)), mu_log = log(mu) - sigma_log^2/2) so a positive skewed property can be fused with `fuse_normal_normal` in log space. | `mu, sigma` (raw) -> `list(mu, sigma)` (log-space) | Used by `fuse_lognormal_adaptive`; `fuse_one_property_prior` (core-montecarlo.R). |
| `convert_lognormal_to_normal` | Y | Exact inverse: raw-space mean = exp(mu_log + s^2/2), raw sd from the lognormal variance formula. | `mu_log, sigma_log` -> `list(mu, sigma)` raw | Used by `fuse_lognormal_adaptive`. |
| `fuse_beta` | Y | Same-family Beta product: Beta(a1+a2-1, b1+b2-1); flags `feasible` when both summed shapes exceed 1. Does not itself fall back or error when infeasible. | `prior_alpha, prior_beta, lik_alpha, lik_beta` -> `list(alpha, beta, feasible)` | Used by `fuse_distribution`, `fuse_closed_form`; `fuse_one_property_prior`. |
| `fuse_gamma` | Y | Same-family Gamma product: shape k1+k2-1, rate r1+r2; `feasible` when k1+k2 > 1. | `prior_shape, prior_rate, lik_shape, lik_rate` -> `list(shape, rate, feasible)` | Used by `fuse_distribution`, `fuse_closed_form`. |
| `convert_moments_to_gamma` | Y | Method-of-moments Gamma: shape = mean^2/var, rate = mean/var. | `mean, var` -> `list(shape, rate)` | Used by `fit_gamma_mom_raster`, `mukey_draws_closed_form_fit_raster`, `fuse_closed_form`, `fuse_general_kde`. |
| `convert_moments_to_beta` | Y | Method-of-moments Beta on the 0-1 scale (common = mean(1-mean)/var - 1; alpha = mean*common; beta = (1-mean)*common). | `mean, var` (scaled to 0-1) -> `list(alpha, beta)` | Used by `fuse_closed_form`, `fuse_general_kde`; `fuse_one_property_prior`. |
| `convert_beta_to_moments` | Y | Beta mean a/(a+b) and variance ab/((a+b)^2 (a+b+1)). | `alpha, beta` -> `list(mean, var)` | Used by `fuse_closed_form`; `fuse_one_property_prior`. |
| `convert_gamma_to_moments` | Y | Gamma mean k/r and variance k/r^2. | `shape, rate` -> `list(mean, var)` | Used by `fuse_closed_form`. |
| `fuse_distribution` | Y | Same-family dispatcher: `match.arg` then calls the matching `fuse_*`. Both sides must already be parameters in that family. | `prior_params, lik_params, family = c("normal","beta","gamma")` -> that function's list | Calls `fuse_normal_normal`, `fuse_beta`, `fuse_gamma`; used by `fuse_property.default`. |

##### General grid-KDE fusion and the tabular dispatcher
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `update_prior` | Y | Fully general Bayesian update from raw samples: optional per-side winsorizing, kernel density (`stats::density`, bw "nrd0") of each side on a shared grid, product, renormalize, resample. With `posterior_probs` it also returns grid-exact mean, variance and percentiles (no resampling noise). | `prior_distribution, likelihood_distribution, grid_range = NULL, grid_resolution = 0.01, n = 1000, winsorize_probs = NULL, posterior_probs = NULL` -> numeric vector of n samples, or (if `posterior_probs`) `list(samples, mean, var, percentiles, value_grid, posterior_prob)` | Used by `fuse_property.default`, `fuse_general_kde`; indirectly `fuse_one_property_prior` (core-montecarlo.R). |
| `fuse_property` | Y | S3 generic; dispatches on the class of `prior`: plain vector or list to the default method, a `new_percentile_rasters()` list to the raster method. | `prior, likelihood, ...` -> method result | Methods `fuse_property.default`, `fuse_property.percentile_rasters`; used by `fuse_one_property_prior` (core-montecarlo.R). |
| `fuse_property.default` | S3 | Shape-based routing: two numeric vectors go to `update_prior` (returns samples); two parameter lists go to `fuse_distribution` (returns family-native parameters, `family` required). Mixed shapes error; `method` is only an assertion; `bounds` is unused. | `family = NULL, bounds = NULL, method = NULL, n_samples = 1000, grid_resolution = 0.01` -> numeric vector OR parameter list | Calls `update_prior`, `fuse_distribution`. |
| `new_percentile_rasters` | Y | Tags a list of percentile SpatRasters with class `percentile_rasters` so `fuse_property` routes to the raster method (a bare list is indistinguishable from a parameter list). | `x` (list) -> `x` with class | Used by callers of `fuse_property.percentile_rasters`. |
| `fuse_property.percentile_rasters` | S3 | Thin forwarder to `fuse_property_adaptive` after `unclass`. | `prior, likelihood, prior_probs, lik_probs, property_config, threshold_cells = 80000, ...` -> `fuse_property_adaptive` list | Calls `fuse_property_adaptive`. |

##### Joint texture fusion, scalar tier
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fuse_bivariate_normal` | Y | Fuses two bivariate Normal beliefs by adding precision matrices: Sigma_post = solve(P1+P2), mu = Sigma_post (P1 mu1 + P2 mu2). Single pair (`solve` is not vectorized). | `mu1, Sigma1, mu2, Sigma2` (length-2, 2x2) -> `list(mu, Sigma)` | Used by `fuse_texture_group_from_triplets`. |
| `fuse_texture_group_from_triplets` | N | Joint ILR fusion of a clay/sand/silt (low, rep, high) triplet per side: estimates ILR moments by Monte Carlo per side, fuses in ILR space, samples the posterior back to compositions summing to `total`. Keys `clay/sand/silt` are positional roles. | `prior_triplets, lik_triplets, z_prior, z_lik, n_mc = 2000, n_samples = 1000, total = 100` -> `list(posterior_samples [n_samples x 3], ilr_mu, ilr_Sigma)` | Calls `estimate_ilr_moments_mc`, `fuse_bivariate_normal`, `sample_ilr_posterior`; used by `fuse_observed_data_into_priors` (core-montecarlo.R). |

##### Raster plumbing and fitting helpers
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fit_gamma_mom_raster` | Y | Method-of-moments Gamma fit per cell from a list of percentile rasters (mean and population variance across the list). | `value_rasters` -> `list(shape, rate)` rasters | Calls `convert_moments_to_gamma`; used by `fuse_closed_form`. |
| `percentile_index` | N | Locates the P50 layer plus the lowest and highest interior (0<p<1, not 0.5) probabilities; needs a 0.5 entry. | `probs` -> `list(lo_idx, p50_idx, hi_idx, p_lo, p_hi)` | Used by `fuse_closed_form`, `fuse_lognormal_adaptive`, `metalog_moments_raster`, `resolve_property_dist`, `fuse_texture_group`. |
| `percentile_interior` | N | Restricts a probability vector to 0<p<1 (metalog logit is undefined at 0 and 1). | `probs` -> `list(idx, probs)` | Used by `fuse_metalog_adapter`. |
| `align_percentile_probs` | Y | Puts prior and likelihood on one probability vector: identical probs pass through; otherwise the side with the narrower probability range is the target and the other is re-interpolated with `quantile_linear_cdf_raster` (errors if the target lies outside a side's range). | `prior_value_rasters, prior_probs, lik_value_rasters, lik_probs` -> `list(prior_value_rasters, lik_value_rasters, probs)` | Calls `quantile_linear_cdf_raster`; used by `fuse_property_adaptive`. |
| `qnorm_percentiles_raster` | N | Posterior percentiles for a Normal: mu + sigma*qnorm(p) as pure raster arithmetic. | `mu, sigma, posterior_probs` -> named list `"P<pct>"` of SpatRasters | Used by `fuse_closed_form`, `fuse_metalog_adapter`. |
| `closed_form_percentiles_raster` | N | Analytic Beta/Gamma/Lognormal percentiles per cell through one `terra::app` call. | `param1, param2, qfun, posterior_probs` -> named list of SpatRasters | Used by `fuse_closed_form`, `fuse_lognormal_adaptive`. |
| `mukey_draws_closed_form_fit_raster` | N | Fits family parameters per unique mukey from that mukey's real Monte Carlo draws (normal mean/sd; gamma by moments; lognormal on log of positive draws; beta by `fitdistrplus::fitdist` on bounds-scaled draws) and broadcasts them with `terra::subst(..., others = NA)`. NA where a mukey has no draws. | `mukey_raster, mukey_draws, family, bounds = NULL` -> named list of SpatRasters (`mu/sigma`, `alpha/beta`, `shape/rate`) | Calls `convert_moments_to_gamma`; used by `fuse_closed_form`, `fuse_lognormal_adaptive`. |
| `mukey_draws_percentiles_raster` | N | Per-mukey empirical percentiles of real draws, broadcast to rasters. | `mukey_raster, mukey_draws, probs` -> rasters named `"P<pct>"` | Used by `fuse_metalog_adapter`. |
| `metalog_moments_raster` | N | Mean and sd of a metalog fit by quadrature of its quantile function over `p_grid`; infeasible cells use Normal moments from the full percentile set. Flagged in roxygen as not validated against an independent reference. | `fit, infeasible_r, full_value_rasters, full_probs, bounds, boundedness, p_grid = seq(0.001, 0.999, by = 0.005)` -> `list(mu, sigma)` | Calls `percentile_index`; used by `fuse_metalog_adapter`. |
| `resolve_property_dist` | Y | Resolves the fusion family: a configured non-"auto" dist is returned untouched; "auto" uses `bounds` present -> "beta", else a skew proxy ((hi-p50)-(p50-lo))/(hi-lo) aggregated once over the AOI (`aggregate_fun = stats::median`) versus `auto_skew_threshold` (default 0.15) -> "normal" or "lognormal". Never resolves to gamma or metalog. | `property_config, prior_value_rasters, prior_probs, aggregate_fun` -> `list(dist, dist_source = "config"\|"auto", skew_proxy)` | Calls `percentile_index`; used by `fuse_property_adaptive`. |

##### Raster fusion routes
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fuse_closed_form` | N | Large-AOI closed-form route. Normal: fit both sides, `fuse_normal_normal`. Beta/Gamma: fit, `fuse_beta`/`fuse_gamma`, and where `feasible` is FALSE use a Normal-moment fusion converted back to the family. With `mukey_raster`+`mukey_draws` the prior fit is overlaid per cell by the per-mukey raw-draws fit. | `prior_value_rasters, lik_value_rasters, percentile_probs, family, bounds, posterior_probs = NULL, mukey_raster = NULL, mukey_draws = NULL` -> `list(posterior, route_detail (1/0 raster for beta/gamma, NULL for normal), n_fallback_cells)` | Calls `fit_gamma_mom_raster`, `fuse_normal_normal`, `fuse_beta`, `fuse_gamma`, `qnorm_percentiles_raster`, `closed_form_percentiles_raster`, `mukey_draws_closed_form_fit_raster`, `percentile_index`; used by `fuse_adaptive`. |
| `fuse_general_kde` | N | Small-AOI general route: per cell, sample each side from its percentiles (`sim_linear_cdf_batch`), run `update_prior` with `posterior_probs`, and moment-match the exact grid mean/var to the requested family. In raw-draws mode the prior side is a fixed per-mukey resample of real draws (winsorized to P01-P99). Failed cells become NA. | `prior_value_rasters, lik_value_rasters, percentile_probs, family, bounds, n_samples, grid_resolution, mukey_raster = NULL, mukey_draws = NULL, posterior_probs = NULL` -> `list(posterior, route_detail = NULL, n_fallback_cells = 0)` | Calls `update_prior`, `sim_linear_cdf_batch`, `simulate_from_percentiles`, `convert_moments_to_beta`, `convert_moments_to_gamma`; used by `fuse_adaptive`. |
| `fuse_adaptive` | Y | Size-adaptive engine for normal/beta/gamma: general route when the first prior layer has `ncell <= threshold_cells`, closed form above. Prints the chosen route when `verbose`. | `prior_value_rasters, lik_value_rasters, percentile_probs, family = c("normal","beta","gamma"), bounds = NULL, threshold_cells = 80000, n_samples = 500, grid_resolution = NULL, verbose = TRUE, mukey_raster, mukey_draws, posterior_probs` -> `list(posterior, route, route_detail, n_fallback_cells, diagnostics)` | Calls `fuse_general_kde`, `fuse_closed_form`; used by `fuse_property_adaptive`, `fuse_lognormal_adaptive`. |
| `fuse_lognormal_adaptive` | N | Lognormal adapter. Small AOI: `fuse_adaptive(family = "normal", threshold_cells = Inf)` on raw values. Large AOI: fit Normal both sides, move to log space, fuse, convert back, and take percentiles with `qlnorm` on the log-space posterior. | `prior_value_rasters, prior_probs, lik_value_rasters, lik_probs, ncell, threshold_cells, n_samples = 500, grid_resolution = NULL, verbose = TRUE, posterior_probs, mukey_raster, mukey_draws` -> `list(posterior, route, route_detail = NULL, n_fallback_cells = 0)` | Calls `fuse_adaptive`, `convert_normal_to_lognormal`, `fuse_normal_normal`, `convert_lognormal_to_normal`, `closed_form_percentiles_raster`; used by `fuse_property_adaptive`. |
| `fuse_metalog_adapter` | N | Always closed form: fits a linear-metalog on the interior percentiles of each side, checks feasibility, reduces each to (mu, sigma) by quadrature, fuses with `fuse_normal_normal`. `...` absorbs unused passthrough args. | `prior_value_rasters, prior_probs, lik_value_rasters, lik_probs, property_config, verbose = TRUE, posterior_probs, mukey_raster, mukey_draws, ...` -> `list(posterior, route = "closed_form_metalog_adapter", route_detail = list(prior_infeasible, lik_infeasible), n_fallback_cells)` | Calls `percentile_interior`, `metalog_moments_raster`, `mukey_draws_percentiles_raster`, `fuse_normal_normal`, `qnorm_percentiles_raster`, `fit_metalog_linear_raster`, `check_metalog_feasibility_raster`; used by `fuse_property_adaptive`. |
| `fuse_property_adaptive` | N | Top-level non-compositional raster entry: align probs, resolve family, dispatch to normal/beta/gamma (`fuse_adaptive`), lognormal, or metalog; unknown dist errors. `...` carries `n_samples`, `grid_resolution`, `verbose`, `posterior_probs`, `mukey_raster`, `mukey_draws`. | `prior_value_rasters, prior_probs, lik_value_rasters, lik_probs, property_config, threshold_cells = 80000, ...` -> `list(posterior, route, route_detail, n_fallback_cells, dist, dist_source, skew_proxy)` | Calls `align_percentile_probs`, `resolve_property_dist`, `fuse_adaptive`, `fuse_lognormal_adaptive`, `fuse_metalog_adapter`; used by `fuse_property.percentile_rasters`, `stage1_fuse_prior_likelihood`. |

##### Texture (compositional) group fusion, raster tier
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `group_members` | N | Returns the ordered member ids of a composition group from `composition_groups[[group]]$members`; errors if missing or fewer than 2 members. | `group, composition_groups` -> character vector | Used by `run_fusion_group`, `run_fusion_multiproperty`. |
| `fuse_texture_group_batch` | N | `terra::app` chunk worker: splits a chunk into sub-chunks (memory is about 6*n_mc doubles per cell) and calls the core per sub-chunk. | `row_mat, clay_id, sand_id, silt_id, prior_z, lik_z, n_mc = 2000, max_cells_per_subchunk = 2000, mukey_prior_texture_samples = NULL` -> matrix nrow x 5 (`mu1, mu2, S11, S12, S22`) | Calls `fuse_texture_group_batch_core`; used by `fuse_texture_group`. |
| `fuse_texture_group_batch_core` | N | Vectorized per-cell ILR fusion: builds normals from lo/p50/hi (sd = (hi-lo)/(2z)), floors draws at 0.01, renormalizes to 100, `ilr_forward`, per-cell mean/covariance, then the closed-form 2x2 precision fusion. Raw-draws mode uses the mukey's real joint (clay, sand, silt) resample for the prior, preserving cross-fraction correlation; last `row_mat` column must be the mukey code. | same as batch, chunk-sized -> matrix ncell x 5 | Calls `ilr_forward`; used by `fuse_texture_group_batch`. |
| `texture_group_percentiles_raster` | N | Draws `n_mc` samples per cell from the fused ILR Normal (2x2 Cholesky), `ilr_inverse` to clay/sand/silt, per-cell `quantile`. Marginal percentiles do not sum to 100. | `ilr_mu_r, ilr_Sigma_r, posterior_probs, n_mc = 2000, max_cells_per_subchunk = 2000` -> `list(clay, sand, silt)` each a named list `"P<pct>"` | Calls `ilr_inverse`; used by `fuse_texture_group`. |
| `fuse_texture_group` | N | Fuses exactly 3 members (clay, sand, silt in configured order) on aligned grids: stack lo/p50/hi per member and side, `terra::app` of the batch worker, point estimate via `ilr_inverse` of the fused mean, percentiles via `texture_group_percentiles_raster`. Fixed 2000 MC draws for the moment estimation. | `fetched` (length-3 list of `list(id, prior, prior_probs, lik, lik_probs)`), `mukey_raster = NULL, mukey_texture_draws = NULL, posterior_probs = NULL, posterior_n_mc = 2000` -> named list by member id, each `list(posterior = list(value, ilr_mu, ilr_Sigma, percentiles), dist = "texture_ilr", route = "closed_form_ilr_group", route_detail = NULL, n_fallback_cells = 0)` | Calls `percentile_index`, `fuse_texture_group_batch`, `texture_group_percentiles_raster`, `ilr_inverse`; used by `stage1_fuse_texture_group_from_fetched`. |

##### Orchestration (fetch, cache, align, fuse)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `resolve_want_raw_draws` | N | Decides raw-draws prior use: "raw_draws" gives TRUE, "percentile" gives FALSE, unset gives TRUE only for dist in auto/normal/beta/gamma/lognormal (not metalog). Evaluated on the configured dist. | `prior_fusion_method, dist` -> logical | Used by `execute_fusion_run`. |
| `align_prior_likelihood` | N | Puts prior and likelihood on one grid. "down": resample prior onto the likelihood grid (bilinear; output at SOLUS 100 m). "up": resample the likelihood onto the prior grid (nearest neighbour; output at SSURGO native grid). | `prior_values, lik_values, resampling = c("down","up")` -> `list(prior_values, lik_values, reference_grid)` | Used by `stage1_fuse_prior_likelihood`, `execute_fusion_run`. |
| `stage1_fuse_prior_likelihood` | N | One non-compositional leaf: align grids, attach the prior's per-unit draws and a nearest-neighbour unit raster when both are given, call `fuse_property_adaptive`. | `property_config, prior, likelihood, unit_raster = NULL, unit_draws = NULL, verbose = TRUE, resampling = c("down","up")` -> list(`prior, likelihood, posterior, dist, dist_source, skew_proxy, route, route_detail, n_fallback_cells`) | Calls `align_prior_likelihood`, `fuse_property_adaptive`; used by `execute_fusion_run`. |
| `run_fusion` | N | One property, one depth window: `execute_fusion_run` with the SSURGO prior and SOLUS likelihood. Delegates to `run_fusion_group` if the property has a `composition_group`. NULL if either side fails. | `aoi_vect, property_config, top_depth, bottom_depth, composition_groups = NULL, property_configs = NULL, parallel = FALSE, n_cores = NULL, seed = NULL, resampling = c("down","up")` -> `soilSIM_fusion` object or NULL | Calls `run_fusion_group`, `execute_fusion_run`, `build_ssurgo_prior_source`, `build_solus_likelihood_source`, `new_soilSIM_fusion`. |
| `stage1_fuse_texture_group_from_fetched` | N | One composition group leaf set: aligns the unit raster when joint draws are given, then calls `fuse_texture_group`. | `fetched, unit_raster = NULL, joint_draws = NULL, reference_grid = fetched[[1]]$lik[[1]]` -> `fuse_texture_group` result | Calls `fuse_texture_group`; used by `execute_fusion_run`. |
| `run_fusion_group` | N | Joint fusion of a composition group's members (texture) through `execute_fusion_run`. Raw draws are used only if a member sets `prior_fusion_method = "raw_draws"`. NULL unless every member has both inputs. | `aoi_vect, group, composition_groups, property_configs, top_depth, bottom_depth, parallel = FALSE, n_cores = NULL, seed = NULL, resampling = c("down","up")` -> plain named list keyed by member id, or NULL | Calls `group_members`, `execute_fusion_run`; used by `run_fusion`. |
| `run_fusion_multiproperty` | N | Batch entry: validates the configs and groups, then one `execute_fusion_run` over every property and depth window. | `aoi_vect, property_configs, depth_windows, composition_groups = NULL, n_mc = 1000, parallel = FALSE, n_cores = NULL, seed = NULL, verbose = FALSE, simplify = FALSE, resampling = c("down","up")` -> `result[[id]][["<top>-<bottom>"]]` (NULL on a failed leaf); whole call NULL if a source cannot serve | Calls `group_members`, `execute_fusion_run`. |
| `execute_fusion_run` | N | The one fusion run behind the three orchestrators: combines any prior source with any likelihood source for several properties, groups and depth windows. Decides raw-draws use, fetches each source at most once, re-fuses every call. | `aoi_vect, configs, depth_windows, prior_source, likelihood_source, groups = list(), seed, resampling, verbose, simplify` -> `result[[id]][["<top>-<bottom>"]]` or NULL | Calls `resolve_fusion_inputs`, `stage1_fuse_prior_likelihood`, `stage1_fuse_texture_group_from_fetched`. |
| `resolve_fusion_inputs` | N | One source's inputs: cached percentiles, else one `source$fetch()` whose results are cached under `source$cache_kind`, keyed by config id and `source$variable()`. Ids needing draws skip the cache read. | `aoi_vect, source, configs, depth_windows, uncached, draws_for, joint` -> `list(percentiles, draws)` or NULL | Calls `build_cache_key`, `cache_get_valid_percentiles`, `cache_set`; used by `execute_fusion_run`. |
| `validate_group_members` | N | Stops when a composition group member has no property config, naming the caller, group and missing ids. | `caller, group, member_ids, property_configs` -> invisible `NULL` or error | Used by `run_fusion_group`, `run_fusion_multiproperty` |
| `build_ssurgo_prior_source` | N | SSURGO as a fusion source: mukey raster plus one simulation per `fetch()`; simulated property is `solus_variable`, else `id`. `cache_kind` encodes `n_mc` and `seed`. | `n_mc = 1000, seed, parallel, n_cores` -> `list(name, cache_kind, variable, has_draws = TRUE, fetch)` | Calls `fetch_ssurgo_mukey_raster`, `simulate_ssurgo_mapunit_draws`, `percentiles_from_draws`, `lookup_mukey_draws`, `lookup_mukey_texture_draws`. |
| `build_solus_likelihood_source` | N | SOLUS100 as a fusion source: batched fetch for several variables, scalar fetch for one, or for any the batch errors on or lacks. No draws; `cache_kind = "solus"`. | none -> `list(name, cache_kind, variable, has_draws = FALSE, fetch)` | Calls `fetch_solus_percentiles_multiproperty`, `fetch_solus_percentiles`. |

##### Per-pixel ensemble bridge and AWC
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `posterior_percentile_probs` | N | Parses a posterior's `percentiles` names (`P<int>`) into ascending probabilities; errors on other names or non-ascending order. | `posterior` -> numeric probs | Used by `remarginalize_ensemble_to_posterior`. |
| `zonal_distribution_from_posterior` | N | Collapses a fused posterior to a per-mukey (low, rep, high) triplet by `terra::zonal(mean)` of three chosen percentile layers, in the shape `observed_data_by_mukey` accepts. Not called by other package code (comparison arm). | `posterior, mukey_raster, probs = c(0.05, 0.5, 0.95)` -> named list by mukey code of `c(low, rep, high)` | Uses `posterior_percentile_probs`. |
| `invert_posterior_cdf_raster` | N | Vectorized piecewise-linear inverse CDF on the posterior percentile knots (constant extrapolation at the ends); a multi-layer `u_ras` inverts a whole realization stack at once. | `pct, post_probs, u_ras` -> SpatRaster (same layer count as `u_ras`) | Used by `remarginalize_ensemble_to_posterior`. |
| `saxton_rawls_raster` | N | terra-native Saxton-Rawls pedotransfer: field capacity and wilting point (volumetric %) from sand, clay, silt, bulk density, rock fragments and organic matter, with clamps and a `wp >= fc` guard. | `sand, clay, silt, db, rfv, om` (rasters) -> `list(fc, wp)` | Shares coefficients with `compute_saxton_rawls` via adapter-ssurgo-infill.R; used by `.awc_block`. |
| `remarginalize_ensemble_to_posterior` | Y | For each property and window in both inputs: per-mukey rank-probabilities u = (rank-0.5)/n_finite, broadcast to pixels with one `terra::subst`, clamped to (0,1), inverted through the pixel's fused posterior CDF. Keeps `n_kept` realizations common to every mukey and window so the rank copula is preserved. | `mukey_ensemble, posterior_by_property_window, n_out = 250, summarize = TRUE, probs = c(0.05, 0.25, 0.5, 0.75, 0.95)` -> `list(percentiles = [[prop]][[window]] P.. rasters` (or `ensemble = ... n_kept-layer stack` if `summarize = FALSE`), `properties, window_names, n_out, n_kept)` | Calls `posterior_percentile_probs`, `invert_posterior_cdf_raster`; used by `remarginalize_awc`/`.awc_block`. |
| `remarginalize_awc` | Y | Per-pixel AWC (cm) distribution: `sum over windows of (fc - wp)/100 * thickness`, clamped at 0, summarized per pixel. Method "saxton_rawls" needs sand_total, silt_total, clay_total, db posteriors (optional soc via `soc_to_om`, rfv); "direct" needs wr_3b and wr_15b. Optional `restriction_depth` truncates window thickness; `tile_rows` processes strips with identical results. | `mukey_ensemble, posterior_by_property_window, method = c("saxton_rawls","direct"), n_out = 250, probs, rock_fragment = TRUE, soc_to_om = 1.724, tile_rows = NULL, restriction_depth = NULL` -> `list(awc_cm = P.. rasters, n_kept, windows_used, n_tiles)` | Calls `.awc_block`; consumes `extract_mukey_joint_ensemble` output and `run_fusion_multiproperty(simplify = TRUE)` posteriors. |
| `.awc_block` | N | Whole-grid (or one strip) AWC core: `remarginalize_ensemble_to_posterior(summarize = FALSE)`, loops windows (skipping windows missing required properties), stops with "no usable window" if none. | `mukey_ensemble, pbpw, n_out, probs, method, soc_to_om = 1.724, restriction_depth = NULL` -> `list(awc_cm, n_kept, windows_used)` | Calls `remarginalize_ensemble_to_posterior`, `saxton_rawls_raster`; used by `remarginalize_awc`. |

##### Constants (internal, `@keywords internal`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION` | N | Grid step (0.1) that `fuse_general_kde` requests from `update_prior` when `grid_resolution = NULL`; about 2.4x faster than 0.01 with mean/var error under 0.02% / 0.12% in profiling. | constant `0.1` | Read by `fuse_general_kde`. |
| `FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS` | N | Winsorize probabilities `c(0.01, 0.99)` passed to `update_prior` only on the raw-draws branch of `fuse_general_kde` (limits outlier-inflated KDE bandwidth). | constant | Read by `fuse_general_kde`. |
| `FUSE_POSTERIOR_DEFAULT_PROBS` | N | Default 9-point posterior percentile set c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99) used by every route; layer names `P1, P5, P10, P25, P50, P75, P90, P95, P99`. | constant | Read by `fuse_general_kde`, `fuse_closed_form`, `fuse_lognormal_adaptive`, `fuse_metalog_adapter`. |

#### Design notes and gotchas
- Routing threshold: `threshold_cells = 80000`. At or below it the per-cell KDE route runs (accurate, slow); above it the closed-form route runs (fast). `threshold_cells = Inf` (used internally by `fuse_lognormal_adaptive`) forces the KDE route; `verbose` messages use `%.0f` and `format()` so `Inf` does not break `sprintf`.
- Two grid resolutions: `update_prior` defaults to 0.01; `fuse_general_kde` uses 0.1 via `FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION` when `grid_resolution = NULL`. Percentiles from the grid are exact only relative to that step.
- `update_prior` percentile names use `paste0("P", round(p*100))`, so `P0.5` and `P1` collide. The percentile lookup is `findInterval(p, cdf) + 1`. Names of posterior layers are NOT zero padded (`P5`), unlike SSURGO input names (`P05`) and SOLUS names (`P025`, `P975`).
- `update_prior` consumes the RNG (`sample`) and sets no seed; the same holds for `fuse_general_kde` and the texture routes. Only `execute_fusion_run` calls `set.seed(seed)` (default `NULL`, stochastic); `build_ssurgo_prior_source` forwards `seed` to `simulate_ssurgo_mapunit_draws`.
- Return shapes of `fuse_property.default` are deliberately different: sample vector for raw vectors, parameter list for parameter lists. `bounds` is accepted but unused there.
- `fuse_beta` and `fuse_gamma` never error when infeasible; they set `feasible = FALSE`. The Normal-moment fallback is implemented by the CALLERS (`fuse_closed_form`, `fuse_one_property_prior`), and the count of fallback cells is `n_fallback_cells` (verbose prints "N cells required fallback").
- `fuse_closed_form` has no branch for an unknown family (returns NULL invisibly); callers `match.arg` first.
- Lognormal: small AOI fuses on raw values through the general KDE route (no log detour); large AOI uses log-space Normal fusion and computes percentiles with `qlnorm` on the log-space parameters (more faithful than the raw-space Normal approximation). `resolve_property_dist` never selects metalog or gamma automatically; they require an explicit `dist`.
- `resolve_property_dist` computes one AOI-wide skew (median of the per-cell proxy) so the family cannot flip between adjacent cells. `bounds` present forces "beta" regardless of skew.
- Metalog: `fuse_metalog_adapter` is always closed form regardless of AOI size, and `metalog_moments_raster` is un-validated glue (roxygen "Known limitation"). Metalog is excluded from the default raw-draws behavior.
- Raw-draws vs percentile prior: `resolve_want_raw_draws` defaults ON for auto/normal/beta/gamma/lognormal, OFF for metalog and for the texture group unless a member sets `prior_fusion_method = "raw_draws"` (then the whole group). Raw draws live only in memory for one call and are never disk cached, so raw-draws fusion forces a fresh simulation even when the `"ssurgo"` percentile cache is warm. The likelihood side never has raw draws.
- Known limitation (roxygen of `update_prior`): for a skewed prior fused with a weak likelihood, the raw-draws posterior mean can be measurably farther from the prior population mean than the percentile-reconstruction route; this comes from the 5-knot linear-CDF reconstruction in `sim_linear_cdf_batch`, not from KDE bandwidth.
- `terra::subst(..., others = NA_real_)` and clamping u to (0,1) after `subst` are load-bearing: terra otherwise leaves the raw mukey code in unmatched or NA-valued cells (`mukey_draws_closed_form_fit_raster`, `remarginalize_ensemble_to_posterior`).
- `terra::app` closures normalize both matrix and bare-vector input (terra probes with a vector) and wrap per-cell work in `tryCatch`; cells with too many NA percentiles degrade to NA rather than aborting the raster.
- Texture: independent per-fraction fusion breaks sum-to-100 (up to about 10.5 percentage points on realistic synthetic data); the joint ILR route sums to `total` by construction for the point estimate and `fuse_texture_group_from_triplets` samples. Per-fraction marginal percentiles from `texture_group_percentiles_raster` do NOT sum to 100. `fuse_texture_group` is fixed at exactly 3 members and members are positional roles; the vectorized core reproduces the original per-cell RNG stream ordering on the default path.
- Cache: disk cache under `tools::R_user_dir("soilSIM","cache")` with TTL `CACHE_TTL_SECONDS` (30 days). Only source inputs are cached, under each source's `cache_kind` (`"ssurgo_n<n_mc>_s<seed>"`, `"solus"`); fused results are not. SpatRasters are wrapped before caching (`wrap_percentile_list`).
- Network side effects: NRCS Soil Data Access (through `fetch_ssurgo_mukey_raster` and the simulation) and `soilDB::fetchSOLUS` (through `fetch_solus_percentiles`). Only `run_fusion*` touch network or disk.
- `run_fusion` simulates only the requested property (plus texture coupling), so a single-property run is statistically equivalent, not bit-identical, to a full-property run, and a map unit with no data for that property can be NA. `posterior_probs`, `n_samples` and `grid_resolution` are not threaded through `run_fusion`, so its posteriors always carry the default `P1..P99`.
- The simulation is skipped only if no property wants raw draws AND every SSURGO percentile needed is cached; per-window draws are released as each window finishes. `run_fusion_multiproperty` defaults `verbose = FALSE` while `run_fusion` prints route messages. Leaves are plain lists (not `soilSIM_fusion`); `run_fusion_group` results are also plain lists.
- `resampling = "up"` yields output at SSURGO's native (finer) grid with roughly (100/native_res)^2 more cells and no gain in SOLUS information. `"down"` blurs the prior into SOLUS 100 m cells.
- Per-pixel bridge approximations (roxygen): the copula is the mukey-level SSURGO/KSSL one; rank (Spearman) correlation is preserved, not Pearson; no horizon push-down; comppct weighting remains mukey-level; pedotransfer error is not propagated. `remarginalize_awc` does not use `compute_aws` or ROSETTA (no network POST).
- AWC details: default organic matter is 2 percent when no `soc` posterior is supplied (`soc` times `soc_to_om`, default 1.724, otherwise), rock fragments default to 0 unless an `rfv` posterior exists (`rock_fragment = FALSE` drops it); with the "direct" method rfv multiplies by (1 - rfv/100). `restriction_depth` NA becomes Inf (no truncation); a window fully below the restriction contributes 0. `saxton_rawls_raster` clamps sand/clay/silt 0-100, db 0.6-2.5, rfv 0-95, om 0.1-50, renormalizes a texture triple whose sum is off by more than 5, clamps fc to 3-65 and wp to 1-45, and sets wp to 0.6*fc when `wp >= fc`.
- `zonal_distribution_from_posterior` is deliberately percentile-based (a point mean would understate uncertainty) and requires 3 ascending `probs` that each equal an existing posterior percentile (no interpolation).

#### Configuration and options read
- No `getOption()` calls, no environment variables, no package-level `config` object. Logging is `cat()` under `verbose` only (no `log_message`).
- `property_config` keys: `id`, `solus_variable` (falls back to `id`), `dist` (normal, beta, gamma, lognormal, metalog or auto), `bounds`, `boundedness` (metalog; default "b"), `auto_skew_threshold` (default 0.15), `composition_group`, `prior_fusion_method` (`raw_draws`, `percentile` or NULL).
- `composition_groups[[group]]$members` (shape of `config$monte_carlo$composition_groups`) and `property_configs[[member_id]]`.
- Constants: `FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION`, `FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS`, `FUSE_POSTERIOR_DEFAULT_PROBS` (this file); `CACHE_TTL_SECONDS` (cache.R); `SOLUS_RESTRICTION_CENSOR_CM` (adapter-solus.R; relevant to the `restriction_depth` raster fed to `remarginalize_awc`).
- The tabular caller `fuse_observed_data_into_priors` (core-montecarlo.R) reads `config$monte_carlo$lh_percentile` and `bayesian_fusion_n_samples`; those keys are read there, not in this file.

#### Handoff contracts
- Scalar tier input: numeric scalars, vectors or SpatRasters of equal length (Tier 1, 2), parameter lists named exactly `mu/sigma`, `alpha/beta` or `shape/rate` (`fuse_distribution`), numeric sample vectors for `update_prior`. Output: parameter lists (plus `feasible` for beta/gamma) or a sample vector; `fuse_texture_group_from_triplets` needs `clay/sand/silt` triplets `c(low, rep, high)` plus `z_*` = qnorm of the upper interval percentile, returning an n x 3 matrix that sums to `total`.
- Raster tier input: named lists of single-layer percentile-value SpatRasters on one shared grid and one shared probability vector (or two, which `align_percentile_probs` reconciles); `property_config` list; for `family = "beta"` `bounds = c(lower, upper)`. For raw draws add `mukey_raster` (categorical, same grid) and `mukey_draws` (a `lookup_mukey_draws` result: named by mukey code). Output of `fuse_property_adaptive`: `posterior` (family params plus `percentiles` named `P1..P99`), `route` (`bayesian_update_general`, `closed_form_normal|beta|gamma|lognormal`, `closed_form_metalog_adapter`), `route_detail`, `n_fallback_cells`, `dist`, `dist_source`, `skew_proxy`.
- Texture group input: `fetched` = list of exactly 3 `list(id, prior, prior_probs, lik, lik_probs)` on one aligned grid. Output: named list keyed by member id, each with `posterior$value` (point estimate), `ilr_mu` (2 layers), `ilr_Sigma` (3 layers), `percentiles`, `dist = "texture_ilr"`.
- Orchestrator input: `aoi_vect` (SpatVector), `property_config`, depth window(s), optional `composition_groups`/`property_configs`. `run_fusion` returns a `soilSIM_fusion` object; `run_fusion_multiproperty` returns `result[[property_id]][["<top>-<bottom>"]]`, usable directly as `posterior_by_property_window` for the bridge when called with `simplify = TRUE` (each leaf `list(percentiles = )`); `run_fusion_group` returns a plain list keyed by member id. NULL signals a failed fetch/simulation.
- Bridge input: `mukey_ensemble` from `extract_mukey_joint_ensemble()` = `list(by_mukey (named by mukey code, each `windows` = named list of n_replicate x n_property matrices), properties, depth_windows, window_names, mukey_raster)` and `posterior_by_property_window[[property]][[window]]` each carrying `$percentiles` named `P<int>` ascending. Output of `remarginalize_ensemble_to_posterior`: `list(percentiles or ensemble, properties, window_names, n_out, n_kept)`; of `remarginalize_awc`: `list(awc_cm, n_kept, windows_used, n_tiles)`.

#### Use cases served
- Fuse two scalar beliefs analytically (Normal, Beta, Gamma, lognormal-via-log-space) with `fuse_normal_normal`, `fuse_beta`, `fuse_gamma`, `convert_*`, `fuse_distribution` (vignette `bayesian-updating.Rmd`).
- Fuse two raw sample sets with no distributional assumption via `update_prior` or `fuse_property` on vectors (`bayesian-updating.Rmd`).
- Joint clay/sand/silt fusion that preserves sum-to-100: `fuse_bivariate_normal`, `fuse_texture_group_from_triplets` (tabular Monte Carlo) or `fuse_texture_group` through `run_fusion_group` (raster) (`bayesian-updating.Rmd`, `raster-fusion-ssurgo-solus.Rmd`).
- Raster-native fusion of two percentile-raster sources with automatic family selection and size-adaptive routing: `fuse_adaptive`, `fuse_property` with `new_percentile_rasters`, `align_percentile_probs`, `resolve_property_dist` (`raster-native-fitting-fusion.Rmd`).
- End-to-end SSURGO prior x SOLUS100 likelihood fusion for an AOI and depth window, with disk caching and optional raw-draws prior: `run_fusion` (`raster-fusion-ssurgo-solus.Rmd`, `raster-native-fitting-fusion.Rmd`).
- Batch fusion of many properties and depth windows from a single simulation: `run_fusion_multiproperty` (`raster-fusion-perpixel-awc.Rmd`).
- Per-pixel posterior ensembles that keep the ensemble's cross-property and cross-depth rank copula, and per-pixel AWC distributions with optional restriction depth and tiling: `remarginalize_ensemble_to_posterior`, `remarginalize_awc` (`raster-fusion-perpixel-awc.Rmd`).


### 4.4 Distribution fitting, ILR/texture, correlations, and the Monte Carlo engine
**Files:** `R/core-distributions.R`, `R/core-correlations.R`, `R/core-montecarlo.R`. **Layer:** core. **Exported:** 19 of 96 functions (17 in the two distribution/correlation files plus `simulate_monte_carlo` and `default_monte_carlo_config`; all other functions are internal helpers).

#### Purpose and role in the package
Soil survey tables (SSURGO horizon records, and any adapter that can produce the same shape) do not give a full distribution for a property; they give three numbers per horizon: a low value (`<prop>_l`), a representative value (`<prop>_r`) and a high value (`<prop>_h`). This area turns each low/representative/high triplet into a fitted probability distribution (the "percentile-triplet" idea: low and high are taken to be the 5th and 95th percentiles by default, `lh_probs = c(0.05, 0.95)`, and the representative value is the median), then draws many realizations from those distributions with property-to-property correlation. It consumes the horizon-level data frame (`cokey`, `hzname`, `hzdepb_r`, `<prop>_l/_r/_h`) prepared by the acquisition/infill area and a config list. It produces a `soilSIM_simulation` object whose `$simulation_data` is a `[horizon, property, realization]` array, which the Gaussian-process depth layer (core-gp.R) and the diagnostics area consume.

Supported distribution families (all evaluated through one dispatcher, `quantile_from_fit()`): `triangular`, `uniform`, `normal`, `lognormal`, `beta` (needs bounds), `metalog` (exact linear-in-parameters metalog, with a piecewise-linear fallback when non-monotonic), `linear_cdf` (piecewise-linear CDF through the three points), plus the selector `"auto"` (bounds given -> beta; else normal for near-symmetric triplets, lognormal for skewed ones).

Sand, silt and clay must sum to 100, so they are not simulated independently. They are moved to isometric log-ratio (ILR) space (`ilr_forward()`: two unconstrained coordinates `ilr1`, `ilr2`), the two coordinates are simulated as ordinary normal properties, and `ilr_inverse()` maps every draw back to a valid composition summing to 100. Correlated draws come from a Gaussian copula per horizon: the correlation matrix is Cholesky-factored, independent normals are multiplied by the factor, converted to correlated uniforms with `pnorm()`, and each property's uniform is pushed through that property's fitted quantile function. Correlation matrices come from the user, from an empirical estimate across horizons, or from a fallback built from KSSL (National Cooperative Soil Survey laboratory) reference correlations stratified by genetic horizon (`classify_genhz()`).

#### Data flow
```
soil_data (cokey, hzname?, genhz?, hzdepb_r, <prop>_l / _r / _h, unsuitable_horizon?)
  simulate_monte_carlo(soil_data, properties, correlation_matrix, n_realizations, simulation_config, ...)
   0  default_monte_carlo_config() -> normalize_monte_carlo_config() -> merge_configurations()
        -> validate_monte_carlo_config()
   1  validate_monte_carlo_inputs()            (if validate_inputs)
   2  resolve_composition_groups()             sandtotal/silttotal/claytotal -> sim_properties with ilr1, ilr2
   3  prepare_simulation_data()                keep suitable, hzdepb_r <= max_depth, has data
   4  prepare_simulation_parameters()          list (one per row) of  prop -> list(family, fit, source)
        ordinary : extract_property_parameters() -> fit_percentile_triplet()
                       [resolve_property_family, fit_normal_triplet, fit_beta_mle_newton,
                        fit_metalog_linear + check_metalog_feasible]
        texture  : estimate_ilr_moments_mc() -> ilr_forward()  => normal fits for ilr1, ilr2 (source "ilr_mc")
   4.5 fuse_observed_data_into_priors()        (only if observed_data / observed_data_by_mukey)
        [fuse_one_property_prior, as_lrh_triplet, fuse_texture_group_from_triplets in core-fusion.R]
   5  configure_correlation_structure()        user matrix | estimate_property_correlations() | identity
        [estimate_correlation_matrix_robust, classify_genhz, build_kssl_fallback_matrix]
        -> ensure_positive_definite_matrix() -> validate_correlation_matrix()
   6  setup_distributions()                    report-only ($distribution_setup)
   7  run_sequential_simulation() | run_parallel_simulation()
        -> simulate_correlated_properties():  chol(R) %*% qnorm(runif) -> pnorm -> quantile_from_fit()
   7.5 restore_composition_properties()        ilr_inverse(): ilr1, ilr2 -> sandtotal, silttotal, claytotal (sum 100)
   8  apply_simulation_constraints()           range -> sum -> relationship -> (physical)
   9  validate_simulation_output()   10 generate_simulation_diagnostics()   11 assess_simulation_quality()
   -> new_soilSIM_simulation(list(simulation_data, original_data, parameters, correlation_structure,
        distribution_setup, validation, diagnostics, quality_assessment, metadata))
```
Stand-alone (not part of `simulate_monte_carlo()`): the percentile-sampling family (`simulate_from_percentiles()` and its `sim_*` methods, used by raster/KDE fusion), `tri_dist()` (used by the profile simulators), and `simulate_component_compositions_batch()` (unused side pipeline).

#### Function reference

##### Entry points and configuration
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_monte_carlo` | Y | Master pipeline: validates inputs, fits per-horizon distributions, builds a correlation structure, draws correlated realizations, restores texture, applies constraints and computes diagnostics. Errors if both `observed_data` and `observed_data_by_mukey` are supplied. | `soil_data`, `properties`, `correlation_matrix = NULL`, `n_realizations = 1000`, `simulation_config = list()`, `validate_inputs = TRUE`, `parallel = FALSE`, `seed = NULL`, `observed_data`, `observed_data_by_mukey`, `verbose` -> `soilSIM_simulation` list (`simulation_data` array, `original_data`, `parameters`, `correlation_structure`, `distribution_setup`, `validation`, `diagnostics`, `quality_assessment`, `metadata`) | Calls every stage above, `new_soilSIM_simulation`. Used by core-gp.R (one cokey at a time). |
| `default_monte_carlo_config` | Y | Returns the full default config (`default_config("full")` with `$monte_carlo` deep-merged with the engine defaults listed under Configuration). | `verbose` -> nested config list | Calls `default_config`, `merge_configurations_safe`. Used by `simulate_monte_carlo`, core-gp.R. |
| `normalize_monte_carlo_config` | N | Accepts a flat or nested user config; wraps a flat config under `monte_carlo` when any of its names is a known monte_carlo key. | `simulation_config`, `default_config`, `verbose` -> nested config | Used by `simulate_monte_carlo`. |
| `merge_configurations_safe` | N | `tryCatch` wrapper around `merge_configurations()` with a manual two-level merge fallback; on error returns `new_config`. | `base_config`, `new_config` -> merged list | Used by `default_monte_carlo_config`. |
| `validate_monte_carlo_config` | N | Validates the merged config (distribution type, ranges, choices, optional vertical-correlation keys) using `validate_parameters()` in non-strict mode. | `config`, `n_realizations`, `verbose` -> list(`valid`, `errors`, `warnings`, `corrected_parameters`) | Calls `validate_parameters`. Used by `simulate_monte_carlo`. |

##### Percentile-triplet fitting and quantile dispatch (core-distributions.R)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fit_percentile_triplet` | Y | Master fitter: turns one low/representative/high triplet into a fitted distribution for the requested family. Non-finite input gives `valid = FALSE`; a zero-width triplet (`l == h`, incl. `(0,0,0)`) becomes a degenerate triangular that always draws `r`; `"auto"` resolves the family; lognormal with any value <= 0 falls back to normal. | `l`, `r`, `h`, `family`, `lh_probs = c(0.05, 0.95)`, `bounds = NULL`, `boundedness` -> `list(family, fit, valid)` | Calls `resolve_property_family`, `fit_normal_triplet`, `fit_beta_mle_newton`, `fit_metalog_linear`, `check_metalog_feasible`. Used by `extract_property_parameters`. |
| `quantile_from_fit` | Y | Master evaluator: family-aware inverse CDF. Lognormal is `exp()` of the normal quantile; beta is rescaled to `[lower, upper]`; metalog uses the feasibility fallback. Returns all-`NA` for a `NULL` fit or unknown family. | `u` (probabilities), `family`, `fit` -> numeric vector length `length(u)` | Calls `quantile_triangular`, `quantile_normal`, `quantile_beta`, `quantile_linear_cdf`, `quantile_metalog_linear_fallback`. Used by `simulate_correlated_properties`, `fuse_one_property_prior`, diagnostics-checks.R. |
| `resolve_property_family` | Y | Chooses a family from the triplet's skew proxy `((h-r)-(r-l))/(h-l)`: bounds supplied -> `"beta"`; else `"normal"` if `abs(skew) < skew_threshold`; else `"lognormal"`. Never returns metalog. | `l`, `r`, `h`, `bounds = NULL`, `skew_threshold = 0.15` -> `list(family, skew_proxy)` | Used by `fit_percentile_triplet` (`family = "auto"`). |
| `fit_normal_triplet` | Y | Closed-form normal: mean = median, `sd = (p_hi_val - p_lo_val) / (qnorm(p_hi) - qnorm(p_lo))`. Uses only the median and the spread, so an asymmetric triplet does not reproduce its low/high. | `p_lo_val`, `p50_val`, `p_hi_val`, `p_lo`, `p_hi` -> `list(mean, sd)` | Used by `fit_percentile_triplet` (also on `log()` values for lognormal). |
| `quantile_normal` | Y | Normal quantile from a fit list. | `fit` (`mean`, `sd`), `q` -> numeric | Used by `quantile_from_fit`. |
| `fit_beta_mom` | N | Method-of-moments beta shape estimates on `[0,1]`. | `mean`, `var` -> `list(shape1, shape2)` | Used by `fit_beta_mle_newton` (Newton seed). |
| `fit_beta_mle_newton` | Y | Rescales the triplet values to `[0,1]` by `bounds`, seeds from moments, and runs a fixed number of Newton-Raphson steps on the beta MLE (treating the values as a sample; no convergence check; shapes floored). An MLE approximation, not exact quantile matching. | `values`, `bounds`, `n_iter = 15`, `eps = 1e-6` -> `list(shape1, shape2)` | Calls `fit_beta_mom`. Used by `fit_percentile_triplet`. |
| `fit_beta_mle_newton_vec` | N | Row-wise version of the same Newton update for a matrix of values (one row per horizon). Not called anywhere in the package. | `value_matrix`, `bounds`, `n_iter`, `eps` -> data frame `shape1`, `shape2` | None (unused). |
| `quantile_beta` | Y | Beta quantile on `[0,1]`; the caller rescales to raw units. | `fit` (`shape1`, `shape2`), `q` -> numeric in `[0,1]` | Used by `quantile_from_fit`. |
| `quantile_linear_cdf` | Y | Piecewise-linear inverse CDF through `(probs, values)` knots; exact at knots, tails clamped (no extrapolation). | `probs`, `values`, `q` -> numeric | Used by `quantile_from_fit`, `quantile_metalog_linear_fallback`. |
| `quantile_triangular` | Y | Closed-form triangular inverse CDF (min, mode, max are the 0, mode and 1 quantiles, so the 5/95 quantiles are not l/h). Degenerate width returns the mode. | `fit` (`min`, `mode`, `max`), `q` -> numeric | Used by `quantile_from_fit`. |
| `tri_dist` | N | Random triangular draws via `runif`; returns `NaN` for invalid or infinite parameters. Uses the global RNG. | `n = 1`, `a = 0`, `b = 1`, `c = (a+b)/2` -> numeric length `n` | Used by core-simulation.R. |
| `metalog_basis_matrix` | N | Builds the metalog basis matrix (`length(y) x term`) from probabilities. | `y`, `term` -> matrix | Used by `fit_metalog_linear`, `quantile_metalog_linear`, core-distributions-raster.R. |
| `metalog_to_z` | N | Maps a bounded variable to the unconstrained metalog scale (`u`, `sl`, `su`, `b`). | `x`, `bounds`, `boundedness` -> numeric | Used by `fit_metalog_linear`; raster twin. |
| `metalog_from_z` | N | Inverse of `metalog_to_z`. | `z`, `bounds`, `boundedness` -> numeric | Used by `quantile_metalog_linear`; raster twin. |
| `fit_metalog_linear` | Y | Fits an exactly interpolating metalog with `term` = number of interior percentiles by solving a linear system (no optimization); a singular basis errors. | `interior_values`, `interior_probs`, `bounds = NULL`, `boundedness = "u"` -> `list(a, term, bounds, boundedness)` | Calls `metalog_basis_matrix`, `metalog_to_z`. Used by `fit_percentile_triplet`. |
| `quantile_metalog_linear` | Y | Evaluates the fitted metalog quantile function at probabilities `q`. | `fit`, `q` -> numeric | Calls `metalog_basis_matrix`, `metalog_from_z`. Used by `check_metalog_feasible`, `quantile_metalog_linear_fallback`. |
| `check_metalog_feasible` | N | Probe for a non-monotonic quantile function on a probability grid; returns `TRUE` when infeasible (a probe, not a proof). | `fit`, `y_grid = seq(0.02, 0.98, by = 0.02)` -> logical | Used by `fit_percentile_triplet`. |
| `quantile_metalog_linear_fallback` | N | Uses the piecewise-linear CDF when the metalog is infeasible, else the metalog quantile. | `fit`, `infeasible`, `full_probs`, `full_values`, `q` -> numeric | Used by `quantile_from_fit`. |
| `validate_fit_parameters` | N | Structural and range checks per family (metalog only checks field completeness, not feasibility). | `family`, `fit` -> `list(valid, message)` | Used by `validate_distribution_parameters`. |

##### ILR transform and texture composition groups
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `ilr_forward` | Y | Isometric log-ratio of a 3-part composition: `z1 = sqrt(2/3) log(clay/sqrt(sand*silt))`, `z2 = sqrt(1/2) log(sand/silt)`. Same formula as `compositions::ilr()` (external; not a dependency). The names are positional roles, not identities. | `clay`, `sand`, `silt` (positive) -> 2-column matrix `z1`, `z2` | Used by `estimate_ilr_moments_mc`, core-fusion.R, core-simulation.R, statistics.R. |
| `ilr_inverse` | Y | Inverse ILR through a softmax closure; every row is in `[0, total]` and sums to `total`. | `z1`, `z2`, `total = 100` -> 3-column matrix `clay`, `sand`, `silt` (role columns) | Used by `restore_composition_properties`, `sample_ilr_posterior`, core-fusion.R, core-simulation.R. |
| `estimate_ilr_moments_mc` | N | For one horizon, simulates each fraction as a clamped normal (`sd = (high - low)/(2z)`), closes each draw to sum 100, ILR-transforms and returns the empirical mean and 2x2 covariance. Uses the global RNG. | nine `low_/rep_/high_` values for clay, sand, silt, `z`, `n_mc = 2000` -> `list(mu, Sigma)` | Calls `ilr_forward`. Used by `prepare_simulation_parameters`, `fuse_texture_group_from_triplets`. |
| `sample_ilr_posterior` | N | Draws from a bivariate normal in ILR space (Cholesky of `Sigma`, shift by `mu`) and maps back to compositions. | `mu`, `Sigma`, `n = 1000`, `total = 100` -> `n x 3` matrix (clay, sand, silt roles) | Calls `ilr_inverse`. Used by `fuse_texture_group_from_triplets` (core-fusion.R). |
| `resolve_composition_groups` | N | Reads `config$monte_carlo$composition_groups`; when ALL members of a group are in `properties`, replaces them (at the first member's position) with the pseudo names and marks the group active; a partial group logs a warning and stays inactive. | `properties`, `config` -> `list(sim_properties, groups)`, each group `list(members, pseudo, active)` | Used by `simulate_monte_carlo`. |
| `restore_composition_properties` | N | Converts simulated `ilr1`/`ilr2` back to sand, silt and clay realizations (`total` fixed at 100), assigning columns to `members[1..3]` by position; horizons with NA ilr draws yield NA. Returns the array unchanged when no group is active. | `simulation_results`, `sim_properties`, `properties`, `groups` -> `[horizon, property, realization]` array over the original `properties` | Calls `ilr_inverse`. Used by `simulate_monte_carlo`. |

##### Matrix utilities and correlation estimation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `ensure_positive_definite_matrix` | Y | Repairs a correlation matrix by flooring small eigenvalues, reconstructing and rescaling to unit diagonal; restores dimnames. Non-square/non-matrix input is returned unchanged. | `matrix`, `min_eigenvalue = 1e-6` -> matrix | Used by `simulate_correlated_properties`, `configure_correlation_structure`, `build_kssl_fallback_matrix`, core-gp.R, core-simulation.R. |
| `validate_correlation_matrix` | Y | Reports the first failure of: not a matrix, not square, wrong dimension, diagonal not 1 (1e-10), smallest eigenvalue <= 0. Does not check symmetry or dimnames. | `corr_matrix`, `properties` -> `list(valid, message)` | Used by `simulate_correlated_properties`, `configure_correlation_structure`, `validate_monte_carlo_inputs`, statistics.R. |
| `estimate_correlation_matrix_robust` | N | Estimates a correlation matrix from a data frame: Pearson (`Hmisc::rcorr`) per group when a group has more than `min_group_n` complete rows, repaired for symmetry/positive-definiteness (`Matrix::nearPD` if `chol` fails); groups too small use supplied fallback matrices; survivors are averaged weighted by `n_obs`. | `data`, `group_var = NULL`, `min_group_n = 5`, `global_fallback`, `group_fallback_matrices`, `global_fallback_method` -> `list(matrix, method, n_obs)` | Used by `estimate_property_correlations`. |
| `estimate_property_correlations` | N | Builds a horizon-by-property table of representative values from the fitted parameters and estimates their correlation, grouped by genetic horizon when available; with `correlation_fallback = "kssl_global"` it derives the genhz from `hzname` and supplies KSSL fallback matrices. | `simulation_params`, `properties`, `config`, `simulation_data` -> `list(valid = TRUE, correlation_matrix, info = list(method, n_obs))` | Calls `classify_genhz`, `build_kssl_fallback_matrix`, `estimate_correlation_matrix_robust`. Used by `configure_correlation_structure`. |
| `configure_correlation_structure` | N | Chooses the correlation matrix (user-provided, estimated, or identity), sets dimnames, repairs it, and records statistics and a final validation. A user matrix is not reordered and must already be in `properties` order. | `simulation_params`, `properties`, `correlation_matrix = NULL`, `config`, `simulation_data` -> `list(matrix, method, properties, validation, statistics, estimation_info?)` | Calls `estimate_property_correlations`, `ensure_positive_definite_matrix`, `calculate_matrix_statistics`, `validate_correlation_matrix`. Used by `simulate_monte_carlo`. |
| `calculate_matrix_statistics` | N | Eigenvalues, condition number (largest/smallest eigenvalue > 1e-12) and determinant of a matrix. | `matrix` -> list(`eigenvalues`, `condition_number`, `determinant`) | Used by `configure_correlation_structure`. |

##### KSSL reference correlations (core-correlations.R)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `classify_genhz` | Y | Maps horizon designations to generalized horizons `O/A/E/B/C/Cr/R` (uppercase, trim, strip leading lithologic digits, first matching prefix in order CR, R, O, A, E, B, C); `NA` stays `NA`. | `hzname` -> character vector | Used by `estimate_property_correlations`, adapter-ssurgo-acquire.R, adapter-ssurgo-simulate.R, core-simulation.R. |
| `build_kssl_fallback_matrix` | N | Builds a correlation matrix for `properties` from the KSSL reference matrices: identity overlaid with the principal submatrix of the mapped properties (unmapped properties stay independent); `genhz = NULL` averages all six matrices. Returns `NULL` for an unknown genhz or fewer than 2 mapped properties. | `properties`, `genhz = NULL` -> square matrix dimnamed by `properties` or `NULL` | Calls `.kssl_property_matrices`, `ensure_positive_definite_matrix`. Used by `estimate_property_correlations`, adapter-ssurgo-simulate.R. |
| `.kssl_property_matrices` | N | Internal accessor for the stored list of six 9x9 property correlation matrices (keys O, A, E, B, C, Cr; rows `db, wr_3b, wr_15b, ph, cec, soc, rfv, ilr1, ilr2`) held in `R/sysdata.rda`. | none -> named list of matrices | Used by `build_kssl_fallback_matrix`, adapter-ssurgo-simulate.R. |
| `.kssl_texture_matrices` | N | Internal accessor for the stored list of seven 3x3 texture correlation matrices (includes key R). | none -> named list of matrices | Used by adapter-ssurgo-simulate.R (passed to the profile simulator). |

##### Correlated simulation core (core-montecarlo.R)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_correlated_properties` | N | Gaussian-copula draw: per horizon, `chol(R) %*% qnorm(runif)`, back to uniforms with `pnorm`, then each property through `quantile_from_fit(u, family, fit)`. Missing-parameter properties get `NA`. An invalid matrix falls back to identity with a warning. | `simulation_params`, `correlation_matrix`, `n_realizations`, `properties`, `config`, `verbose` -> array `[horizon, property, realization]` | Calls `ensure_positive_definite_matrix`, `validate_correlation_matrix`, `quantile_from_fit`, `validate_simulated_array`. Used by `run_sequential_simulation`, `run_parallel_simulation`. |
| `run_sequential_simulation` | N | Runs `simulate_correlated_properties()` in the current process (`distribution_setup` is unused). | `simulation_params`, `distribution_setup`, `correlation_config`, `n_realizations`, `properties`, `config` -> array | Used by `simulate_monte_carlo`, `run_parallel_simulation` (fallback). |
| `run_parallel_simulation` | N | Splits `n_realizations` into near-equal chunks over `config$monte_carlo$n_cores` (default cores - 1), runs each chunk through `run_parallel_lapply` with `future_seed = TRUE`, and concatenates along the realization dimension; failure falls back to the sequential result. | same as sequential -> array | Calls `simulate_correlated_properties`, `run_parallel_lapply`, `run_sequential_simulation`. Used by `simulate_monte_carlo`. |
| `setup_distributions` | N | Builds a per-horizon/property registry of distribution configs plus summaries and validation, for reporting only; the simulation itself uses `simulation_params` directly. | `simulation_params`, `properties`, `config` -> list(`distributions`, `summary_stats`, `validation_results`, `configuration`) | Calls `validate_distribution_parameters`, `create_distribution_config`, `create_fallback_distribution`, `summarize_distributions`, `validate_distribution_setup`. Used by `simulate_monte_carlo`. |
| `validate_distribution_parameters` | N | Thin wrapper that validates one property's fit via `validate_fit_parameters()`. | `parameters`, `distribution_type`, `property_name` -> `list(valid, message)` | Calls `validate_fit_parameters`. Used by `setup_distributions`. |
| `create_distribution_config` | N | Packages a validated fit into a distribution-config list. | `parameters`, `distribution_type`, `property_name`, `validation` -> `list(parameters, family, property_name, valid)` | Used by `setup_distributions`. |
| `create_fallback_distribution` | N | Builds a triangular `+/-20%` placeholder marked `valid = FALSE`, `source = "fallback"`. | `property_name`, `representative_value`, `distribution_type` -> list | Used by `setup_distributions`. |
| `summarize_distributions` | N | Counts total/valid distributions and per-family counts. | `distributions`, `properties`, `distribution_type` -> list | Used by `setup_distributions`. |
| `validate_distribution_setup` | N | Reports valid vs total distributions and the validity rate. | `distributions`, `properties`, `config` -> list | Used by `setup_distributions`. |
| `validate_simulated_array` | N | Finite-value statistics of the simulated array (log-only check). | `simulated_values`, `properties`, `config` -> list(`finite_rate`, `total_values`, `finite_values`) | Used by `simulate_correlated_properties`. |

##### Parameter extraction and data preparation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `prepare_simulation_data` | N | Filters horizons: computes `unsuitable_horizon` only if the column is absent, drops unsuitable rows, keeps `hzdepb_r <= max_depth`, and requires at least one non-NA `_r` value among the real properties. | `soil_data`, `properties`, `config`, `composition_plan` -> filtered data frame | Calls `is_unsuitable`, `check_property_data_availability`, `resolve_real_properties`. Used by `simulate_monte_carlo`. |
| `resolve_real_properties` | N | Expands active-group pseudo names to their real member properties. | `properties`, `composition_plan` -> unique character vector | Used by `prepare_simulation_data`. |
| `check_property_data_availability` | N | Logical row mask: at least one non-NA `_r` value for the properties. | `soil_data`, `properties`, `config` -> logical vector | Used by `prepare_simulation_data`. |
| `prepare_simulation_parameters` | N | Builds one named list per horizon row of `list(family, fit, source)` per property: ordinary properties via `extract_property_parameters()`; active texture groups via `estimate_ilr_moments_mc()` at `z = qnorm(lh_percentile[2])`, keeping only ilr means and marginal SDs as normal fits. Horizons without all three finite texture triplets get no ilr entries. | `simulation_data`, `properties`, `config`, `composition_plan` -> list of lists | Calls `extract_property_parameters`, `estimate_ilr_moments_mc`, `summarize_parameter_extraction`. Used by `simulate_monte_carlo`. |
| `extract_property_parameters` | N | Fits one property in one horizon: family from `property_distributions[[prop]]`, else `distribution_type`, else triangular; all of l/r/h finite -> `fit_percentile_triplet()`; only `r` finite -> triangular `r +/- 20%`; no `r` -> invalid. | `horizon_data`, `property_name`, `config`, `verbose` -> `list(valid, parameters = list(family, fit, source))` | Calls `fit_percentile_triplet`. Used by `prepare_simulation_parameters`. |
| `summarize_parameter_extraction` | N | Per-property counts of complete, estimated (sources `estimated`, `ilr_mc`) and missing horizons, and the coverage rate. | `simulation_params`, `properties`, `n_horizons` -> list per property | Used by `prepare_simulation_parameters`. |
| `check_data_sufficiency` | N | Checks that enough properties have at least `min_data_points` finite `_r` values (overall: at least half the properties, minimum 1). | `soil_data`, `properties`, `config` -> `list(sufficient, message, details)` | Used by `validate_monte_carlo_inputs`. |

##### Observed-data fusion wiring
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fuse_observed_data_into_priors` | N | Replaces per-horizon prior fits with Bayesian posteriors from observed data. Texture (needs sandtotal, silttotal, claytotal all observed) is fused in ILR space and stored as normal `ilr1`/`ilr2` with source `ilr_mc_posterior`; ordinary properties go through `fuse_one_property_prior()`; `observed_data_by_mukey` recurses per mukey. | `simulation_params`, `simulation_data`, `sim_properties`, `properties`, `observed_data`, `composition_plan`, `config`, `observed_data_by_mukey` -> updated `simulation_params` | Calls `as_lrh_triplet`, `fuse_one_property_prior`, `fuse_texture_group_from_triplets`. Used by `simulate_monte_carlo`. |
| `as_lrh_triplet` | N | Reduces observed input (named low/rep/high or l/r/h, unnamed length-3, or a raw sample via empirical quantiles) to an unnamed `c(low, rep, high)`. | `x`, `lh_probs = c(0.05, 0.95)` -> numeric length 3 | Used by `fuse_observed_data_into_priors`. |
| `fuse_one_property_prior` | N | Fuses one horizon's prior fit with a likelihood: vector likelihood via sampling and `fuse_property()` (stored as `linear_cdf`), otherwise closed-form for normal, lognormal, beta; other prior families warn and are skipped (`NULL`). | `prior`, `likelihood`, `is_vector_likelihood`, `n_samples`, `supported_closed_form`, `prop`, `horizon_index` -> new `list(family, fit, source)` or `NULL` | Calls `quantile_from_fit`, `fuse_property`, `fuse_normal_normal`, `fuse_beta`, `convert_normal_to_lognormal`. Used by `fuse_observed_data_into_priors`. |

##### Constraints, validation and quality
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `apply_simulation_constraints` | N | Applies range, sum, relationship and (opt-in) physical constraints in that order; attaches a `constraint_summary` attribute. | `simulation_results`, `properties`, `config`, `composition_plan` -> array with attribute | Calls `get_constraint_rules` and the four appliers. Used by `simulate_monte_carlo`. |
| `get_constraint_rules` | N | Assembles the rule sets; physical rules only when `apply_physical_constraints` is TRUE. | `properties`, `config`, `composition_plan` -> list of rule sets | Used by `apply_simulation_constraints`. |
| `get_range_constraints` | N | Hard limits: sand/silt/clay `[0,100]`, `dbovendry` `[0.3,3.0]`, `ph1to1h2o` and `phh2o` `[2.5,11.0]`. | `properties` -> list | Used by `get_constraint_rules`. |
| `get_sum_constraints` | N | Texture sum-to-100 rule when at least two of sand/clay/silt are present; `NULL` when the ILR texture group is active (already closed). | `properties`, `composition_plan` -> list or `NULL` | Used by `get_constraint_rules`. |
| `get_relationship_constraints` | N | Ordering rule `wfifteenbar <= wthirdbar` when both present. | `properties` -> list or `NULL` | Used by `get_constraint_rules`. |
| `get_physical_constraints` | N | Wider physical bounds (partdensity, cec7, cec82, ecec, om, oc, rfv, fragvol, wthirdbar, wfifteenbar, awc). | `properties` -> list | Used by `get_constraint_rules`. |
| `apply_range_constraints_batch` | N | Clamps values into range limits with `pmax`/`pmin`, counting adjustments. | `results`, `constraints`, `properties` -> `list(data, summary)` | Used by `apply_simulation_constraints`. |
| `apply_sum_constraints` | N | Rescales each horizon-realization cell proportionally so the group sums to `target_sum` (when sum > 0 and off by > 0.01). | `results`, `constraints`, `properties` -> `list(data, summary)` | Used by `apply_simulation_constraints`. |
| `apply_relationship_constraints` | N | Clips the lower property down to the upper property's value where the ordering is violated. | `results`, `constraints`, `properties` -> `list(data, summary)` | Used by `apply_simulation_constraints`. |
| `apply_physical_constraints` | N | Clamps values to the physical bounds. | `results`, `constraints`, `properties` -> `list(data, summary)` | Used by `apply_simulation_constraints`. |
| `validate_monte_carlo_inputs` | N | Pre-run validation: realization count in `[1, 100000]`, data quality, property names (synonyms), user matrix validity (warning only), data sufficiency. Validates the ORIGINAL `properties`. | `soil_data`, `properties`, `correlation_matrix`, `n_realizations`, `config` -> list(`valid`, `errors`, `warnings`, `data_validation`, `property_validation`, `parameter_validation`) | Calls `validate_parameters`, `validate_data_quality`, `validate_properties_with_synonyms`, `validate_correlation_matrix`, `check_data_sufficiency`. Used by `simulate_monte_carlo`. |
| `validate_simulation_output` | N | Post-run validation: per-property finite rate and outlier rate (IQR method), overall success rate vs `min_success_rate`. | `simulation_results`, `properties`, `config` -> list(`valid`, `success_rate`, `property_validation`, `quality_metrics`, `issues`) | Calls `analyze_property_simulation_quality`, `calculate_simulation_quality_metrics`, `detect_outliers`. Used by `simulate_monte_carlo`. |
| `analyze_property_simulation_quality` | N | Finite counts, success rate, mean, SD and range for one property's simulated values. | `prop_values`, `prop_name`, `config` -> list | Used by `validate_simulation_output`. |
| `calculate_simulation_quality_metrics` | N | Per-property finite and outlier rates and an overall quality (finite minus outlier, clamped to `[0,1]`). | `simulation_results`, `properties`, `config` -> list | Used by `validate_simulation_output`. |
| `generate_simulation_diagnostics` | N | Simulated vs original per-property mean/SD plus the correlation method used. Original values come from a column named exactly like the property, so they are often `NA` for `<prop>_r`-only data. | `original_data`, `simulation_results`, `properties`, `correlation_config`, `config` -> list | Used by `simulate_monte_carlo`, diagnostics.R. |
| `assess_simulation_quality` | N | Composite quality score from data quality, constraint satisfaction and statistical consistency, with recommendations. | `simulation_results`, `diagnostics`, `output_validation`, `config` -> list(`overall_quality_score`, `component_scores`, `recommendations`) | Used by `simulate_monte_carlo`. |

##### Arbitrary-percentile sampling (core-distributions.R)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_from_percentiles` | N | Draws `n` samples from a one-row data frame of `P<num>` percentile columns by the chosen method (`linear_cdf`, `spline`, `kde`, `beta`, `normal`); extra arguments are filtered per method. Uses the global RNG. | `quantile_df`, `method`, `percentile_cols = c("P0","P5","P50","P95","P100")`, `n = 1000`, `bounds` -> numeric length `n` | Calls `extract_percentile_pairs` and the `sim_*` functions. Used by `compare_percentile_methods`, `generate_inverse_cdf_distribution`, `validate_percentile_methods_synthetic`, core-fusion.R. |
| `extract_percentile_pairs` | N | Pulls sorted valid `(probs, values)` from `P<num>` columns (drops `NA` and the `-1` sentinel); errors with fewer than 2 valid. | `quantile_df`, `percentile_cols` -> `list(probs, values)` | Used by `simulate_from_percentiles`, core-fusion.R. |
| `sim_linear_cdf` | N | Piecewise-linear inverse-CDF sampling (`approxfun`, tails clamped). | `probs`, `values`, `n` -> numeric | Used by `simulate_from_percentiles`. |
| `sim_linear_cdf_batch` | N | Batched version for many rows sharing one `probs` vector; statistically but not RNG-stream equivalent to per-row sampling. | `probs`, `values_mat`, `n` -> matrix `nrow x n` | Used by core-fusion.R (`fuse_general_kde`). |
| `sim_spline` | N | Monotone Hyman/Fritsch-Carlson spline inverse CDF, padded at P0/P100 with `bounds` or +/-5% of range. | `probs`, `values`, `n`, `bounds` -> numeric | Used by `simulate_from_percentiles`. |
| `sim_kde` | N | Kernel-density sampling seeded with truncated normals around each percentile (needs `truncnorm`); the slowest method. | `probs`, `values`, `n`, `sample_size = 10000` -> numeric | Used by `simulate_from_percentiles`. |
| `sim_beta` | N | Fits a beta to the rescaled percentile values (needs `fitdistrplus`, `bounds` and >= 3 values) and samples it. | `probs`, `values`, `n`, `bounds` -> numeric | Used by `simulate_from_percentiles`. |
| `sim_normal` | N | Normal sampler using the median and the widest interior percentile pair for SD (needs P50 and >= 2 other interior percentiles). | `probs`, `values`, `n` -> numeric | Used by `simulate_from_percentiles`. |
| `generate_inverse_cdf_distribution` | N | Convenience wrapper: `simulate_from_percentiles(method = "linear_cdf")`. No callers in the package. | `quantile_df`, `percentile_cols`, `n = 1000` -> numeric | Calls `simulate_from_percentiles`. |
| `compare_percentile_methods` | Y | Runs several sampling methods on the same percentile row and returns samples and summary statistics; a failed method warns and yields `NA`. | `quantile_df`, `methods = c("linear_cdf","spline","kde")`, `percentile_cols`, `n = 1000`, `bounds` -> `list(samples, summary)` | Calls `simulate_from_percentiles`, `compute_summary_statistics`. |
| `compute_summary_statistics` | N | One-row summary: `Num`, `Mean`, `STD`, `CV (%)`, `Median`, `MAD`, `Min`, `Max`, `Var`, `Quart1`, `Quart3`, `SE`, `P10`..`P90`. Not `na.rm`. | `data`, `percentile_probs = seq(0.1, 0.9, by = 0.1)` -> one-row data frame | Used by `compare_percentile_methods`. |
| `validate_percentile_methods_synthetic` | N | Benchmark: compares sampling methods against a known true distribution over repetitions (KS statistic, mean and SD relative error). No package callers. | `true_rng`, `percentile_probs`, `methods`, `n_true = 5000`, `n_sim = 1000`, `n_reps = 20`, `bounds` -> data frame `method`, `ks_stat`, `mean_rel_err`, `sd_rel_err` | Calls `simulate_from_percentiles`. |

##### Component-composition side pipeline (unused by the engine)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_component_compositions_batch` | N | Simulates SSURGO component percentages (`comppct_l/_r/_h`) so each realization sums to 100. Independent of the horizon-property engine and not called anywhere in the package. | `component_data`, `n_realizations = 1000`, `config`, `verbose` -> list(`realizations`, `component_data`, `quality_metrics`, `validation`, `constraints_applied`, `metadata`) | Calls the six helpers below. |
| `validate_component_data` | N | Requires a non-empty data frame with a non-all-NA `comppct_r`. | `component_data` -> `list(valid, message)` | Used by `simulate_component_compositions_batch`. |
| `extract_component_parameters` | N | Triangular parameters from one component row; missing `l`/`h` = `r -/+ RANGE_FALLBACK_HALFWIDTH` (2); missing `r` gives `(0, 10, 20)`. | `component_row`, `config` -> `list(min, mode, max)` | Used by `simulate_component_compositions_batch`. |
| `generate_component_values` | N | Placeholder: uniform draws between `min` and `max` regardless of `distribution_type`. | `parameters`, `n_realizations`, `distribution_type` -> numeric | Used by `simulate_component_compositions_batch`. |
| `normalize_component_realizations` | N | Rescales each realization to `target_sum`; `method` is ignored. | `component_realizations`, `target_sum`, `method` -> matrix | Used by `simulate_component_compositions_batch`. |
| `apply_composition_constraints` | N | Clamps normalized realizations to `constraints$min` / `$max`. | `normalized_realizations`, `constraints` -> matrix | Used by `simulate_component_compositions_batch`. |
| `assess_component_quality` | N | Quality score `max(0, 1 - mean relative error)` against original percentages. | `original_data`, `simulated_data`, `config` -> `list(overall_quality, mean_relative_error)` | Used by `simulate_component_compositions_batch`. |

#### Design notes and gotchas
- Family travels with the fit: `simulate_correlated_properties()` calls `quantile_from_fit(u, params$family, params$fit)` and never re-reads `distribution_type`; that key is only the fallback family in `extract_property_parameters()` and a label in `setup_distributions()`.
- Fits are not exact quantile matches for every family. `fit_normal_triplet()` uses only the median and spread; `fit_beta_mle_newton()` treats the three values as a sample; triangular min/max are the 0 and 1 quantiles, not the 5th and 95th. Only `linear_cdf` and `metalog` interpolate the three points exactly.
- Zero-width triplets (`l == h`, including exact `(0,0,0)` rock fragments) become a degenerate triangular that always returns `r`, whatever family was requested. Lognormal with any value <= 0 silently becomes normal. `beta` needs `bounds` or `fit_percentile_triplet()` errors (caught in `prepare_simulation_parameters()`, logged at DEBUG, property left absent).
- `distribution_type = "auto"` resolves per horizon and property; a `property_distributions[[prop]]$bounds` entry makes it beta.
- Texture: sand, silt, clay require all three finite l/r/h in a horizon; otherwise that horizon's texture is `NA` for all realizations while its other properties still simulate (typical for organic horizons). The ilr1/ilr2 off-diagonal covariance from `estimate_ilr_moments_mc()` is deliberately dropped: only marginal means/SDs are used and the copula owns ilr1-ilr2 correlation. The sum-to-100 constraint is skipped for an active group.
- A user `correlation_matrix` together with an active texture group deactivates the group (with a warning): sand/silt/clay are then drawn independently and rescaled by the sum constraint. The matrix must be over the original property names in `properties` order.
- `auto_correlation` defaults to FALSE (independent properties). Estimated correlations use one representative value per horizon, so they need more than 5 complete rows per group (`min_group_n` is fixed at 5); otherwise pooled, KSSL or identity fallback applies. Fusion runs before correlation configuration, so estimated correlations reflect fused parameters.
- Correlation is within a horizon only: a fresh `runif` matrix is drawn per horizon, so there is no depth-to-depth dependence here; vertical structure is added by the GP layer (`vertical_correlation_method`).
- RNG: `set.seed(seed)` mutates and does not restore the global stream; `estimate_ilr_moments_mc()`, `tri_dist()`, KDE fusion and `simulate_from_percentiles()` all use the global RNG. The parallel path uses `future` L'Ecuyer streams, so it is statistically, not numerically, equal to sequential; it needs an installed and attached soilSIM (multisession workers) and is used only when `parallel = TRUE` and `n_realizations > parallel_threshold` (1000).
- `setup_distributions()` output is report-only; fallback distributions never affect draws (and `create_fallback_distribution()` is fed `params$mode`, which is `NULL` for `list(family, fit, source)` parameters).
- `prepare_simulation_data()` honors a pre-existing `unsuitable_horizon` column; when computing it here `is_unsuitable()` uses the default `exclude_organic = FALSE`.
- Config toggles `apply_range_constraints`, `apply_sum_constraints`, `apply_relationship_constraints`, `use_robust_methods`, `preserve_correlations`, `minimum_observations` exist in defaults but are not read here; range/sum/relationship constraints are always applied, and only `apply_physical_constraints` gates a rule set.
- `validate_correlation_matrix()` is strict (smallest eigenvalue <= 0 is invalid); the KSSL texture matrices for E/Cr/R are exactly singular, so consumers repair them with `ensure_positive_definite_matrix()` first. `ensure_positive_definite_matrix()` is not called by `estimate_correlation_matrix_robust()` (which uses its own `chol`/`nearPD` repair).
- KSSL name map: `om` maps to the KSSL `soc` column (fit on organic-matter data); `ilr1`/`ilr2` map only makes sense for the default texture `members` order (clay, sand, silt). Five names (`caco3`, `ec`, `ecec`, `gypsum`, `sar`) have no matrix rows and stay independent. `.kssl_property_name_map` is an internal constant (named character vector) in core-correlations.R.
- `fit_beta_mle_newton_vec()`, `generate_inverse_cdf_distribution()`, `validate_percentile_methods_synthetic()` and `simulate_component_compositions_batch()` have no in-package callers. `generate_component_values()` is a `runif` placeholder.
- Documentation nit (per the inventory): `normalize_monte_carlo_config()` wraps a flat config that mixes monte_carlo keys with other-section keys entirely under `monte_carlo`.

#### Configuration and options read
- `config$monte_carlo$`: `distribution_type` ("triangular"), `lh_percentile` (`c(0.05, 0.95)`), `property_distributions` (`list()`; per property `family`, `bounds`, `lh_percentile`), `composition_groups` (texture: members `c("claytotal","sandtotal","silttotal")`, pseudo `c("ilr1","ilr2")`), `max_depth` (250, via `DEFAULT_MAX_DEPTH_CM`), `auto_correlation` (FALSE), `correlation_fallback` ("identity" or "kssl_global"), `parallel_threshold` (1000), `min_quality_score` (0.6), `min_success_rate` (0.8), `outlier_threshold` (2.5), `max_outlier_rate` (0.1), `min_data_points` (5), `error_recovery_action` ("warn"), `strict_property_validation` (FALSE), `strict_unsuitability` (FALSE), `apply_physical_constraints` (FALSE), `normalization_method` ("proportional"), `composition_constraints` (NULL), `quality_thresholds` (list of four rates).
- Optional keys absent from defaults: `n_cores` (default `detectCores() - 1`), `bayesian_fusion_n_samples` (default 1000), `parallel`.
- Validated here but consumed elsewhere (core-gp.R): `vertical_correlation_method` ("joint_copula" or "gp_quantile_retrofit"), `vertical_correlation_gating` (FALSE).
- Options: `getOption("ssurgo.verbose", FALSE)` is the default of every `verbose` argument; `soil_workflow_log_config` is set and restored by `set_verbose_logging()` / `setup_logging()`.
- Constants: `DEFAULT_MAX_DEPTH_CM`, `RANGE_FALLBACK_HALFWIDTH` (constants.R). Data objects `kssl_property_matrices`, `kssl_texture_matrices` from `R/sysdata.rda`.

#### Handoff contracts
- Upstream must supply to `simulate_monte_carlo()`: `soil_data` data frame with `cokey` and, per property, numeric `<prop>_l`, `<prop>_r`, `<prop>_h` (missing `_l`/`_h` degrade to a triangular around `_r`); `hzdepb_r` (depth filter); optionally `hzname` or `genhz` (correlation grouping), `unsuitable_horizon`, and `mukey` (needed for `observed_data_by_mukey`). `properties` is a character vector of soilSIM names (synonyms validated). `correlation_matrix`, if given, is a square matrix in `properties` order. `observed_data` and `observed_data_by_mukey` are mutually exclusive.
- Returned: a `soilSIM_simulation` list. `$simulation_data` is a numeric array with dimnames `horizon` (1..H, row order of `$original_data`), `property` (the ORIGINAL properties, texture restored), `realization` (1..N), carrying attribute `constraint_summary`. `$parameters` is one list per horizon of `prop -> list(family, fit, source)` (possibly fused; ilr entries named `ilr1`, `ilr2`). `$correlation_structure` has `matrix`, `method`, `properties`, `validation`, `statistics`. `$metadata` has `properties`, `n_realizations`, `n_horizons`, `max_depth`, `processing_time`, `parallel`, `seed`, `timestamp`, `config_used`, `success_rate`.
- Family-level contract: any fitted distribution is `list(family, fit)`; evaluate with `quantile_from_fit(u, family, fit)`. Fits by family: `triangular` (`min`, `mode`, `max`), `uniform` (`min`, `max`), `normal` (`mean`, `sd`), `lognormal` (`mean`, `sd` on the log scale), `beta` (`shape1`, `shape2`, `lower`, `upper`), `metalog` (`a`, `term`, `bounds`, `boundedness`, `infeasible`, `fallback_probs`, `fallback_values`), `linear_cdf` (`probs`, `values`).
- ILR contract: `ilr_forward(clay, sand, silt)` and `ilr_inverse(z1, z2, total)` use positional role names; the real mapping is `composition_groups$texture$members` (role 1 = sand, 2 = silt, 3 = clay by default).
- Correlation-matrix consumers (core-gp.R, core-simulation.R, statistics.R) call `ensure_positive_definite_matrix()` and `validate_correlation_matrix()`; `build_kssl_fallback_matrix()` returns `NULL` (not an error) when it cannot map properties.

#### Use cases served
- Fit a distribution to one low/representative/high triplet under any family and compare them: `fit_percentile_triplet()`, `quantile_from_fit()`, `resolve_property_family()` (vignette `distribution-fitting-correlations.Rmd`).
- Run a correlated Monte Carlo over SSURGO horizons for sand/silt/clay, bulk density and other properties, with texture kept closed at 100: `simulate_monte_carlo()` with `default_monte_carlo_config()` (vignette `getting-started-monte-carlo.Rmd`).
- Move compositions to and from ILR space, e.g. for statistics or fusion: `ilr_forward()`, `ilr_inverse()` (`distribution-fitting-correlations.Rmd`).
- Supply, estimate or fall back to a correlation structure by genetic horizon: `classify_genhz()`, `configure_correlation_structure()` via `auto_correlation` and `correlation_fallback = "kssl_global"`; repair a matrix with `ensure_positive_definite_matrix()` and check it with `validate_correlation_matrix()`.
- Fuse observed data into the priors during simulation: `simulate_monte_carlo(observed_data = ..., observed_data_by_mukey = ...)` (see `bayesian-updating.Rmd`).
- Compare percentile-sampling methods for an arbitrary set of percentile columns: `compare_percentile_methods()` (`distribution-fitting-correlations.Rmd`).
- Feed the simulated array to depth-aware GP modeling: output of `simulate_monte_carlo()` into core-gp.R (`gp-modeling-multivariate-adjustment.Rmd`).


### 4.5 Gaussian-process depth-trend modeling and multivariate depth adjustment
**Files:** `R/core-gp.R` (one file; two help-topic anchors `gp_modeling` and `multivariate_adjustment`). **Layer:** model (statistical modeling on top of the core Monte Carlo output). **Exported:** 13 of 76 functions.

#### Purpose and role in the package
This area does two jobs. First, it fits Gaussian-process (GP) models of how a soil property changes with depth: either regional "NRCS" models trained on many SSURGO component-horizon rows and stratified by soil group (series, taxonomic class, particle size, ..., with hierarchical fallback to coarser groups), or small local models fitted on the horizons of a single component (cokey). Second, it takes long-format Monte Carlo realizations (one row per horizon x simulation, from the core Monte Carlo engine) and imposes a realistic vertical structure on them: the mean of every property is pulled toward the GP depth trend, and depth-to-depth correlation is added while the within-depth correlation between properties (clay vs. sand vs. pH ...) is kept.

Upstream it consumes `nrcs_combined_data` (component x horizon rows) for training, and per-cokey simulation data frames with `cokey`, `hzdept_r`, `simulation_number` and property columns for adjustment. Downstream it hands back the same data frame with adjusted property columns, which the SSURGO simulation adapter passes on to summarizing and validation. In the production SSURGO pipeline only the local path is used: `simulate_ssurgo_mapunit_draws()` -> `maybe_adjust_soil_data_depth_trend()` -> `adjust_one_cokey_depth_trend()` -> `apply_local_gp_adjustments()`. The regional-model fitting functions and the whole-dataset integrator are user-driven and have no in-package caller.

Statistical ideas. (1) Each GP is a one-dimensional `GPfit` model on depth min-max scaled to [0,1]; predictions clamp to [0,1], so depths outside the training range extrapolate flat. (2) The default vertical-correlation method, `"joint_copula"`, draws depth correlation and property correlation together from a Kronecker-separable Gaussian sample (`Z = L_depth Eps t(L_prop)`), maps it through the normal CDF, and reads values off the empirical quantiles of the original draws. The depth kernel is exponential or Matern with a length-scale reused from the fitted GP. (3) The alternative `"gp_quantile_retrofit"` scales each realization by the GP mean ratio between successive depths and rank-remaps, so each realization keeps its surface rank at every depth (documented side effect: near-perfect depth correlation at all distances).

#### Data flow
```
TRAINING (user driven)
nrcs_combined_data (cokey, hzdept_r/hzdepb_r, comp/taxonomy cols, raw property cols)
  -> prepare_nrcs_training_data()
       validate_data_quality -> standardize_property_names -> is_unsuitable(strict_mode=TRUE)
       -> [select_optimal_grouping() -> create_test_grouping()]  (grouping_strategy == "auto")
       -> depth reconciliation -> safe_coalesce (8 std cols) -> create_soil_groups()
       -> generate_gp_processing_summary()
     => data frame + clay_pct, sand_pct, silt_pct, pH, organic_matter, bulk_density, cec, awc,
        depth_midpoint, soil_group
  -> fit_depth_gp_models()
       per property: apply_hierarchical_grouping() (adds final_group)
       per final_group: fit_individual_gp_model()
          -> optimize_gp_hyperparameters() -> k_fold_gp_cv() -> GPfit::GP_fit()  [or plain GP_fit]
          -> calculate_model_diagnostics()
       -> create_model_summary() -> new_soilSIM_gp_models() [R/classes.R]
     => "soilSIM_gp_models": $<prop>$models[[group]] = list(gp_model, depth_scaling, training_data, ...)
  -> validate_gp_models() | export_gp_models() / load_gp_models() | match_soils_to_gp_models()

APPLICATION (per cokey; three tiers, see below)
simulation rows (cokey, hzdept_r, simulation_number, props)
  tier 3  apply_depth_gp_to_simulation() -> process_cokeys_parallel()/_sequential() -> process_single_cokey()
  tier 2  apply_nrcs_trend_adjustments()   |   apply_local_gp_adjustments()
            (get_nrcs_gp_predictions)            (fit_local_gp_models -> generate_local_predictions
                                                  -> apply_local_depth_trends)
  tier 1  apply_gp_depth_trends(cokey_data, gp_predictions, properties, config, gp_models)
            convert_to_property_matrices()  ->  [depth x sim] matrix per property
            preserve_correlations && >= 2 props:
              "joint_copula" (default): preserve_correlation_structure_joint()
                  R_prop = cor(surface draws) -> ensure_positive_definite_matrix
                  length_scale = mean(extract_depth_length_scale(gp_models[[p]]))
                  R_depth = build_depth_correlation_kernel()
                  Z = sample_joint_depth_property_copula() -> apply_copula_to_marginals()
              any other string ("gp_quantile_retrofit"): preserve_correlation_structure()
                  calculate_safe_gp_ratio / apply_quantile_adjustment / correct_distribution_shape
            else: apply_individual_adjustments()
            -> convert_to_long_format() -> merge_adjusted_data()  => cokey_data (same rows)
```

**The three-tier apply_* hierarchy.**
- Tier 1, `apply_gp_depth_trends()` (exported): the single mechanical dispatch point. It does not know where the GP means come from; it is handed `gp_predictions` (named list of per-depth GP means) and optionally the fitted `gp_models` (used only for the copula length-scale). It reshapes, chooses the correlation method from `config`, applies it and merges back.
- Tier 2, per-cokey "source of the trend": `apply_nrcs_trend_adjustments()` (exported; predictions from a regional NRCS model group, falling back to the cokey's own per-depth means) and `apply_local_gp_adjustments()` (exported; fits fresh local GPs on the cokey's horizons). Both end by calling tier 1.
- Tier 3, `apply_depth_gp_to_simulation()` (internal): whole-dataset driver. Splits a simulation data frame by cokey, runs tier 2 per cokey (optionally in parallel) according to `integration_method` (`"nrcs_gp"`, `"local_gp"`, `"hybrid"`), then reassembles and validates.
- Wrappers `apply_nrcs_gp_adjustments_with_correlations()` and `apply_local_gp_adjustments_with_correlations()` are thin tier-2 adapters used by the single-cokey convenience path.

#### Function reference

##### Training-data preparation and grouping
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `prepare_nrcs_training_data` | Y | Cleans combined component+horizon rows into a GP training set: standardizes names, drops unsuitable horizons, reconciles depths, coalesces synonym columns into 8 standard property columns, assigns `soil_group`, drops NA/"unknown"/small groups. | `nrcs_combined_data`, `grouping_strategy = "auto"`, `min_profiles_per_group = 3`, `min_observations_per_group = 15`, `target_min_groups = 3`, `max_depth = DEFAULT_MAX_DEPTH_CM` (250) -> data frame arranged by `cokey`, `hzdept_r` | Calls `validate_data_quality`, `standardize_property_names`, `is_unsuitable`, `select_optimal_grouping`, `safe_coalesce`, `create_soil_groups`, `generate_gp_processing_summary`. No in-package caller (user entry). |
| `select_optimal_grouping` | Y | Picks the finest grouping strategy (series -> class -> particle size -> great group -> suborder -> order -> none) that gives at least `target_groups` adequate groups (>= `min_profiles` cokeys, >= `min_obs` rows, depth range >= 20 cm). | `data`, `min_profiles`, `min_obs`, `target_groups` -> single strategy name string | Calls `create_test_grouping`. Used by `prepare_nrcs_training_data`. |
| `validate_training_groups` | N | Adequacy report on grouped training data: per-group profiles/observations/depth range, plus per-property coverage and recommendations. | `processed_data`, `properties`, `min_profiles = 3`, `min_observations = 15` -> list `overall_adequacy`, `group_validation`, `property_coverage`, `recommendations` | No caller in `R/` (user/diagnostic use). |
| `create_soil_groups` | N | Assigns the `soil_group` column from the chosen taxonomy column ("unknown" when NA; `"none"` -> `"all_soils"`; missing column falls back to compname, then taxclname). | `data`, `strategy` -> data with `soil_group` | Used by `prepare_nrcs_training_data`. |
| `generate_gp_processing_summary` | N | Logging only: top groups by observation count and property availability. | `processed_data`, `grouping_strategy` -> invisible/last log value | Used by `prepare_nrcs_training_data`. |
| `create_test_grouping` | N | Adds a `test_group` column for one candidate strategy so `select_optimal_grouping` can score it. Unknown strategy or missing column gives an empty `data.frame()`. | `data`, `strategy` -> data frame | Used by `select_optimal_grouping`. |

##### NRCS / regional GP model fitting
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fit_depth_gp_models` | Y | Master fitter. For each requested property present, assigns a final group with hierarchical fallback, fits one GP per group under `tryCatch` (failed groups are skipped with a warning), and collects models, grouping summary and diagnostics. | `processed_nrcs_data`, `properties = c("clay_pct","sand_pct","pH","organic_matter")`, `min_profiles_per_group = 3`, `min_observations_per_group = 15`, `optimize_hyperparameters = TRUE` -> `soilSIM_gp_models` list (one entry per property plus `model_summary`) | Calls `apply_hierarchical_grouping`, `fit_individual_gp_model`, `create_model_summary`, `new_soilSIM_gp_models` (R/classes.R). No in-package caller. |
| `fit_individual_gp_model` | Y | Fits one 1-D GP of a property vs. depth for one group: averages to a mean per depth, min-max scales depth, fits (with CV correlation selection when requested), computes diagnostics. Returns `NULL` if < 3 depth points, zero variance or zero depth range, or on error. | `data`, `property`, `optimize_hyperparameters = TRUE`, `gp_control = c(20, 10, 2)` -> `NULL` or `list(model = list(gp_model, depth_scaling, training_data, n_training_points, property), diagnostics)` | Calls `optimize_gp_hyperparameters`, `calculate_model_diagnostics`, `GPfit::GP_fit`. Used by `fit_depth_gp_models`. |
| `apply_hierarchical_grouping` | N | Assigns `final_group` per property: inadequate `soil_group`s fall back stepwise via the row's particle size, great group, suborder, order, then `"fallback_general"`; any still-inadequate group is merged into `"general_pool"`. | `data`, `property`, `min_profiles`, `min_obs` -> data with `final_group` | Used by `fit_depth_gp_models`. |
| `create_model_summary` | N | Builds the `model_summary` entry: properties modeled, total model count, timestamp, training-data summary. | `gp_models`, `processed_nrcs_data` -> list | Used by `fit_depth_gp_models`. |
| `optimize_gp_hyperparameters` | N | Chooses among three correlation families (exponential power 1.95, Matern nu 1.5, Matern nu 2.5) by k-fold CV RMSE, then refits the winner on all data. CV runs only when `n >= 2 * effective folds`; otherwise one baseline fit. Attaches attribute `cv_results`. | `X`, `Y`, `n_folds = 5`, `gp_control = c(20, 10, 2)` -> `"GP"` object (about 16 `GP_fit` calls) | Calls `k_fold_gp_cv`, `GPfit::GP_fit`. Used by `fit_individual_gp_model`. |
| `k_fold_gp_cv` | N | K-fold cross-validated RMSE per candidate correlation spec; fold ids from unseeded `sample()`; failed folds are skipped. | `X`, `Y`, `n_folds`, `corr_candidates`, `gp_control` -> `list(mean_rmse_by_candidate, folds)` | Used by `optimize_gp_hyperparameters` and `perform_gp_cross_validation` (diagnostics-checks.R). |
| `calculate_model_diagnostics` | N | Training-set diagnostics for one fitted GP: point counts, depth and value ranges, training RMSE, log-likelihood (NA if absent). Errors give a warning and NA values. | `gp_model`, `training_data`, `property` -> list | Used by `fit_individual_gp_model` and diagnostics-checks.R. |

##### Local per-component GP fitting
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fit_local_gp_models` | N | Fits one GP per property to a single cokey's own per-depth means (needs >= 3 depth means and positive variance per property). | `cokey_data`, `properties`, `config = NULL` (only defaulted), `gp_control = c(20, 10, 2)` -> named list of models (same shape as the `model` element of `fit_individual_gp_model`) | Calls `aggregate_property_by_depth`, `fit_local_gp_model_single`. Used by `apply_local_gp_adjustments`. |
| `aggregate_property_by_depth` | N | Mean of one property by `hzdept_r` (`mean_val`, `n_obs`), non-finite means dropped; `NULL` on error. | `cokey_data`, `prop` -> tibble/data frame or `NULL` | Used by `fit_local_gp_models`. |
| `fit_local_gp_model_single` | N | Scales depth to [0,1] and fits one `GPfit::GP_fit`; `NULL` when the depth range is 0. | `agg_data`, `prop`, `gp_control` -> `list(gp_model, depth_scaling, training_data, n_training_points, property)` or `NULL` | Used by `fit_local_gp_models`. |
| `generate_local_predictions` | N | Predicts every local model at the cokey's unique depths and drops failed predictions. | `local_gp_models`, `unique_depths` -> named list of numeric vectors | Calls `predict_gp_depth_trends`. Used by `apply_local_gp_adjustments`. |
| `get_local_property_means` | N | Fallback trend: the cokey's own mean of a property per depth; linear `approx()` on index when depth counts differ, overall mean on error. | `cokey_data`, `prop`, `unique_depths` -> numeric vector | Used by `get_nrcs_gp_predictions`. |

##### Prediction and length-scale extraction
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `predict_gp_depth_trends` | Y | Predicts the fitted mean of one leaf GP model at new depths, scaling by the stored `depth_scaling` and clamping to [0,1]. Mean only, no variance. | `gp_model_info` (list with `gp_model`, `depth_scaling`), `new_depths` -> numeric vector; all `NA` for an invalid model or on error | Calls `GPfit::predict.GP`. Used by `generate_local_predictions`, `get_nrcs_gp_predictions`, `extract_nrcs_depth_trends`, `validate_gp_models`, `adjust_simulation_depthwise`, `predict.soilSIM_gp_models` (R/classes.R), diagnostics.R, diagnostics-checks.R. |
| `extract_depth_length_scale` | Y | Converts a fitted GPfit correlation function into a length-scale in depth units: the distance at which correlation falls to `target_corr` (solved by `uniroot`), times `depth_scaling$range`. | `gp_model_list` (leaf list or raw `"GP"`), `depth_scaling = NULL`, `target_corr = exp(-1)` -> numeric scalar; `NA_real_` if the model lacks `beta`/`correlation_param` or root finding fails | Calls `GPfit::corr_matrix`. Used by `preserve_correlation_structure_joint`. |
| `extract_nrcs_depth_trends` | N | Tabulates predicted trend curves for every group of every stratified property. | `gp_models`, `properties`, `depths = seq(0, 200, by = 10)` -> data frame `depth, predicted_value, group, property` | Calls `predict_gp_depth_trends`. No in-package caller. |

##### Matching cokeys to regional model groups
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `match_soils_to_gp_models` | N | Maps simulated cokeys to a GP model group name for one property using taxonomy columns; non-stratified property sets return `"pooled_model"`. A `matching_strategy` other than `"exact_cokey"` leaves all groups `NA`. | `simulated_cokeys`, `nrcs_combined_data`, `gp_models`, `property = "clay_pct"`, `matching_strategy = "exact_cokey"` -> data frame `sim_cokey`, `gp_model_group` | Calls `apply_matching_hierarchy`. No in-package caller. |
| `apply_matching_hierarchy` | N | Fills `gp_model_group` in priority order: compname, taxclname, fallback_particle/grtgroup/suborder/order, `"fallback_general"`, `"general_pool"`, else the first available group (never leaves NA). | `cokey_to_model_map`, `available_groups` -> map with `gp_model_group` | Used by `match_soils_to_gp_models`. |
| `match_simulations_to_nrcs_models` | N | Looks up one cokey's model group in `cokey_mapping$gp_model_group`, using `fallback_group` (`"general_pool"`) for NULL mapping, no match or NA. | `cokey`, `cokey_mapping`, `fallback_group = "general_pool"` -> single string | Used by `process_single_cokey`. |
| `get_nrcs_property_mapping` | N | Hard-coded proxy table from simulation property names to the four NRCS model names (silt uses the sand model, bulk density the clay model, CEC/SOC/OM/water retention the organic-matter model). | none -> named list | Used by `apply_nrcs_trend_adjustments`. |
| `get_nrcs_gp_predictions` | N | Per property: predicts the mapped stratified model of the cokey's group at the cokey's depths, or falls back to the cokey's own per-depth means. | `gp_models`, `available_properties`, `property_mapping`, `model_group`, `unique_depths`, `cokey_data` -> named list of numeric vectors | Calls `predict_gp_depth_trends`, `get_local_property_means`. Used by `apply_nrcs_trend_adjustments`. |

##### Depth adjustment: the three-tier apply_* hierarchy
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `apply_gp_depth_trends` | Y | Tier 1 dispatcher. Filters to valid depths, converts to `[depth x sim]` matrices, picks the correlation method (`config$monte_carlo$vertical_correlation_method %\|\|% "joint_copula"`), applies it, converts back and merges into the original rows. Returns `cokey_data` unchanged on any early exit (< 2 rows, < 2 unique depths, no `simulation_number`, no property in both `properties` and `names(gp_predictions)`, conversion failure); adjustment errors keep the original matrices. | `cokey_data`, `gp_predictions`, `properties`, `preserve_correlations = TRUE`, `primary_property = NULL`, `config = NULL`, `gp_models = NULL` -> `cokey_data` with adjusted property columns, same rows/order | Calls `convert_to_property_matrices`, `preserve_correlation_structure_joint`, `preserve_correlation_structure`, `apply_individual_adjustments`, `convert_to_long_format`, `merge_adjusted_data`. Used by `apply_nrcs_trend_adjustments`, `apply_local_depth_trends`. |
| `apply_nrcs_trend_adjustments` | Y | Tier 2, regional source. Maps simulation property names to NRCS model names, gets the group's predictions at the cokey's depths (local means when no model), collects the fitted leaf models keyed by simulation property, and calls tier 1. Returns the data unchanged if no property maps, < 2 unique depths or no predictions. | `cokey_data`, `gp_models`, `model_group`, `properties`, `preserve_correlations = TRUE`, `config = NULL` -> adjusted `cokey_data` | Calls `get_nrcs_property_mapping`, `get_nrcs_gp_predictions`, `apply_gp_depth_trends`. Used by `process_single_cokey`, `apply_nrcs_gp_adjustments_with_correlations`. |
| `apply_local_gp_adjustments` | Y | Tier 2, local source. Needs `>= min_depths` unique non-NA `hzdept_r` (else returns unchanged), fits local GPs, predicts them at the cokey's depths and applies tier 1. `config = NULL` becomes `default_config("validation")`. | `cokey_data`, `properties`, `preserve_correlations = TRUE`, `min_depths = 3`, `config = NULL`, `gp_control = c(20, 10, 2)` -> adjusted `cokey_data` | Calls `fit_local_gp_models`, `generate_local_predictions`, `apply_local_depth_trends`. Used by `adjust_one_cokey_depth_trend` (adapter-ssurgo-simulate.R, `min_depths = 2`), `process_single_cokey`, `apply_local_gp_adjustments_with_correlations`. |
| `apply_local_depth_trends` | N | Wraps tier 1 in `tryCatch` for the local path, passing the local models so the copula can reuse their length-scales. `unique_depths` is unused. | `cokey_data`, `local_predictions`, `unique_depths`, `preserve_correlations`, `config`, `gp_models` -> adjusted `cokey_data` (original on error) | Calls `apply_gp_depth_trends`. Used by `apply_local_gp_adjustments`. |
| `apply_depth_gp_to_simulation` | N | Tier 3 driver. Applies GP depth adjustment to every cokey of a simulation result with `integration_method` `"nrcs_gp"`, `"local_gp"` or `"hybrid"` (hybrid: local step runs on the NRCS-adjusted data). Sequential or parallel; validates and packages the result. Stops if no cokey succeeds. | `simulation_results` (needs `$simulation_data` long frame), `gp_models = NULL`, `cokey_mapping = NULL`, `integration_method = "hybrid"`, `preserve_correlations = TRUE`, `properties = NULL`, `parallel = FALSE`, `n_cores = NULL`, `config = NULL` -> list `integrated_data`, `original_simulation_data`, `integration_metadata`, `validation_results`, `original_metadata` (+ attributes `success_rate`, `processing_time`, `validation_passed`) | Calls `default_config`, `validate_parameters`, `validate_data_quality`, `detect_simulation_properties`, `process_cokeys_parallel`, `process_cokeys_sequential`, `combine_and_validate_results`, `validate_integration_results`, `create_integration_results`. No in-package caller. |
| `apply_nrcs_gp_adjustments_with_correlations` | N | Thin wrapper: infers the property columns and calls the NRCS adjustment; returns data unchanged (warning) if there are no numeric property columns. Does not pass `config`. | `simulation_data`, `nrcs_gp_models`, `model_group`, `preserve_correlations = TRUE` -> adjusted data | Calls `infer_simulation_properties`, `apply_nrcs_trend_adjustments`. Used by `simulate_soil_properties`. |
| `apply_local_gp_adjustments_with_correlations` | N | Thin wrapper: infers properties and calls the local adjustment. Does not pass `config`. | `simulation_data`, `preserve_correlations = TRUE` -> adjusted data | Calls `infer_simulation_properties`, `apply_local_gp_adjustments`. Used by `simulate_soil_properties`. |

##### Copula / joint depth-property adjustment (default method)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `preserve_correlation_structure_joint` | N | The `"joint_copula"` method. Builds `R_prop` from the correlation of the surface-depth draws (positive-definite repaired), a depth kernel whose length-scale is the mean of the GP length-scales (fallbacks: depth range, then 1), samples the joint copula and maps to marginals. Sampling or mapping failure returns the unadjusted matrices. | `property_matrices`, `gp_predictions`, `depths`, `primary_property` (unused), `gp_models = NULL`, `boundary_distinctness = NULL`, `kernel = c("exponential","matern")` -> named list of adjusted matrices | Calls `extract_depth_length_scale`, `build_depth_correlation_kernel`, `sample_joint_depth_property_copula`, `apply_copula_to_marginals`, `ensure_positive_definite_matrix`. Used by `apply_gp_depth_trends`. |
| `build_depth_correlation_kernel` | N | Builds the n x n depth correlation matrix: `exp(-d/length_scale)` or Matern(nu) via `besselK`. Optional discontinuity gating multiplies in a compounding gate per horizon boundary from `boundary_distinctness`. Non-finite/non-positive `length_scale` gives identity; result is made positive definite. | `depths`, `length_scale`, `kernel`, `nu = 1.5`, `boundary_distinctness = NULL`, `distinctness_range = c(min = 1, max = 10)`, `min_gate_weight = 0.05` -> correlation matrix | Calls `ensure_positive_definite_matrix`. Used by `preserve_correlation_structure_joint`. |
| `restore_depth_spread` | N | After the adjustment, gives each depth its own starting compositions back, matched to the adjusted ordering, plus the change in medians. | `adjusted`, `start` (two-column matrices), `depth` -> matrix | Used by `apply_local_gp_adjustments`. |
| `sample_joint_depth_property_copula` | N | Draws standard-normal `n_depths x k x n_sims` arrays with Kronecker structure `Z = L_depth Eps t(L_prop)` (Cholesky factors). Calls `set.seed(seed)` only if `seed` is non-NULL. | `R_depth`, `R_prop`, `n_sims`, `seed = NULL` -> 3-d array | Used by `preserve_correlation_structure_joint` (never passes `seed`). |
| `apply_copula_to_marginals` | N | Gaussian-copula mapping: optionally re-centers each depth's draws on the GP mean, then `u = pnorm(Z)` and empirical quantiles of the draws. Zero variance leaves values unchanged. | `Z`, `property_matrices`, `gp_predictions = NULL` -> named list of `n_depths x n_sims` matrices | Used by `preserve_correlation_structure_joint`. |

##### Quantile-retrofit and independent adjustment (alternative / fallback methods)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `preserve_correlation_structure` | N | The `"gp_quantile_retrofit"` method: from the surface quantiles, at each deeper depth scales the previous adjusted values by the clamped GP ratio and rank-remaps. Returns input unchanged (warning) for < 2 depths, < 1 simulation or ECDF failure. | `property_matrices`, `gp_predictions`, `depths`, `primary_property` -> named list of adjusted matrices | Calls `calculate_safe_gp_ratio`, `apply_quantile_adjustment`, `correct_distribution_shape`. Used by `apply_gp_depth_trends`. |
| `calculate_safe_gp_ratio` | N | `gp_means[i] / gp_means[i-1]` clamped to [0.1, 10]; 1 if either is NA or the previous is 0. | `gp_means`, `i` -> numeric scalar | Used by `preserve_correlation_structure`. |
| `apply_quantile_adjustment` | N | Computes `quantile(curr, ref) + (prev * ratio - quantile(curr, ref))`, which cancels algebraically to `prev * ratio`; returns `curr_values` on error. `n_sims` unused. | `reference_quantiles`, `curr_values`, `prev_values`, `gp_ratio`, `n_sims` -> numeric vector | Used by `preserve_correlation_structure`. |
| `correct_distribution_shape` | N | Rank-remaps adjusted values onto the current depth's own empirical distribution (returns `curr_values` if too few values, zero variance or error). | `curr_values`, `adjusted_curr` -> numeric vector | Used by `preserve_correlation_structure`. |
| `apply_individual_adjustments` | N | Independent per-property scaling: `adjusted[i, ] = adjusted[i-1, ] * clamp(ratio, 0.1, 10)`; no rank step, no cross-property link. Used when `preserve_correlations = FALSE`, or when there is nothing to reorder (one draw, or one property under `"gp_quantile_retrofit"`). | `property_matrices`, `gp_predictions`, `depths` (unused) -> named list of matrices | Used by `apply_gp_depth_trends`. |
| `adjust_simulation_depthwise` | Y | Matrix-form entry: adjusts a named list of `[depth x sim]` matrices toward GP means with its own inlined quantile-retrofit loop (no [0.1, 10] clamp), then logs the cross-property correlation change at the first 5 depths. | `simulated_list`, `gp_models`, `depths`, `primary_property = NULL` -> named list of adjusted matrices | Calls `predict_gp_depth_trends`. No in-package caller. |

##### Reshaping and merging
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `convert_to_property_matrices` | Y | Long rows to one `[depth x simulation]` matrix per property (vectorized `match()` on the depth/simulation key; first match wins); keeps a property only if it has at least one non-NA cell. | `simulation_data`, `properties`, `unique_depths`, `sim_numbers` -> named list of matrices | Used by `apply_gp_depth_trends`. |
| `convert_to_long_format` | N | Matrices back to a long data frame over the depth x simulation grid, copying metadata columns (`cokey`, `compname`, `mukey`, `hzdept_r`, `hzdepb_r`, `simulation_number`, `unique_id`) from the first matching original row. | `adjusted_matrices`, `unique_depths`, `sim_numbers`, `original_data`, `properties` -> data frame (empty on failure) | Used by `apply_gp_depth_trends`. |
| `merge_adjusted_data` | N | Writes adjusted values into a copy of the original rows, only where the (`hzdept_r`, `simulation_number`) key matches exactly one original row and the adjusted value is non-NA. Other rows keep original values. | `cokey_data`, `adjusted_data`, `available_properties` -> data frame shaped like `cokey_data` | Used by `apply_gp_depth_trends`. |

##### Constraints (post-hoc range and distribution correction)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `correct_distribution_shapes` | N | Per property: clamps to the property's plausible range, optionally quantile-remaps onto the original column, then applies cross-property (texture-sum) rules. Not called by the pipeline. | `adjusted_data`, `original_data`, `properties`, `config = NULL` -> data frame | Calls `get_property_constraints`, `apply_range_constraints`, `correct_property_distribution`, `apply_cross_property_constraints`. No in-package caller. |
| `get_property_constraints` | N | Range table by property name: texture 0-100 (sum rule), bulk density 0.3-3.0, ph 2.5-11, water retention 0-70, rfv 0-95; others no range. | `property` -> list `range`, `preserve_distribution`, `cross_property_rules` | Used by `correct_distribution_shapes`, `validate_depth_trends`. |
| `apply_range_constraints` | N | Clamps values with `pmax`/`pmin` to `constraints$range`. | `values`, `constraints` -> numeric vector | Used by `correct_distribution_shapes`. |
| `correct_property_distribution` | N | ECDF quantile-remap of adjusted values onto the original values (input returned on error or all-NA). `constraints` unused. | `adjusted_values`, `original_values`, `constraints` -> numeric vector | Used by `correct_distribution_shapes`. |
| `apply_cross_property_constraints` | N | Rescales the sand/silt/clay columns (any of the total/_total/total spellings) to sum to 100 where the row sum is positive. | `data`, `properties` -> data frame | Used by `correct_distribution_shapes`. |

##### Parallel and sequential cokey processing
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `detect_simulation_properties` | N | Finds property columns present: union of `predefined_properties("laboratory")` and a hard-coded list (`sand_total`, `dbovendry`, `wthirdbar`, `rfv`, ...) intersected with column names. | `simulation_data` -> character vector | Calls `predefined_properties`. Used by `apply_depth_gp_to_simulation`. |
| `process_cokeys_parallel` | N | Runs `process_single_cokey()` over cokeys via `run_parallel_lapply()` with `future_seed = TRUE` (GPfit uses the RNG) and a sequential fallback. | `cokey_groups`, `unique_cokeys`, `properties`, `gp_models`, `cokey_mapping`, `use_nrcs_gp`, `use_local_gp`, `preserve_correlations`, `n_cores`, `config` -> list of per-cokey results | Calls `run_parallel_lapply`, `process_single_cokey`, `process_cokeys_sequential`. Used by `apply_depth_gp_to_simulation`. |
| `process_cokeys_sequential` | N | Loop over cokeys with `track_progress()`. | same as parallel without `n_cores` -> list of per-cokey results | Calls `process_single_cokey`, `track_progress`. Used by `apply_depth_gp_to_simulation`, `process_cokeys_parallel`. |
| `process_single_cokey` | N | Per-cokey worker: NRCS step (model group via `match_simulations_to_nrcs_models`) then local step; `NULL` for < 2 rows or on error (such cokeys are later dropped). | `cokey_data`, `cokey`, `properties`, `gp_models`, `cokey_mapping`, `use_nrcs_gp`, `use_local_gp`, `preserve_correlations`, `config` -> data frame or `NULL` | Calls `match_simulations_to_nrcs_models`, `apply_nrcs_trend_adjustments`, `apply_local_gp_adjustments`. Used by the two `process_cokeys_*` functions. |
| `combine_and_validate_results` | N | Drops `NULL` results and row-binds; errors if none succeeded or the result is empty. | `integrated_results`, `unique_cokeys`, `simulation_data` -> data frame | Used by `apply_depth_gp_to_simulation`. |
| `create_integration_results` | N | Assembles the tier-3 result list and its metadata/attributes (method, cokey counts, success rate, timing, package versions). | `final_data`, `simulation_data`, `original_metadata`, ... -> result list | Used by `apply_depth_gp_to_simulation`. |

##### Validation and diagnostics of GP models and adjusted output
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_gp_models` | Y | Predicts every fitted model at validation depths and records validity (no NA), range, monotonicity and realism; overall pass = at least 80% of models valid. `nrcs_data` is unused. | `gp_models`, `nrcs_data`, `validation_depths = seq(0, 200, by = 10)` -> list `model_validation`, `prediction_validation` (empty), `overall_assessment`, `recommendations` | Calls `predict_gp_depth_trends`, `assess_trend_monotonicity`, `assess_realistic_values`. No in-package caller. |
| `assess_trend_monotonicity` | N | TRUE if >= 70% of successive prediction differences share one direction; NA for < 3 predictions. | `predictions` -> logical | Used by `validate_gp_models`, diagnostics.R / diagnostics-checks.R. |
| `assess_realistic_values` | N | Checks predictions against per-property plausible ranges (clay/sand/silt 0-100, pH 2.5-11, OM 0-50, bulk density 0.3-3.0, CEC 0-200, AWC 0-0.5; else >= 0 and < 1000). | `predictions`, `property` -> logical | Used by `validate_gp_models`, diagnostics.R / diagnostics-checks.R. |
| `validate_correlation_preservation` | N | Per depth, max and mean absolute difference between cross-property correlation matrices of two matrix lists. | `original_list`, `adjusted_list`, `depths` -> data frame `depth_idx, depth_value, max_cor_difference, mean_cor_difference` | No in-package caller. |
| `validate_joint_correlation_structure` | Y | Acceptance test for the joint method: cross-property correlation at every depth and depth-lag correlation for every property, each compared with an optional target. | `simulated_list`, `target_property_corr = NULL`, `target_depth_corr = NULL` -> list `achieved_property_correlation`, `property_correlation_max_diff`, `achieved_depth_correlation`, `depth_correlation_max_diff`, `overall_property_max_diff`, `overall_depth_max_diff` | No in-package caller (vignette, tests). |
| `validate_integration_results` | N | Post-integration checks: data integrity, correlation preservation, trend realism and an overall score. | `original_data`, `integrated_data`, `properties`, `preserve_correlations = TRUE` -> list `data_integrity`, `correlation_preservation`, `trend_realism`, `overall_assessment` | Calls `validate_data_integrity`, `validate_correlation_preservation_integration`, `validate_depth_trends`, `calculate_overall_validation_score_integration`, `log_validation_summary`. Used by `apply_depth_gp_to_simulation`. |
| `validate_data_integrity` | N | Row counts before/after, `rows_preserved`, and per-property missing-value change. | `original_data`, `integrated_data`, `properties` -> list | Calls `check_missing_values_increase`. Used by `validate_integration_results`. |
| `validate_correlation_preservation_integration` | N | Compares `cor()` before/after at up to the first 3 unique depths with more than 10 rows. | `original_data`, `integrated_data`, `properties` -> list `depths_checked`, `correlation_differences`, `max_correlation_difference`, `mean_correlation_difference` | Used by `validate_integration_results`. |
| `validate_depth_trends` | N | Flags extreme jumps (absolute diff > 3 sd of the diffs) and out-of-range values in per-property means by depth. | `integrated_data`, `properties` -> list `realistic_trends`, `trend_issues` | Calls `get_property_constraints`. Used by `validate_integration_results`. |
| `calculate_overall_validation_score_integration` | N | Mean of integrity (1/0.5), correlation (1 - max diff, or 1) and trend (1/0.7) scores; passes at >= 0.8. | `validation_results` -> list `integrity_score`, `correlation_score`, `trend_score`, `overall_score`, `validation_passed` | Used by `validate_integration_results`. |
| `check_missing_values_increase` | N | Per property, missing counts in original vs. integrated data. | `original_data`, `integrated_data`, `properties` -> named list | Used by `validate_data_integrity`. |
| `log_validation_summary` | N | Logging only of the validation results. | `validation_results`, `preserve_correlations` -> none | Used by `validate_integration_results`. |
| `validate_enhanced_simulations` | N | Trivial check of row counts (`n_rows_original`, `n_rows_enhanced`, `dimensions_match`); `preserve_correlations` unused. | `original_data`, `enhanced_data`, `preserve_correlations` -> list | Used by `simulate_soil_properties`. |

##### Single-cokey convenience path (internal, used in tests)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_soil_properties` | N | One-cokey end-to-end: Monte Carlo simulation, flatten to long, then NRCS (when models and mapping supplied) or local GP adjustment, then a trivial validation. Returns empty `data.frame()` when the cokey has no rows. | `target_cokey`, `nrcs_gp_models = NULL`, `cokey_mapping = NULL`, `sim_data`, `correlation_matrices`, `txt_correlation_matrices`, `n_simulations = 100`, `use_nrcs_gp`, `preserve_correlations = TRUE` -> long data frame with attributes `validation`, `n_simulations`, `use_nrcs_gp`, `preserve_correlations` | Calls `select_simulation_correlation_matrix`, `simulate_monte_carlo`, `flatten_simulation_array_to_long`, the two `*_with_correlations` wrappers, `validate_enhanced_simulations`. Used only by tests. |
| `select_simulation_correlation_matrix` | N | Chooses one flat correlation matrix and matching property set (plain matrix, modal-`genhz` matrix, else texture list, else NULL for empirical estimation). | `cokey_data`, `correlation_matrices`, `txt_correlation_matrices` -> `list(properties, correlation_matrix)` | Calls `auto_detect_soil_properties`. Used by `simulate_soil_properties`. |
| `flatten_simulation_array_to_long` | N | `[horizon, property, realization]` array to long frame with `simulation_number`. Errors if row counts disagree. | `sim_array`, `cokey_data` -> long data frame | Used by `simulate_soil_properties`. |
| `infer_simulation_properties` | N | Numeric columns minus the structural set (`cokey`, `hzdept_r`, `hzdepb_r`, `hzname`, `genhz`, `mukey`, `simulation_number`, ...). | `simulation_data` -> character vector | Used by the two `*_with_correlations` wrappers. |

##### Save and load
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `export_gp_models` | N | `saveRDS` of `list(models, export_metadata)`; by default strips `training_data` from stratified models to shrink the file. Returns TRUE, or FALSE after a warning on error. | `gp_models`, `output_path`, `include_training_data = FALSE` -> logical | Disk write. No in-package caller. |
| `load_gp_models` | N | `readRDS` and returns the `$models` element (class preserved); errors if the file is missing. | `input_path` -> GP models object | Disk read. No in-package caller. |

#### Design notes and gotchas
- Method selection: any `vertical_correlation_method` string other than exactly `"joint_copula"` runs the retrofit; `apply_gp_depth_trends()` does not validate the string (`default_monte_carlo_config()` does). A missing config or key means joint copula. The config must be nested (`list(monte_carlo = list(...))`); flat configs are not normalized here.
- `apply_local_gp_adjustments()` with `config = NULL` uses `default_config("validation")`, which has no `monte_carlo` key, so the joint copula applies. The SSURGO adapter passes its own config and `min_depths = 2`; a cokey with exactly 2 depths is attempted but yields no local model (data unchanged) because `fit_local_gp_models()` needs >= 3 depth means.
- Joint copula: `R_prop` is the correlation of the surface-depth draws only, so property correlation at all depths equals surface correlation. The kernel length-scale is the mean over properties of `extract_depth_length_scale()`; `nu`, `distinctness_range` and `seed` are not passed through. Discontinuity gating uses the `bound_sd` column and is off unless `config$monte_carlo$vertical_correlation_gating` is TRUE.
- Retrofit: the reference-quantile term cancels, leaving `prev * ratio` plus rank remap; each realization keeps its surface rank at every depth, giving near-perfect (> 0.99) depth correlation. `adjust_simulation_depthwise()` is the same idea without the [0.1, 10] ratio clamp and errors for a single-depth input; for a raw GP object it predicts on unscaled depths.
- RNG: adjustment (copula draws), `k_fold_gp_cv()` fold sampling and GPfit's genetic-algorithm search all use the global RNG and are not seeded internally. Reproducibility requires the caller to `set.seed()` (or `simulate_ssurgo_mapunit_draws(seed=)`). Parallel processing uses `future_seed = TRUE` for the same reason.
- `gp_control = c(20, 10, 2)` is used everywhere `GP_fit` is called (far smaller than GPfit's own default, documented as giving indistinguishable fits about 5x faster). With `optimize_hyperparameters = TRUE`, each group fit costs about 16 `GP_fit` calls; CV is skipped when `n < 2 * folds`.
- Depth scaling is per model (its own training min/max); predictions clamp to [0,1], so extrapolation is flat. `predict_gp_depth_trends()` returns the mean only; uncertainty must be pulled from `GPfit::predict.GP` directly (as the vignette does).
- NRCS property mapping is a proxy table (silt uses the sand model, bulk density and `db` the clay model, CEC/SOC/OM/water retention the organic-matter model). Names such as `dbovendry`, `wthirdbar`, `rfv`, `ph1to1h2o`, `cec7` are not mapped and get no NRCS adjustment. Only `clay_pct`, `sand_pct`, `pH`, `organic_matter` models exist by default.
- Fallback group names differ: `match_simulations_to_nrcs_models()` defaults to `"general_pool"`, while `simulate_soil_properties()` uses `"fallback_general"`.
- `prepare_nrcs_training_data()`: `max_depth` keeps only horizons fully above it (`hzdepb_r <= max_depth`); unsuitable horizons are removed with `is_unsuitable(strict_mode = TRUE)` (organic exclusion stays at its default FALSE). Nothing else in this file is organic-horizon or rock-fragment specific: the local trend step simply works on whatever `hzdept_r` values exist, including true-depth O horizons.
- `process_single_cokey()` returns `NULL` for cokeys with < 2 rows; those rows are dropped from `integrated_data`, so `rows_preserved` can be FALSE. In `"hybrid"`, local GP fitting runs on data already adjusted by the NRCS step.
- `fit_depth_gp_models()`: `total_training_points` counts all group rows, including groups whose fit failed. `match_soils_to_gp_models()` with a `matching_strategy` other than `"exact_cokey"` returns all `NA` groups.
- `select_optimal_grouping()` can fail if every candidate strategy produces zero rows (trailing `max(sapply(...))` on an empty result).
- Side effects: logging (categories `"GPModeling"` and `"MultivarAdjust"`); `verbose = TRUE` temporarily raises the log level via `options(soil_workflow_log_config = ...)`, restored on exit; disk I/O only in `export_gp_models()` / `load_gp_models()`; no network.
- S3 class support (`new_soilSIM_gp_models()`, `print`, `predict`, `plot` methods for `soilSIM_gp_models`) lives in `R/classes.R`, not in this file.

#### Configuration and options read
- `getOption("ssurgo.verbose", FALSE)`: default of every `verbose` argument; `options(soil_workflow_log_config)` is written and restored by `set_verbose_logging()`.
- `config$monte_carlo$vertical_correlation_method` (default `"joint_copula"`; alternative `"gp_quantile_retrofit"`) and `config$monte_carlo$vertical_correlation_gating` (default FALSE): read only in `apply_gp_depth_trends()`; produced by `default_monte_carlo_config()`.
- `default_config("validation")` (defaults for `apply_local_gp_adjustments`, `fit_local_gp_models`, `correct_distribution_shapes`, `prepare_nrcs_training_data`'s validation) and `default_config("full")` (`apply_depth_gp_to_simulation`; `config$validation` supplies quality thresholds). `default_config("full")$gp_models` exists but is not read by this file.
- Constant `DEFAULT_MAX_DEPTH_CM` (250) from `R/constants.R` for `max_depth`.
- Env vars: none. Parallel workers come from the `future` plan set up by `run_parallel_lapply()` (`R/parallel.R`).

#### Handoff contracts
- Training input: a data frame with `cokey`, `hzdept_r` (missing values are reconstructed from `hzdepb_r` or its `_l`/`_h` variants) and raw property columns under any of the accepted synonyms; taxonomy columns (`compname`, `taxclname`, `taxpartsize`, `taxgrtgroup`, `taxsuborder`, `taxorder`) enable grouping. `fit_depth_gp_models()` returns a `soilSIM_gp_models` list: `$<prop>` = `list(type = "stratified_grouped", models, grouping_summary, model_diagnostics, property, n_groups, total_training_points)`, with each `models[[group]]` = `list(gp_model, depth_scaling = list(min, max, range), training_data, n_training_points, property)`, plus `$model_summary`.
- Adjustment input: long data frame with `cokey`, `hzdept_r`, `simulation_number` and numeric property columns (optional `bound_sd`, `compname`, `mukey`, `hzdepb_r`, `unique_id`). For the NRCS path also a `model_group` string (from `cokey_mapping$gp_model_group`) and the fitted models.
- Adjustment output: the same data frame (same rows, same order) with adjusted values in the property columns; unchanged input on any early exit or error. `apply_depth_gp_to_simulation()` instead returns the list described in its row (`integrated_data` may have fewer rows).
- `predict_gp_depth_trends()` needs one leaf model list (`gp_model`, `depth_scaling`); it returns a numeric vector of means, `NA` on failure.
- Matrix-form functions take and return named lists of `[depth x simulation]` matrices whose names match `names(gp_models)`.

#### Use cases served
- Train regional depth-trend models from SSURGO component data: `prepare_nrcs_training_data()`, `select_optimal_grouping()`, `fit_depth_gp_models()`, then `validate_gp_models()` and `predict_gp_depth_trends()` (vignette `gp-modeling-multivariate-adjustment.Rmd`).
- Add a realistic GP depth trend and vertical correlation to per-cokey Monte Carlo draws inside the SSURGO pipeline: `apply_local_gp_adjustments()` (reached via `simulate_ssurgo_mapunit_draws()`; vignettes `gp-modeling-multivariate-adjustment.Rmd`, `getting-started-monte-carlo.Rmd`).
- Apply regional NRCS models to a cokey, with local-mean fallback: `apply_nrcs_trend_adjustments()` with `match_soils_to_gp_models()` output.
- Adjust a whole simulation with regional plus local models (hybrid): `apply_depth_gp_to_simulation()`.
- Compare the joint-copula and quantile-retrofit methods, or test acceptance: `apply_gp_depth_trends()` with `config$monte_carlo$vertical_correlation_method`, `adjust_simulation_depthwise()`, `validate_joint_correlation_structure()`, `convert_to_property_matrices()`, `extract_depth_length_scale()`.
- Persist and reload a trained model set: `export_gp_models()` and `load_gp_models()`.


### 4.6 Profile, component and horizon-depth simulation; available water storage (Van Genuchten / ROSETTA)
**Files:** `R/core-simulation.R`, `R/model-aws.R`. **Layer:** core (component/property/depth simulation) plus model (tabular AWS). **Exported:** 3 of 25 functions (`remove_organic_layer`, `simulate_component_composition`, `van_genuchten`); one internal constant, `OM_TO_SOC_FACTOR`, is also documented here.

#### Purpose and role in the package
This area turns the tabular SSURGO description of a map unit into simulated realizations, and adds a stand-alone available-water-storage (AWS) model. It has three cooperating parts. (1) Component composition: `simulate_component_composition()` draws triangular samples of each component's `comppct_l/r/h` and reduces them to an integer `sim_comppct`, the number of realizations each component receives. (2) Correlated property simulation: `simulate_cokey_generalized()` takes the horizon rows of one component and draws `sim_comppct` realizations per horizon from a Gaussian copula with triangular (low, mode, high) marginals, using genhz-keyed KSSL correlation matrices; sand/silt/clay are simulated jointly and carried through the isometric log-ratio (ILR) transform so the texture stays a valid composition summing to 100. (3) Horizon-depth simulation: the top-down / bottom-up horizon simulators, `aqp::perturb()`-based thickness and boundary perturbation driven by OSD boundary distinctness (`bound_sd`), and the `simulate_profile_depths()` S3 generic that runs all of it on a `SoilProfileCollection` or directly on a mukey. The AWS half (`R/model-aws.R`) is a separate leaf: `soilDB::ROSETTA()` pedotransfer parameters (log10 alpha, log10 n, theta_r, theta_s with SDs) are Monte-Carlo sampled, evaluated with the closed-form van Genuchten (1980) curve at field capacity (-33 kPa) and wilting point (-1500 kPa), and the difference (AWHC) is averaged over standard depth slabs per component. Upstream input is SSURGO tabular data (from `soilDB::SDA_query()` in `fetch_ssurgo_aws_data()`, or the wider horizon table built by the SSURGO adapter). Downstream, the property-simulation half (composition, `attach_osd_boundary_distinctness()`, `simulate_cokey_generalized()`) is the engine of `simulate_ssurgo_mapunit_draws()`; the depth half and the AWS half are stand-alone. Per-pixel AWC is handled elsewhere: `remarginalize_awc()` lives in `R/core-fusion.R` and works on raster ensembles (via `saxton_rawls_raster()`), whereas this area holds the tabular ROSETTA/van Genuchten AWS model (`compute_aws()`, `simulate_vg_aws()`, `van_genuchten()`); the two share no code.

#### Data flow
Property-simulation path (used by the production pipeline; adapter is another area):
```
simulate_ssurgo_mapunit_draws()   [R/adapter-ssurgo-simulate.R]
  hz_data (mukey, cokey, compname, hzname, genhz, *_l/_r/_h, comppct_*)
    -> attach_osd_boundary_distinctness(hz_data)   -> hz_data + bound_sd
         -> query_osd_distinctness() -> fetch_osd_horizons_cached() [cache_get/cache_set + soilDB::fetchOSD]
                                     -> infill_missing_distinctness() -> aqp::hzDistinctnessCodeToOffset()
    -> simulate_component_composition(hz_data, n_mc)   -> per-cokey table with sim_comppct
    -> left_join(sim_comppct by cokey) onto horizon rows
    -> per cokey: simulate_cokey_generalized(sim_cokey, correlation_matrices, txt_correlation_matrices, requested_properties)
         -> simulate_correlated_triangular()  (texture; joint draw; per-property fallback)
         -> ilr_forward() / compute_mode() / ilr_inverse() / ensure_positive_definite_matrix()
            / extend_corr_matrix_with_identity() / normalize_requested_properties()
         -> data frame: db, wr_3b, wr_15b, rfv, ph, cec, soc, ..., sand_total/silt_total/clay_total,
            compname, mukey, cokey, hzdept_r, hzdepb_r, [bound_sd], simulation_number, unique_id
```
Profile-depth path (stand-alone; nothing else in R/ calls it):
```
simulate_profile_depths(<mukey>)  = simulate_profile_depths.default(x, n_simulations = 100, seed = 123, ...)
  -> fetch_ssurgo_aws_data(mukey)                       # SDA query, one row per horizon (rfv summed)
  -> simulate_component_composition() -> left_join(sim_comppct) -> id <- compname
  -> aqp::depths<- (id ~ hzdept_r + hzdepb_r); aqp::hzdesgnname<- "hzname"
  -> simulate_profile_depths.SoilProfileCollection(x, seed, parallel, n_cores)
       per profile x[i, ] -> simulate_and_perturb_soil_profiles(soil_profile)
            -> classify_genhz(); (1 horizon: replicate `_sim_<i>`, no perturbation)
            -> simulate_soil_profile_thickness(horizon_data, n_simulations)
                 -> infill_missing_depth_variability()
                 -> simulate_soil_profile_top_down() | simulate_soil_profile_bottom_up()  (runif(1) < 0.5), each uses tri_dist()
                 -> hzname, top, bottom, thickness_sd
            -> query_osd_distinctness() -> bound_sd by (id, genhz)
            -> aqp::perturb(thickness.attr = "thickness_sd") -> per profile aqp::perturb(boundary.attr = "bound_sd")
            -> nested adjust_out_of_range_profiles() clamp to hzdept_l / hzdepb_h
       -> aqp::combine() -> SoilProfileCollection of sim_comppct realizations per component
evaluate_simulated_depths(simulated_profiles, horizon_data)  # optional QC on the result
```
AWS path (leaf, live network):
```
compute_aws(sim_data_df: sand_total, silt_total, clay_total, bulk_density_third_bar,
            water_retention_third_bar, water_retention_15_bar, compname, hzdept_r, hzdepb_r, cokey)
  -> soilDB::ROSETTA(v = "3", include.sd = TRUE)  -> alpha, sd_alpha, npar, sd_npar, theta_r, sd_theta_r, theta_s, sd_theta_s
  -> layerID = compname_hzdept_r -> simulate_vg_aws() -> van_genuchten() at -33 kPa and -1500 kPa
  -> Map(): attach top, bottom, compname, cokey -> bind_rows -> aqp::depths<- (cokey ~ top + bottom)
  -> aqp::slab(AWHC, slabs 0,5,15,30,60,100; slab.fun = .aws_slab_mean) -> pivot_wider
  -> tibble: cokey, top, bottom, AWHC
```
Standalone helpers with no in-package callers: `remove_organic_layer()`, `slice_and_aggregate_soil_data()`, `evaluate_simulated_depths()`.

#### Function reference

##### Component composition and correlated property simulation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `simulate_component_composition` | Y | Turns each SSURGO component's `comppct_l/r/h` into a realization count `sim_comppct`. Keeps `mukey, cokey, compname, comppct_*` (distinct), fills missing low/high with `comppct_r -/+ 2`, draws `n_simulations` triangular values per component and sets `sim_comppct = round(sum(draws)/100)`. | `data`, `n_simulations = 1000` -> data frame, one row per component, cols `mukey, cokey, compname, comppct_l, comppct_r, comppct_h, sim_comppct` | Calls `tri_dist`. Used by `simulate_ssurgo_mapunit_draws`, `simulate_profile_depths.default`. |
| `simulate_correlated_triangular` | N | Gaussian-copula sampler: draws iid normals, multiplies by `chol(correlation_matrix)`, maps to uniforms with `pnorm`, inverts each column's triangular CDF. A column with `c == a` is constant. | `n`, `params` = list of `c(low, mode, high)`, `correlation_matrix`, `random_seed = NULL` -> `n x k` numeric matrix (unnamed) | Used by `simulate_cokey_generalized` (3 call sites). Calls `stats::rnorm`, `chol`. |
| `simulate_cokey_generalized` | N | For one component's horizon rows, simulates `sim_comppct` correlated realizations per row for every property with a complete non-NA `_l/_r/_h` triplet (db, wr_3b, wr_15b, ilr1/ilr2 texture, rfv, ph, cec, soc, caco3, ec, ecec, gypsum, sar). Converts water retention to fractions and ILR back to sand/silt/clay. | `sim_cokey`, `correlation_matrices` (by genhz), `txt_correlation_matrices = NULL`, `requested_properties = NULL` -> data frame of draws with ids and `simulation_number`, `unique_id`, or `NULL` | Calls `simulate_correlated_triangular`, `compute_mode`, `ilr_forward`, `ilr_inverse`, `ensure_positive_definite_matrix`, `extend_corr_matrix_with_identity`, `normalize_requested_properties`. Used by `simulate_ssurgo_mapunit_draws`. |
| `compute_mode` | N | Most frequent value of a vector (ties go to the smallest). Used to collapse simulated ILR draws to a triangular mode. | `x` -> single value | Used by `simulate_cokey_generalized`. |
| `extend_corr_matrix_with_identity` | N | Enlarges a dimnamed correlation matrix with identity rows/columns for names it lacks, so an unrecognized property degrades to independence and the matrix stays positive-definite. | `m`, `missing_names` -> extended square matrix | Used by `simulate_cokey_generalized`. |
| `OM_TO_SOC_FACTOR` | N | Internal constant `1 / 1.724`: converts SSURGO organic matter % to an estimated SOC %. Not a function (not in the function inventory); listed for completeness. | numeric scalar | Used by `simulate_cokey_generalized`; the inverse factor is used by `remarginalize_awc` (`R/core-fusion.R`). |

##### Organic-layer and horizon-table utilities
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `remove_organic_layer` | Y | Opt-in utility. Per `cokey`, drops horizons whose `hzname` contains a capital "O" and re-anchors the remaining depths to start at 0, preserving thickness (also rebuilds `_l`/`_h` depth columns when present). A cokey whose combined O thickness is 20 cm or more is returned unchanged; an all-organic thin cokey yields zero rows. | `df` with `cokey, hzname, hzdept_r, hzdepb_r` (+ optional `hzdept_l/hzdepb_l/hzdept_h/hzdepb_h`) -> ungrouped data frame | Uses `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` (R/constants.R), `dplyr::group_modify`. No in-package callers (default pipeline does not use it). |
| `slice_and_aggregate_soil_data` | N | Expands each horizon into 1 cm increments, then averages every numeric column over each requested `[top, bottom)` depth range. | `df` (needs `hzdept_r`, `hzdepb_r`), `depth_ranges = list(c(0, 30), c(30, 100))` -> data frame, one row per range | No in-package callers (tests only). |

##### Data acquisition and OSD boundary distinctness
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `fetch_ssurgo_aws_data` | N | Live NRCS Soil Data Access query (mapunit/component/chorizon LEFT JOIN chfrags) for morphology, texture, bulk density, water retention and rock-fragment volume. Sums `rfv_l/r/h` over the several `chfrags` rows per horizon (`chkey`). | `mukeys` -> data frame, one row per horizon, incl. `rfv_l/r/h` | Calls `soilDB::SDA_query`. Used by `simulate_profile_depths.default`. |
| `query_osd_distinctness` | N | Gets per-horizon boundary distinctness from the Official Series Descriptions of the series in `compname`, infills gaps, and converts to a numeric offset `bound_sd` via `aqp::hzDistinctnessCodeToOffset()`. | `horizon_data` (`compname`, `hzname`, optional `genhz`) -> data frame `id, hzname, distinctness, genhz, bound_sd` | Calls `classify_genhz`, `fetch_osd_horizons_cached`, `infill_missing_distinctness`. Used by `simulate_and_perturb_soil_profiles`, `attach_osd_boundary_distinctness`. |
| `attach_osd_boundary_distinctness` | N | Adds a `bound_sd` column to horizon data: the mean OSD offset per (upper-cased `compname`, `genhz`), joined case-insensitively. On any lookup error (e.g. offline) returns the data with `bound_sd = NA_real_`. | `hz_data` (`compname`, `hzname`, `genhz`) -> `hz_data` + `bound_sd` (same rows/order) | Calls `query_osd_distinctness`. Used by `simulate_ssurgo_mapunit_draws`. |
| `fetch_osd_horizons_cached` | N | Per-series disk cache in front of `soilDB::fetchOSD()`: reads cached series, fetches only the missing ones in one call, validates fields, writes each series back to the cache. | `compnames` -> data frame `id, hzname, distinctness` | Calls `cache_get`, `cache_set`, `digest::digest`, `soilDB::fetchOSD`. Used by `query_osd_distinctness`. |
| `infill_missing_distinctness` | N | Fills `NA` distinctness from a default table looked up by `genhz` then `hzname` (O diffuse; A, E clear; B, C, Cr gradual; R abrupt; others stay `NA`). | `horizon_data` (`hzname`, `distinctness`, optional `genhz`) -> data frame with `genhz` and filled `distinctness` | Calls `classify_genhz`. Used by `query_osd_distinctness`. |

##### Horizon-depth and thickness simulation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `infill_missing_depth_variability` | N | Replaces missing `hzdept_l/h` and `hzdepb_l/h` with the `_r` value -/+ 2 cm (floored at 0). | `horizon_data` (six depth columns must exist) -> data frame | Uses `RANGE_FALLBACK_HALFWIDTH`. Used by `simulate_soil_profile_thickness`. |
| `simulate_soil_profile_top_down` | N | One profile realization built from the top: top of horizon 1 is 0, each later top is the previous bottom, each bottom is a rounded triangular draw within `[max(hzdepb_l, top), max(low, hzdepb_h)]`. | `horizon_data` (`hzname`, `hzdepb_l/r/h`) -> data frame `hzname, top, bottom` | Calls `tri_dist`. Used by `simulate_soil_profile_thickness`. |
| `simulate_soil_profile_bottom_up` | N | One profile realization built from the deepest horizon upward: deepest bottom drawn from `hzdepb_*`, other bottoms set to the top of the horizon below, tops drawn from `hzdept_*`; forces top[1] = 0 and no gaps. Needs at least two horizons. | `horizon_data` (`hzname`, `hzdept_l/r/h`, `hzdepb_l/r/h`) -> data frame `hzname, top, bottom` | Calls `tri_dist`. Used by `simulate_soil_profile_thickness`. |
| `simulate_soil_profile_thickness` | N | Runs `n_simulations` realizations, each randomly top-down or bottom-up, and returns the per-`hzname` standard deviation of thickness next to the representative depths. | `horizon_data`, `n_simulations = 500` -> data frame `hzname, top, bottom, thickness_sd` | Calls `infill_missing_depth_variability`, both simulators. Used by `simulate_and_perturb_soil_profiles`. |
| `simulate_and_perturb_soil_profiles` | N | Simulates one profile's depth realizations: perturbs thickness (`thickness_sd`), then boundaries (`bound_sd`), then clamps simulated depths to each horizon's original `hzdept_l` / `hzdepb_h`. A one-horizon profile is only replicated. Contains the nested helper `adjust_out_of_range_profiles()`. | One-profile `SoilProfileCollection` with horizon-grain `sim_comppct` -> `SoilProfileCollection` of `sim_comppct` realizations | Calls `classify_genhz`, `simulate_soil_profile_thickness`, `query_osd_distinctness`, `aqp::perturb`, `aqp::combine`. Used by `simulate_profile_depths.SoilProfileCollection`. |
| `simulate_profile_depths` | N | Internal S3 generic; dispatches on `SoilProfileCollection` or a mukey (default). | `x`, `...` -> `SoilProfileCollection` | Dispatches to the two methods below. No in-package callers. |
| `simulate_profile_depths.SoilProfileCollection` | S3 | Sets the seed, then simulates each profile with `simulate_and_perturb_soil_profiles()` (sequential `lapply` or `run_parallel_lapply`) and combines them. Parallel errors are downgraded to a warning and return `NULL`. Not registered in NAMESPACE (resolved through the namespace). | `x`, `seed = 123`, `parallel = FALSE`, `n_cores = 6` -> combined `SoilProfileCollection` (or `NULL` on parallel error) | Calls `simulate_and_perturb_soil_profiles`, `run_parallel_lapply`, `handle_workflow_error`, `aqp::combine`. Used by `simulate_profile_depths.default`. |
| `simulate_profile_depths.default` | S3 | Mukey entry point: fetches SSURGO horizons, draws `sim_comppct`, joins it onto horizon rows, builds a `SoilProfileCollection` (id = `compname`) and delegates to the SPC method. Not registered in NAMESPACE. | `x` (mukey), `n_simulations = 100`, `seed = 123`, `...` (e.g. `parallel`, `n_cores`) -> `SoilProfileCollection` | Calls `fetch_ssurgo_aws_data`, `simulate_component_composition`, `simulate_profile_depths.SoilProfileCollection`, `aqp::depths<-`. No in-package callers. |
| `evaluate_simulated_depths` | N | QC: merges simulated horizon depths with the original `hzdept_l` / `hzdepb_h` (by `hzname`) and returns rows flagged `out_of_range`. | `simulated_profiles`, `horizon_data` -> data frame `mukey, cokey, compname, hzname, top, bottom, hzdept_l, hzdepb_h, out_of_range` | No in-package callers (tests, vignette). |

##### Available water storage (Van Genuchten / ROSETTA)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `van_genuchten` | Y | Closed-form van Genuchten (1980) water content: `theta_r + (theta_s - theta_r) / (1 + abs(alpha*h)^n)^m`, `m = 1 - 1/n`. Vectorized and pure. | `h` (cmH2O), `alpha`, `n`, `theta_r`, `theta_s` -> numeric vector | Used by `simulate_vg_aws`. |
| `simulate_vg_aws` | N | For each ROSETTA parameter row, draws `n_simulations` normal samples of alpha, n, theta_r, theta_s (alpha and n as log10, back-transformed with `10^x`), evaluates FC at -33 kPa and PWP at -1500 kPa, and takes `AWHC = theta_fc - theta_pwp`. Rows with a missing mean are skipped. | `data` (`alpha, sd_alpha, npar, sd_npar, theta_r, sd_theta_r, theta_s, sd_theta_s, layerID`), `n_simulations = 100` -> named list (keys `layerID_<row>`) of data frames `alpha, n, theta_r, theta_s, sim_num, theta_fc, theta_pwp, AWHC` | Calls `van_genuchten`. Used by `compute_aws`. |
| `.aws_slab_mean` | N | `slab.fun` for `aqp::slab()`: returns `mean(values, na.rm = TRUE)` so the slab output has a single `value` column. | `values`, `...` -> scalar | Used by `compute_aws`. |
| `compute_aws` | N | End-to-end AWS by depth interval: runs `soilDB::ROSETTA()` (live), simulates AWHC per horizon, then averages AWHC per component over slabs 0-5, 5-15, 15-30, 30-60, 60-100 cm. | `sim_data_df` (ROSETTA-named input columns plus `compname, hzdept_r, hzdepb_r, cokey`) -> tibble `cokey, top, bottom, AWHC` | Calls `soilDB::ROSETTA`, `simulate_vg_aws`, `.aws_slab_mean`, `aqp::depths<-`, `aqp::slab`, `tidyr::pivot_wider`. No in-package callers (vignette, tests). |

#### Design notes and gotchas
- Organic layers: `remove_organic_layer()` is opt-in and never called by the default pipeline, which keeps organic horizons at their true depth (depth 0 = true ground surface). Matching is `grepl("O", hzname)` (case-sensitive, anywhere in the name, so e.g. "Bo" also matches). Threshold: the summed `hzdepb_r - hzdept_r` of matching horizons per `cokey` (NA-safe, negatives floored at 0) must be below `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` (20); at 20 cm or more (Histosol / muck / peat) the group is returned unchanged, because re-anchoring would put a deep mineral horizon at depth 0. A thin all-organic cokey returns 0 rows. `hzdept_l/h` are zeroed where the re-anchored `hzdept_r` is 0, and `_l`/`_h` pairs are rebuilt as cumulative thickness only when the pair exists and the top column is not all NA.
- Rows with an NA in any of a property's `_l/_r/_h` triplet are excluded from the joint draw per property (not per row) in `simulate_cokey_generalized()`; a horizon missing pH (common for organic horizons) still gets the other properties. Texture needs all nine sand/silt/clay columns to exist; leftover NA values there make the texture step fail inside a `tryCatch` (logged with `message()`) and that row simply has no texture columns.
- Blank or `NA` `genhz` becomes the key `"__unclassified__"`, which misses every matrix lookup and falls back to the pooled (unweighted mean) genhz matrices. The texture matrix is nudged positive-definite via `ensure_positive_definite_matrix()` (cached per genhz) because the KSSL texture matrices for E/Cr/R are singular.
- `simulate_correlated_triangular()` takes `params` as `c(lower, MODE, upper)`, unlike `tri_dist(a = lower, b = upper, c = mode)`. It errors if the matrix is not positive-definite (`chol`) or a parameter is `NA`; `set.seed(random_seed)` touches the global RNG when a seed is given.
- `sim_comppct` is a scaled count (about `n_simulations * comppct_r / 100`) and can be 0 for tiny components. Grain is per component: callers must `left_join(by = "cokey")` it onto horizon rows before `simulate_cokey_generalized()` or `simulate_and_perturb_soil_profiles()`. No seed argument exists on `simulate_component_composition()`; it consumes the global RNG. In `simulate_profile_depths.default()` the composition draw happens before the SPC method's `set.seed(seed)`, so `seed` controls only the depth simulation.
- `unique_id` is `"<cokey>-<NN>"` with NN zero-padded to 2 digits (`simulation_number`), so it repeats across the horizon rows of one cokey. Simulating a subset via `requested_properties` is not bit-identical to a full run (different RNG consumption) though the marginals match.
- `soc` in simulated output is an OM-derived estimate (`om * OM_TO_SOC_FACTOR`), not lab SOC. `wr_3b` / `wr_15b` are divided by 100 (percent to fraction). Rock-fragment volume from `fetch_ssurgo_aws_data()` is 0, not NA, for horizons with no `chfrags` rows (sum with `na.rm = TRUE`).
- Network and cache: `fetch_ssurgo_aws_data()` (SDA, not cached, mukeys pasted into SQL without validation), `fetch_osd_horizons_cached()` (`soilDB::fetchOSD()`, disk cache key `"osd_series_" + digest(toupper(name))`, default 30-day TTL in the raster-cache directory, empty frame cached for series with no rows) and `compute_aws()` (ROSETTA POST to handbook60.org, needs `httr`) require live network. `soilDB::fetchOSD()` returns upper-case ids, so joins on series name must be case-insensitive (`attach_osd_boundary_distinctness()` does this; `simulate_and_perturb_soil_profiles()` joins by genhz only).
- `bound_sd`: `query_osd_distinctness()` maps an unresolved distinctness to 0 (via aqp), while `attach_osd_boundary_distinctness()` maps unresolved (compname, genhz) pairs and any lookup failure to `NA`, which downstream gating treats as "no gating".
- `simulate_soil_profile_thickness()` groups and merges by `hzname` only: a profile with repeated names (two "Bt") pools their thickness draws and the merge duplicates rows. `simulate_soil_profile_bottom_up()` needs at least two horizons. `sim_comppct = 0` is not guarded in `simulate_and_perturb_soil_profiles()` (`1:0`).
- `simulate_and_perturb_soil_profiles()` needs exactly one profile with a single `sim_comppct` value and errors on a missing column. `simulate_profile_depths.default()` errors only when the fetch returns `NULL`, not on a 0-row result. The parallel path uses `future::multisession` (soilSIM must be installed and attached, not just `load_all()`-ed); parallel failures return `NULL` after a warning.
- `slice_and_aggregate_soil_data()`: `compname` is character so it is not among the averaged numeric columns and is in effect never returned (observed from the code, not documented).
- `simulate_vg_aws()` calls `set.seed(123)` inside the per-row loop: every row reuses the same random stream and the caller's global RNG state is reset. `alpha`/`npar` (and SDs) are assumed to be log10 values. NA SDs are not checked (gives NaN). If any row is skipped for an NA mean, the list is shorter than `nrow(data)` and `compute_aws()`'s positional `Map()` then pairs the shorter list with the wrong horizons' depths, compname and cokey (a latent bug for rows with NA ROSETTA output).
- `compute_aws()` fixes 100 draws per horizon and the slab structure; slabs that a component's horizons do not reach come back `AWHC = NA`. Its input column names are ROSETTA's own (`sand_total`, `bulk_density_third_bar`, ...), not the SSURGO `sandtotal_r` style; values are passed unconverted. The `pivot_wider` step widens on `variable` (always `"AWHC"`), so it does not spread depth slabs into columns.
- Nested helpers not listed as top-level functions: `process_group()` (inside `remove_organic_layer`), `get_param_set()` (inside `simulate_cokey_generalized`), `adjust_out_of_range_profiles()` (inside `simulate_and_perturb_soil_profiles`). The batch composition function `simulate_component_compositions_batch()` in `R/core-montecarlo.R` is a separate area.

#### Configuration and options read
- No `config$...` keys, no `getOption()` names and no environment variables are read by this area.
- Constants: `RANGE_FALLBACK_HALFWIDTH` (2; `R/constants.R`; fallback half-width for missing `_l`/`_h` component percentages and depth bounds), `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` (20; `R/constants.R`), `OM_TO_SOC_FACTOR` (`1/1.724`; defined in `R/core-simulation.R`).
- Implicit: the disk-cache TTL default used by `cache_get()` inside `fetch_osd_horizons_cached()` (30 days, `R/cache.R`).
- Hard-coded model settings in `R/model-aws.R`: FC = -33 kPa, PWP = -1500 kPa (converted with 1 kPa = 10.19716 cmH2O), `set.seed(123)`, 100 draws, ROSETTA version `"3"`, slab breaks `c(0, 5, 15, 30, 60, 100)`.

#### Handoff contracts
- Into `simulate_component_composition()`: a data frame with `mukey, cokey, compname, comppct_l, comppct_r, comppct_h` (repeated rows per component are de-duplicated). Returns one row per component with `sim_comppct`; the caller joins `cokey` + `sim_comppct` onto the horizon table.
- Into `simulate_cokey_generalized()`: horizon rows of ONE cokey with `genhz`, `sim_comppct`, `compname`, `mukey`, `cokey`, `hzdept_r`, `hzdepb_r`, the SSURGO-stem triplet columns (`dbovendry`, `wthirdbar`, `wfifteenbar`, `sandtotal`, `silttotal`, `claytotal`, `rfv`, `ph1to1h2o`, `cec7`, `om`, `caco3`, `ec`, `ecec`, `gypsum`, `sar`, each with `_l/_r/_h`) and optional `bound_sd`; `correlation_matrices` keyed by genhz with names from the 14-name `param_order`; optional `txt_correlation_matrices` keyed by genhz (3x3 sand/silt/clay). Returns a long data frame (`bind_rows`) with one row per (horizon row, realization) or `NULL`.
- Into `attach_osd_boundary_distinctness()`: `compname, hzname, genhz` columns; returns the same rows plus `bound_sd`.
- Into `simulate_profile_depths()`: either a mukey, or a `SoilProfileCollection` whose horizons carry `mukey, id, cokey, compname, hzname, sim_comppct, hzdept_l/r/h, hzdepb_l/r/h, hzthk_l`. Returns a `SoilProfileCollection` of simulated profiles (horizon columns `mukey, id, cokey, compname, hzname, sim_comppct, hzdept_r, hzdepb_r, thickness_sd, bound_sd, top, bottom`).
- Into `compute_aws()`: one row per horizon with ROSETTA's six input columns plus `compname, hzdept_r, hzdepb_r, cokey`. Returns `cokey, top, bottom, AWHC` (volumetric cm3/cm3, mean of 100 draws per horizon, per slab).
- `van_genuchten()` is a pure function of numeric vectors and can be called directly (matric potential in cmH2O). Nothing in this area feeds raster fusion; per-pixel AWC is `remarginalize_awc()` in `R/core-fusion.R`.

#### Use cases served
- Get realization counts per component of a map unit: `simulate_component_composition()` (vignette `profile-depth-simulation.Rmd`, step 1).
- Simulate correlated horizon properties for a component (the engine inside `simulate_ssurgo_mapunit_draws()` via `attach_osd_boundary_distinctness()` + `simulate_cokey_generalized()`); see `getting-started-monte-carlo.Rmd` for the full pipeline (per-pixel AWC is demonstrated separately in `raster-fusion-perpixel-awc.Rmd`).
- Simulate horizon-depth and thickness variability of a real SSURGO mapunit or a prepared profile collection: `soilSIM:::simulate_profile_depths("462255", n_simulations = 25, seed = 123)`, optionally `parallel = TRUE`; QC with `soilSIM:::evaluate_simulated_depths()` (vignette `profile-depth-simulation.Rmd`).
- Strip thin surface litter and re-anchor to a mineral-soil datum, while leaving Histosol/muck profiles untouched: `remove_organic_layer()`.
- Compute available water storage by depth slab for components: `soilSIM:::compute_aws()` (ROSETTA + Monte Carlo AWHC; vignette `aws-van-genuchten.Rmd`).
- Plot or evaluate a water-retention curve or FC/PWP water contents from Van Genuchten parameters: `van_genuchten()` (vignette `aws-van-genuchten.Rmd`, step 3).
- Average horizon data over fixed depth ranges (e.g. 0-30, 30-100 cm) from horizon tables: `soilSIM:::slice_and_aggregate_soil_data()`.


### 4.7 Statistics, correlation analysis, and workflow diagnostics / QA
**Files:** `R/statistics.R`, `R/diagnostics.R`, `R/diagnostics-checks.R`. **Layer:** support (analysis and QA layer; consumes results of the core/adapter pipelines, feeds nothing back into simulation). **Exported:** 15 of 115 functions (14 in `statistics.R`, plus `diagnose_workflow`).

#### Purpose and role in the package
This area answers two questions about soil data and simulation output: "what does the input data look like statistically?" and "did the simulation workflow produce sensible results?". `analyze_soil_statistics()` takes a processed SSURGO horizon table (`cokey`, `hzdept_r`, numeric `*_r` columns, optionally `genhz`) and runs a fixed ten-step pipeline: data-quality validation, property selection, missing-value handling, correlation analysis, distribution analysis, outlier detection, per-property descriptive statistics, results validation, a quality report and run metadata. The result is a `soilSIM_statistics` object. The statistical ideas are standard: Pearson/Spearman correlation matrices (with eigenvalues and condition number as a conditioning check), stratified correlation by generalised horizon, isometric log-ratio (ILR) correlation of the sand/silt/clay composition to remove closure bias, candidate-family maximum-likelihood distribution fitting ranked by AIC (via `fitdistrplus`), IQR / z-score / modified-z-score univariate outliers and a Mahalanobis multivariate screen.

`diagnose_workflow()` is the QA driver for a completed simulation workflow. It scaffolds a result list, extracts recognised components (simulated data, GP models, correlation matrices, training data, integrated data), runs four sub-diagnostics (Monte Carlo, correlation structure, GP models, soil-science realism), computes performance metrics, a weighted quality score, letter grade and PASSED/FAILED status, optional ggplot2 diagnostic plots, and recommendations, and returns a `soilSIM_diagnostics` object. Upstream it consumes the outputs of the simulation, correlation and GP areas; downstream it produces only reports (and optional PNG/HTML/PDF/Markdown files). The `distributions_for_properties` heuristic and the ILR treatment reuse helpers from the core distribution area (`ilr_forward`, `quantile_from_fit`, `validate_correlation_matrix`).

Conventions: `analyze_*` = compute and return an analysis list; `diagnose_*` = a report-returning QA reporter that is non-fatal by design (each sub-step is `tryCatch`-guarded and a failing step becomes `list(validation_failed = TRUE, error = <msg>)` or `list(validation_skipped = TRUE)`); `validate_*` in this area also RETURN report lists (`valid`/`warnings`/scores) and do not throw (they are not assertions, unlike `validate_parameters`); `assess_*`, `calculate_*`, `compare_*`, `test_*` are small internal check/score helpers; `_safe` suffix = the lightweight default chain of `analyze_soil_statistics`; no suffix = the "enhanced" opt-in chain (`use_enhanced_chain = TRUE`).

#### Data flow
```
processed_data (data.frame: cokey, hzdept_r, *_r columns, [genhz])
  -> analyze_soil_statistics(analysis_config, correlation_methods, use_enhanced_chain = FALSE)
       merge_configurations(default_statistics_config(), analysis_config)
       1 validate_data_quality (utils.R)  -> data_validation
       2 identify_numeric_soil_properties -> filter_valid_numeric_properties
       3 handle_missing_values (utils.R; group_by = "genhz" when stratify_by_horizon)
       4 correlation   5 distributions   6 outliers          (chain-dispatched, tryCatch-guarded)
            _safe : run_comprehensive_correlation_analysis_safe / analyze_property_distributions_safe /
                    detect_comprehensive_outliers_safe
            enhanced: run_comprehensive_correlation_analysis -> compute_stratified_correlations,
                        analyze_texture_correlations, validate_correlation_matrices
                      analyze_property_distributions -> fit_property_distributions
                        (distributions_for_properties, fit_single_distribution, rank_distribution_fits),
                        perform_distribution_tests
                      detect_comprehensive_outliers -> detect_multivariate_outliers
       7 compute_property_statistics (both chains)
       8 validate_statistical_results[_safe]   9 generate_statistical_quality_report[_safe]   10 metadata
  -> new_soilSIM_statistics(list(correlation_matrices, distribution_analysis, outlier_analysis,
        property_statistics, validation_results, analysis_metadata, quality_report,
        data_validation, processed_data))

workflow_results (list: simulation_data, metadata, correlation_structure | integrated_data,
                  gp_models, correlation_matrices, training_data)
  -> diagnose_workflow(original_data, validation_config, generate_plots, output_dir)
       initialize_validation_structure -> extract_and_validate_components
       -> execute_validation_pipeline
            diagnose_simulation            -> monte_carlo_validation
            diagnose_correlation_structures-> correlation_validation
            diagnose_gp_models             -> gp_models_validation
            diagnose_soil_science_realism  -> soil_science_validation   (only if integrated_data given)
            calculate_workflow_performance -> performance_metrics
            assess_workflow_quality        -> overall_assessment (score, grade, status, critical issues)
            generate_comprehensive_diagnostics (if generate_plots) -> diagnostic_plots
            generate_workflow_recommendations -> recommendations
       -> finalize_validation_results -> new_soilSIM_diagnostics(validation_results)

generate_validation_report(validation_results, output_format) -> create_report_content
       -> generate_html_report | generate_pdf_report | generate_markdown_report
```

#### Function reference

##### Statistics: entry point, config and property selection
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `analyze_soil_statistics` | Y | Runs the ten-step statistics pipeline on a processed horizon table. Correlation, distribution and outlier steps are `tryCatch`-guarded (degrade to empty components); other steps propagate errors. | `processed_data`, `analysis_config = list()`, `correlation_methods = c("pearson","spearman")`, `distribution_fitting`, `outlier_detection`, `validate_results = TRUE`, `use_enhanced_chain = FALSE`, `verbose` -> `soilSIM_statistics` list | Calls `merge_configurations`, `default_statistics_config`, `validate_data_quality`, `identify_numeric_soil_properties`, `filter_valid_numeric_properties`, `handle_missing_values`, both chains, `compute_property_statistics`, `new_soilSIM_statistics`. User entry point. |
| `filter_valid_numeric_properties` | N | Keeps the requested properties that exist in `data` and have at least one finite value. | `data`, `properties`, `verbose` -> character vector | Used by `analyze_soil_statistics`. |
| `identify_numeric_soil_properties` | Y | Lists numeric columns ending in `_r`, with 16 well-known properties (texture, density, pH, CEC, OM, rock, water, AWC, Ksat, EC, SAR, ESP) first in fixed order. | `data` -> character vector | Used by `analyze_soil_statistics`, `generate_statistical_quality_report`, `generate_statistical_quality_report_safe`. |
| `default_statistics_config` | Y | Builds the full default config: `default_config("full")` merged with a `statistical_analysis` block (strata, texture, strategy, methods, thresholds, quality keys). | `()` -> nested config list | Calls `default_config`, `merge_configurations`, `get_default_quality_thresholds`. Used by `analyze_soil_statistics`. |
| `validate_statistical_config` | Y | Validates a statistics config (unwraps `$statistical_analysis`) against a fixed spec via `validate_parameters(strict_mode = FALSE)`; reports, never throws. | `config` -> `list(valid, errors, warnings, ...)` | Calls `validate_parameters`. No in-package caller. |
| `.stat_cfg` | N | Resolves a config key nested-first (`config$statistical_analysis[[key]]`), then flat, then default. | `config, key, default` -> value | Used by all enhanced-chain functions, `validate_outlier_analysis`, `detect_multivariate_outliers`. |

##### Statistics: default `_safe` chain
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `run_comprehensive_correlation_analysis_safe` | N | Lightweight correlation step: complete-row subset, one `safe_correlation` matrix per method; empty skeleton with a warning if < 2 properties or no rows. | `data, methods, config, available_properties, verbose` -> `list(matrices, summary, validation = list())` | Calls `safe_correlation`. Used by `analyze_soil_statistics`. |
| `analyze_property_distributions_safe` | N | Does no fitting; stores flat descriptive stats (n, mean, sd, min, max, median, q25, q75) per property with >= `minimum_observations` (10) values. | `data, properties, config, verbose` -> `list(fitted_distributions, distribution_tests = list(), summary)` | Used by `analyze_soil_statistics`. |
| `detect_comprehensive_outliers_safe` | N | IQR-only (1.5 x IQR) outlier counts per property. | `data, properties, config, verbose` -> `list(property_outliers[[prop]] = list(n_outliers, outlier_rate, total_observations), summary)` | Calls `detect_outliers`. Used by `analyze_soil_statistics`. |
| `validate_statistical_results_safe` | N | Minimal results check: correlation matrices exist and property statistics are non-empty (adds warnings otherwise). | `correlation_analysis, distribution_analysis, outlier_analysis, property_statistics, config` -> `list(overall_valid = TRUE, errors, warnings, validation_score, component_validations)` | Used by `analyze_soil_statistics`. |
| `generate_statistical_quality_report_safe` | N | Minimal report: overall score equals the input data-quality score; fixed analysis-completed flags; no recommendations. | nine args (`original_data, processed_data, ..., data_validation, config`) -> `list(overall_quality_score, data_quality, analysis_quality, validation_summary, recommendations)` | Used by `analyze_soil_statistics`. |

##### Statistics: enhanced chain - correlation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `run_comprehensive_correlation_analysis` | Y | Per-method correlation matrix with eigenvalues and condition number; adds stratified-by-`genhz` and texture (raw vs ILR) analyses when configured and available. | `data, methods, config, available_properties` -> `list(matrices, stratified?, texture_analysis?, validation, summary)` | Calls `safe_correlation`, `calculate_condition_number`, `compute_stratified_correlations`, `analyze_texture_correlations`, `validate_correlation_matrices`, `generate_correlation_summary`. Used by `analyze_soil_statistics`. |
| `compute_stratified_correlations` | Y | Correlation matrices per group of a stratifier column (e.g. `genhz`); groups smaller than `minimum_observations` are skipped. | `data, properties, stratify_by, methods, config` -> list keyed by group then method: `list(matrix, n_observations, group)` | Calls `safe_correlation`, `.stat_cfg`. Used by `run_comprehensive_correlation_analysis`. |
| `analyze_texture_correlations` | Y | Raw sand/silt/clay correlations plus ILR-transformed correlations (when all three present with > 4 complete rows), with a note about closure bias. | `data, texture_properties, methods, config` -> `list(raw_correlations, ilr_correlations, n_observations?, note)` | Calls `safe_correlation`, `ilr_forward`. Used by `run_comprehensive_correlation_analysis`. |
| `validate_correlation_matrices` | N | Checks each correlation matrix with `validate_correlation_matrix`; issues become warnings only. | `matrices, config` -> `list(valid = TRUE, errors, warnings)` | Calls `validate_correlation_matrix`. Used by `run_comprehensive_correlation_analysis`, `validate_statistical_results`. |
| `generate_correlation_summary` | N | Returns the number of matrices produced. | `correlation_results` -> `list(n_matrices)` | Used by `run_comprehensive_correlation_analysis`. |
| `calculate_condition_number` | N | Ratio of largest to smallest eigenvalue above 1e-12; `NA` for non-square input, `Inf` if none positive. | `matrix` -> numeric | Used by `run_comprehensive_correlation_analysis`. |

##### Statistics: enhanced chain - distributions
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `analyze_property_distributions` | Y | Fits candidate distributions to each property with enough data and runs goodness-of-fit tests. Requires `fitdistrplus`. | `data, properties, config` -> `list(fitted_distributions, distribution_tests, summary)` | Calls `fit_property_distributions`, `perform_distribution_tests`, `assess_overall_distributions`. Used by `analyze_soil_statistics`. |
| `fit_property_distributions` | Y | Fits every candidate family for one property (each `tryCatch`-guarded) and returns the successes ranked best-AIC-first. | `values, property_name, config` -> named list of fit results | Calls `distributions_for_properties`, `fit_single_distribution`, `rank_distribution_fits`. Used by `analyze_property_distributions`. |
| `distributions_for_properties` | Y | Heuristic candidate families: texture -> beta, normal; pH -> normal, gamma; others -> normal, lognormal, gamma, weibull; intersected with `distribution_methods` when set. | `property_name, values, config = NULL` -> character vector | Used by `fit_property_distributions`, `perform_distribution_tests`. |
| `fit_single_distribution` | N | One `fitdistrplus::fitdist` fit (norm, lnorm, gamma, weibull, or beta rescaled to (0,1)); returns `NULL` for < 5 values, non-positive data on positive-support families, or fit failure. | `values, dist_name, property_name, config` -> `list(distribution, params, param_sd, loglik, aic, bic, convergence, n, scale_info, fit_object)` or `NULL` | Used by `fit_property_distributions`, `perform_distribution_tests`. |
| `rank_distribution_fits` | N | Drops NULL fits and orders by ascending AIC. | `fitted_distributions` -> list | Used by `fit_property_distributions`, `perform_distribution_tests`. |
| `perform_distribution_tests` | N | Re-fits candidates and runs `fitdistrplus::gofstat`, grouped by data scale (unscaled vs each beta rescaling). | `values, property_name, config` -> `list(fits, gof)` | Calls `distributions_for_properties`, `fit_single_distribution`, `rank_distribution_fits`. Used by `analyze_property_distributions`. |
| `assess_overall_distributions` | N | Counts properties fitted and mean families per property. | `fitted_distributions, distribution_tests` -> `list(total_properties, avg_distributions_per_property)` | Used by `analyze_property_distributions`. |

##### Statistics: enhanced chain - outliers and descriptive statistics
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `detect_comprehensive_outliers` | Y | Per-property outlier flags by each configured method (IQR, z-score, modified z-score) plus an optional Mahalanobis multivariate screen. | `data, properties, config` -> `list(property_outliers, multivariate_outliers, summary)` | Calls `detect_outliers`, `detect_multivariate_outliers`, `generate_outlier_summary`. Used by `analyze_soil_statistics`. |
| `detect_multivariate_outliers` | N | Mahalanobis distances on complete cases against a chi-square cutoff (`mahalanobis_alpha`, 0.975); repairs a singular covariance with `Matrix::nearPD`. | `data, properties, config` -> `list(outliers, n_outliers, method = "mahalanobis", threshold)` | Used by `detect_comprehensive_outliers`. |
| `generate_outlier_summary` | N | Total outliers as the per-property maximum over methods plus the multivariate count. | `outlier_results` -> `list(total_outliers, property_outlier_counts, multivariate_outlier_count)` | Used by `detect_comprehensive_outliers`. |
| `compute_property_statistics` | Y | Per-property descriptive table: n, missing, mean, sd, range, CV, quartiles, 95% t confidence interval, skewness, kurtosis, Shapiro p-value (`NA` above 5000 values). | `data, properties, config` -> named list per property | Calls `compute_confidence_intervals`, `calculate_skewness`, `calculate_kurtosis`. Used by `analyze_soil_statistics`. |
| `calculate_skewness` | N | Moment skewness using the sample sd; `NA` for n < 3. | `x` -> numeric | Used by `compute_property_statistics`. |
| `calculate_kurtosis` | N | Excess kurtosis; `NA` for n < 4. | `x` -> numeric | Used by `compute_property_statistics`. |

##### Statistics: enhanced chain - results validation and quality report
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_statistical_results` | Y | Validates the correlation, distribution and outlier blocks and computes a validation score. | `correlation_analysis, distribution_analysis, outlier_analysis, property_statistics, config` -> `list(overall_valid, errors, warnings, validation_score, component_validations)` | Calls `validate_correlation_matrices`, `validate_distribution_analysis`, `validate_outlier_analysis`, `calculate_overall_validation_score`. Used by `analyze_soil_statistics`. |
| `validate_distribution_analysis` | N | Warns on unfitted properties, non-converged fits, and non-finite AIC/BIC/loglik/SE; tolerates the flat `_safe` shape. | `distribution_analysis, config` -> `list(warnings)` | Calls `.check_one_distribution`. Used by `validate_statistical_results`. |
| `.check_one_distribution` | N | Per-property helper that produces the distribution warnings. | one property entry -> character vector | Used by `validate_distribution_analysis`. |
| `validate_outlier_analysis` | N | Warns when an outlier rate exceeds `outlier_rate_warn_threshold` (0.15) or the multivariate result is non-finite. | `outlier_analysis, config` -> `list(warnings)` | Calls `.check_one_outlier_property`, `.stat_cfg`. Used by `validate_statistical_results`. |
| `.check_one_outlier_property` | N | Per-property helper for outlier-rate warnings (flat or per-method shape). | one property entry -> character vector | Used by `validate_outlier_analysis`. |
| `calculate_overall_validation_score` | N | Score = max(0, (1 or 0.5) - 0.1 x errors - 0.02 x warnings). | `validation_results` -> numeric | Used by `validate_statistical_results`. |
| `generate_statistical_quality_report` | Y | Composite quality report: overall score, data quality, analysis quality, validation summary, recommendations. | nine args as the `_safe` version -> `list(overall_quality_score, data_quality, analysis_quality, validation_summary, recommendations)` | Calls `calculate_overall_statistics_quality_score`, `calculate_missing_data_improvement`, `assess_correlation_quality`, `assess_distribution_quality`, `assess_outlier_quality`, `generate_analysis_recommendations`, `identify_numeric_soil_properties`. Used by `analyze_soil_statistics`. |
| `calculate_overall_statistics_quality_score` | N | Mean of the finite component scores (data validation, results validation, correlation, distribution, outlier quality); `NA` if none. | five analysis blocks -> numeric | Used by `generate_statistical_quality_report`. |
| `calculate_missing_data_improvement` | N | Reduction in mean NA rate of shared numeric columns between original and processed data. | `original_data, processed_data` -> numeric or `NA` | Used by `generate_statistical_quality_report`. |
| `assess_correlation_quality` | N | Score = 1 - 0.5 x (warnings / matrices). | `correlation_analysis` -> `list(quality_score, n_matrices, n_warnings)` | Used by `calculate_overall_statistics_quality_score`, `generate_statistical_quality_report`. |
| `assess_distribution_quality` | N | Fraction of per-property entries that are valid (non-NULL, fits empty or non-empty). | per-property distribution list -> `list(quality_score, n_properties)` | Same callers as above. |
| `assess_outlier_quality` | N | Score = 1 - overall outlier rate. | `outlier_analysis` -> `list(quality_score, total_outliers, outlier_rate)` | Same callers as above. |
| `generate_analysis_recommendations` | N | Emits at most two fixed recommendations (data quality < 0.8; correlation warnings present). | analysis blocks, `config` -> character vector | Used by `generate_statistical_quality_report`. |

##### Diagnostics: master driver and report generation
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `diagnose_workflow` | Y | End-to-end QA of a simulation workflow: scaffold, component extraction, four sub-diagnostics, performance metrics, weighted score/grade/status, optional plots, recommendations. | `workflow_results`, `original_data = NULL`, `validation_config = NULL` (-> `default_config("validation")`), `generate_plots = TRUE`, `output_dir = NULL`, `verbose` -> `soilSIM_diagnostics` list | Calls `initialize_validation_structure`, `extract_and_validate_components`, `execute_validation_pipeline`, `finalize_validation_results`, `new_soilSIM_diagnostics`. User entry point. |
| `generate_validation_report` | N | Writes a validation report file in html, pdf or markdown; default name `soil_simulation_validation_<timestamp>.<format>` in the working directory. Errors are caught. | `validation_results, output_format = "html", output_file = NULL, include_plots = TRUE, verbose` -> `TRUE`/`FALSE` | Calls `validate_parameters`, `create_report_content`, `generate_html_report`, `generate_pdf_report`, `generate_markdown_report`. |
| `assess_workflow_quality` | N | Turns component results into an overall score, grade, status and critical-issue list. | `validation_results, validation_config, verbose` -> quality-assessment list | Calls `calculate_component_quality_scores`, `calculate_weighted_quality_score`, `determine_quality_grade`, `identify_critical_issues`, `create_quality_assessment`, `get_default_quality_weights`. Used by `execute_validation_pipeline`. |

##### Diagnostics: pipeline scaffolding
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `initialize_validation_structure` | N | Builds the empty result scaffold with slots for each component, metrics, assessment, plots, recommendations and metadata (timestamp, R and package versions). | `start_time, validation_config, output_dir` -> list | Calls `get_package_versions`. Used by `diagnose_workflow`. |
| `extract_and_validate_components` | N | Pulls recognised components out of `workflow_results` (`simulation_data`, `integrated_data`, `gp_models`, `correlation_matrices`, `training_data`) and shallow-checks each data frame. | `workflow_results` -> `components` list | Calls `validate_data_quality`. Used by `diagnose_workflow`. |
| `execute_validation_pipeline` | N | Runs the four sub-diagnostics (each guarded; missing component gives `validation_skipped`), then performance, assessment, plots and recommendations. | `validation_results, components, original_data, validation_config, generate_plots, output_dir` -> updated `validation_results` | Calls the four `diagnose_*` component reporters, `calculate_workflow_performance`, `assess_workflow_quality`, `generate_comprehensive_diagnostics`, `generate_workflow_recommendations`, `track_progress`. Used by `diagnose_workflow`. |
| `finalize_validation_results` | N | Adds `completion_time` and `validation_duration` to the metadata. | `validation_results, start_time` -> list | Used by `diagnose_workflow`. |
| `calculate_workflow_performance` | N | Processing efficiency (share of components present), validation coverage (share of slots not skipped/failed) and a good/poor/unknown label. | `components, validation_results` -> list | Used by `execute_validation_pipeline`. |
| `generate_workflow_recommendations` | N | At most two fixed strings: score below 0.8; any critical issues. | `validation_results` -> character vector | Used by `execute_validation_pipeline`. |

##### Diagnostics: Monte Carlo reporters and checks
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `diagnose_simulation` | N | Monte Carlo QA reporter: data-quality check then convergence, coverage, distribution fidelity and `generate_simulation_diagnostics`, each guarded. | `monte_carlo_results, original_data, config, verbose` -> list with `convergence_assessment`, `coverage_assessment`, `distribution_assessment`, `diagnostics_assessment`, `data_quality` (plus empty `distribution_fidelity`, `simulation_diagnostics` slots) | Calls `validate_data_quality`, `assess_simulation_convergence`, `diagnose_simulation_coverage`, `diagnose_distribution_fidelity`, `generate_simulation_diagnostics`. Used by `execute_validation_pipeline`. |
| `diagnose_simulation_coverage` | N | Checks how well simulated data covers the original parameter space, distributions and `cokey` groups. | `simulation_data, original_data, criteria, verbose` -> `list(parameter_space_coverage, distributional_coverage, group_representation)` | Calls `assess_property_coverage`, `assess_distributional_coverage`, `assess_group_representation`, `validate_properties`. |
| `diagnose_distribution_fidelity` | N | Compares simulated values against the fitted distributions in `simulation_metadata$distribution_parameters` (KS test, moments, quantiles, outlier share). | `simulation_data, simulation_metadata, criteria, verbose` -> `list(distribution_tests, moment_comparisons, quantile_comparisons, outlier_assessment)` | Calls `test_distribution_fidelity`, `compare_distribution_moments`, `compare_distribution_quantiles`, `detect_outliers`. |
| `assess_simulation_convergence` | N | Batch-mean stabilisation: relative change of property means between the last two realization batches; converged if the maximum <= tolerance (0.05). | `simulation_data, criteria` (`n_batches` 5, `tolerance`) -> `list(converged, convergence_metric, assessment_method)` | Used by `diagnose_simulation`. |
| `assess_property_coverage` | N | Range overlap of simulated vs original values and extrapolation beyond 1.2 x half-span. | `sim_values, orig_values, criteria` -> `list(coverage_percentage, extrapolation_detected, coverage_quality)` | Used by `diagnose_simulation_coverage`. |
| `assess_distributional_coverage` | N | 5th-95th percentile span ratio and IQR outlier percentage. | `values, criteria` -> `list(distribution_coverage, outlier_percentage, coverage_adequate)` | Used by `diagnose_simulation_coverage`. |
| `assess_group_representation` | N | Share of `cokey` groups with at least `min_samples_per_group` (10) rows. | `simulation_data, criteria` -> `list(groups_well_represented, underrepresented_groups, representation_adequate)` | Used by `diagnose_simulation_coverage`. |
| `test_distribution_fidelity` | N | Two-sample KS test of simulated values against deterministic `ppoints` quantiles of the fitted distribution. | `simulated_values, param_info, criteria` -> `list(ks_test_p_value, distribution_match, test_method)` | Calls `quantile_from_fit`. Used by `diagnose_distribution_fidelity`. |
| `compare_distribution_moments` | N | Relative mean and variance differences against a reference sample. | `simulated_values, param_info, criteria` -> list with `moment_match_quality` | Calls `quantile_from_fit`. Used by `diagnose_distribution_fidelity`. |
| `compare_distribution_quantiles` | N | Relative differences at probabilities 0.1, 0.5, 0.9. | `simulated_values, param_info, criteria` -> list with quality label | Calls `quantile_from_fit`. Used by `diagnose_distribution_fidelity`. |

##### Diagnostics: correlation reporters and checks
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `diagnose_correlation_structures` | N | Correlation QA reporter: matrix quality, preservation vs simulated data, within-depth correlations, Cholesky checks. | `correlation_matrices, simulation_data, config, verbose` -> list with `matrix_quality`, `preservation`, `depth_specific`, `cholesky`, `data_quality` (plus empty `*_assessment`/`*_validation` slots) | Calls `validate_correlation_matrix_quality`, `diagnose_correlation_preservation`, `diagnose_within_depth_correlations`, `diagnose_cholesky`. Used by `execute_validation_pipeline`. |
| `diagnose_correlation_preservation` | N | Compares simulated Pearson correlations with `global_correlation_matrix`, overall and for the first 5 depths with enough rows. | `original_correlations, simulation_data, criteria, verbose` -> `list(overall_preservation, depth_specific_preservation, property_specific_preservation)` | Calls `safe_correlation`, `assess_correlation_differences`, `assess_depth_correlation_preservation`. |
| `diagnose_within_depth_correlations` | N | Correlation matrices per depth bin (default breaks 0, 15, 30, 60, 100, 200 cm) and their stability across depths. | `simulation_data, criteria, verbose` -> per-bin list plus `correlation_stability` | Calls `assess_correlation_matrix_properties`, `assess_correlation_stability_across_depths`. |
| `diagnose_cholesky` | N | Checks that every supplied matrix can be Cholesky-decomposed and reconstructed. | `correlation_matrices, criteria, verbose` -> `list(decomposition_quality, numerical_stability, reconstruction_accuracy)` | Calls `assess_single_cholesky_decomposition`. |
| `validate_correlation_matrix_quality` | N | Positive-definiteness and worst condition number across all matrices. | `correlation_matrices, criteria` -> `list(positive_definite, condition_number, matrix_quality)` | Used by `diagnose_correlation_structures`. |
| `assess_correlation_differences` | N | Max, mean and RMSE difference on shared row/column names. | `orig_cor, sim_cor, criteria` -> list | Used by `diagnose_correlation_preservation`. |
| `assess_depth_correlation_preservation` | N | Preservation quality (1 - mean absolute difference) for one depth. | `depth_cor, original_correlations, depth, criteria` -> list | Used by `diagnose_correlation_preservation`. |
| `assess_correlation_matrix_properties` | N | Positive-definiteness, condition number and eigenvalue range of one matrix. | `cor_matrix` -> list | Used by `diagnose_within_depth_correlations`. |
| `assess_correlation_stability_across_depths` | N | Stability score from pairwise correlation SD across depth bins; lists unstable depths. | `simulation_data, numeric_properties, criteria` -> list | Used by `diagnose_within_depth_correlations`. |
| `assess_single_cholesky_decomposition` | N | Attempts `chol()`, measures Frobenius reconstruction error and grades stability. | `matrix_data, criteria` -> `list(decomposition_successful, reconstruction_error, numerical_stability)` | Used by `diagnose_cholesky`. |

##### Diagnostics: GP-model reporters and checks
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `diagnose_gp_models` | N | GP QA reporter: performance, prediction smoothness, depth-trend realism and cross-validation, each guarded. Only `type == "stratified_grouped"` property entries are assessed. | `gp_models, training_data, config, verbose` -> `list(model_performance, prediction_quality, depth_trend_realism, cross_validation, training_data_quality)` | Calls `validate_data_quality`, `diagnose_gp_performance`, `diagnose_gp_predictions`, `diagnose_depth_trend_realism`, `perform_gp_cross_validation`. Used by `execute_validation_pipeline`. |
| `diagnose_gp_performance` | N | Training RMSE and R-squared per property and group, then an overall summary. | `gp_models, training_data, criteria, verbose` -> `list(individual_model_performance, overall_performance)` | Calls `assess_single_gp_performance`, `calculate_overall_gp_performance`. |
| `diagnose_depth_trend_realism` | N | Predicts depth trends (0-200 cm by 5) and checks realism and constraint violations. | `gp_models, criteria, verbose` -> list with `constraint_violations` | Calls `predict_gp_depth_trends`, `assess_trend_realism`, `summarize_constraint_violations`, `get_realistic_property_ranges`, `get_realistic_gradients`. |
| `diagnose_gp_predictions` | N | Smoothness of predictions over depths 0-150 by 10. | `gp_models, criteria, verbose` -> list with `prediction_smoothness` | Calls `validate_single_gp_predictions`. |
| `assess_single_gp_performance` | N | Training RMSE (from `calculate_model_diagnostics`) and R-squared for one group model. | `group_model, criteria` -> list | Calls `calculate_model_diagnostics`. Used by `diagnose_gp_performance`. |
| `calculate_overall_gp_performance` | N | Mean R-squared and RMSE across models; "good" if mean R-squared >= 0.6. | `individual_performance` -> list | Used by `diagnose_gp_performance`. |
| `assess_trend_realism` | N | Monotonicity, realistic-value and range checks on predicted depth trends. | `predictions, test_depths, prop, criteria` -> list | Calls `assess_trend_monotonicity`, `assess_realistic_values`. Used by `diagnose_depth_trend_realism`. |
| `summarize_constraint_violations` | N | Aggregates violation counts and types over trend predictions. | `trend_predictions` -> `list(total_violations, violation_types, overall_compliance)` | Used by `diagnose_depth_trend_realism`. |
| `validate_single_gp_predictions` | N | Smoothness = 1 - mean absolute second difference / range; needs >= 3 finite predictions. | `group_model, criteria` -> list with `prediction_quality` | Calls `predict_gp_depth_trends`. Used by `diagnose_gp_predictions`. |
| `perform_gp_cross_validation` | N | Re-fits an exponential-kernel GP with k-fold CV (`n_folds` 5) on scaled depths and reports CV RMSE and R-squared. | `gp_models, training_data, criteria` -> `list(cv_rmse, cv_r_squared, cv_quality, cv_method)` | Calls `k_fold_gp_cv`. Used by `diagnose_gp_models`. |

##### Diagnostics: soil-science reporters and checks
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `diagnose_soil_science_realism` | N | Soil-science QA reporter: property constraints, horizon characteristics, pedological relationships, depth trends. | `simulation_data, original_data, config, verbose` -> list with `property_constraints`, `horizon_characteristics`, `pedological_relationships`, `depth_trend_realism`, `data_quality` | Calls `diagnose_property_constraints`, `validate_horizon_characteristics`, `assess_pedological_relationships`, `validate_simulation_depth_trends`, `validate_data_quality`. Used by `execute_validation_pipeline`. |
| `diagnose_property_constraints` | N | Counts values outside realistic ranges for properties whose column names match the range table, then cross-property and anomaly checks. | `simulation_data, criteria, verbose` -> list with `range_violations`, cross-property and anomaly results | Calls `get_default_property_constraints`, `validate_numeric_ranges`, `assess_cross_property_constraints`, `detect_distribution_anomalies`. |
| `get_default_property_constraints` | N | Default criteria: `property_ranges` plus an unused `enhanced_checks` list. | `()` -> list | Calls `get_realistic_property_ranges`. Used by `diagnose_property_constraints`. |
| `assess_cross_property_constraints` | N | Texture-sum check (`sandtotal`, `claytotal`, `silttotal` within 5 of 100) and `type == "sum"` rules. | `simulation_data, cross_property_rules` -> `list(texture_sum_violations, relationship_violations, overall_compliance)` | Used by `diagnose_property_constraints`. |
| `detect_distribution_anomalies` | N | IQR outlier count across numeric columns with a none/minor/major severity. | `simulation_data, distribution_checks` -> list | Used by `diagnose_property_constraints`. |
| `validate_horizon_characteristics` | N | Fraction of values inside realistic ranges for surface (`hzdept_r <= 30`) and subsurface horizons plus depth-transition score. | `simulation_data, criteria` -> `list(surface_horizon_quality, subsurface_quality, transition_quality)` | Calls `get_realistic_property_ranges`. |
| `assess_pedological_relationships` | N | Texture-closure, clay-CEC and OM-depth relationship scores. | `simulation_data, criteria` -> list of three quality values (`NA` when columns absent) | Used by `diagnose_soil_science_realism`. |
| `validate_simulation_depth_trends` | N | Correlates depth-binned means of simulated vs original shared columns (needs >= 3 common depths). | `simulation_data, original_data, criteria` -> `list(depth_trend_realism, trend_violations, overall_trend_quality)` | Used by `diagnose_soil_science_realism`. |
| `get_realistic_property_ranges` | N | Static table of min/max limits (`clay_total`, `sand_total`, `silt_total`, `ph`, `bulk_density`, `water_retention_third_bar`, `water_retention_15_bar`, `om`, `cec`, `rfv`). | `()` -> named list of `list(min, max)` | Used by `get_default_property_constraints`, `validate_horizon_characteristics`, `diagnose_depth_trend_realism`. |
| `get_realistic_gradients` | N | Static per-property maximum depth gradients. | `()` -> list | Passed as a default criterion in `diagnose_depth_trend_realism`; not consumed by any check. |

##### Diagnostics: overall scoring and grading
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `calculate_component_quality_scores` | N | Computes a score for each of the monte_carlo, correlation, gp_models and soil_science slots that is present and not failed. | `validation_results` -> named list of scores | Calls the four `calculate_*_score` functions. Used by `assess_workflow_quality`. |
| `calculate_monte_carlo_score` | N | Mean of 1.0/0.5 (converged or not), plus coverage and fidelity scores when present. | `mc_validation` -> numeric | Used by `calculate_component_quality_scores`. |
| `calculate_correlation_score` | N | Mean of `1 - 10 x RMSE` (from preservation) and matrix quality when present. | `corr_validation` -> numeric or `NA` | Same caller. |
| `calculate_gp_model_score` | N | Mean of mean R-squared and overall realism score when present. | `gp_validation` -> numeric or `NA` | Same caller. |
| `calculate_soil_science_score` | N | Mean of constraint compliance and pedological adherence when present. | `soil_validation` -> numeric or `NA` | Same caller. |
| `calculate_weighted_quality_score` | N | Weighted mean of component scores; 0.5 when no scores; falls back to an unweighted mean if weighting errors. | `quality_scores, weights` -> numeric | Used by `assess_workflow_quality`. |
| `get_default_quality_weights` | N | Equal 0.25 weights for the four components (returned as a list). | `()` -> list | Used by `assess_workflow_quality`. |
| `determine_quality_grade` | N | Maps a score to Excellent (>= 0.9), Good, Acceptable (>= 0.7), Needs Improvement (>= 0.6), Poor. | `overall_score` -> character | Used by `assess_workflow_quality`. |
| `identify_critical_issues` | N | Lists components with `validation_failed`, low overall score, or failed data-quality checks. | `validation_results, validation_config` -> character vector | Used by `assess_workflow_quality`. |
| `create_quality_assessment` | N | Assembles score, grade, component scores, issues, PASSED/FAILED status (threshold `minimum_acceptable_score`, 0.7), confidence and metadata. | five args -> list | Calls `calculate_confidence_level`. Used by `assess_workflow_quality`. |
| `calculate_confidence_level` | N | Confidence = mean score x (1 - min(variance, 0.2)), clamped to [0, 1]; 0.5 if empty. | `quality_scores` -> numeric | Used by `create_quality_assessment`. |

##### Diagnostics: reports and plots
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `create_report_content` | N | Assembles executive summary, detailed results, plots, recommendations and metadata. | `validation_results, include_plots` -> list | Calls `create_executive_summary`, `create_detailed_results`. Used by `generate_validation_report`. |
| `create_executive_summary` | N | Overall score, status, fixed key-findings text and critical issues. | `validation_results` -> list | Used by `create_report_content`. |
| `create_detailed_results` | N | Component scores plus fixed placeholder text for details and methodology. | `validation_results` -> list | Used by `create_report_content`. |
| `render_report_as_markdown_lines` | N | Renders report content as Markdown lines, one `##` section per element. | `report_content` -> character vector | Calls `render_value_as_lines`. Used by the three report writers. |
| `render_value_as_lines` | N | Recursive nested-bullet renderer; classed non-list objects shown by class name. | `x, indent = 0` -> character vector | Used by `render_report_as_markdown_lines`. |
| `escape_html_text` | N | Escapes `&`, `<`, `>`. | `x` -> character | Used by `generate_html_report`. |
| `generate_html_report` | N | Writes HTML via `rmarkdown` when it and pandoc are available, else escaped `<pre>` text. | `report_content, output_file` -> `TRUE`/`FALSE` | Used by `generate_validation_report`. |
| `generate_markdown_report` | N | Writes the rendered Markdown with `writeLines`. | `report_content, output_file` -> `TRUE`/`FALSE` | Used by `generate_validation_report`. |
| `generate_pdf_report` | N | Writes PDF via `rmarkdown` with tinytex when available, else base `grDevices::pdf()` monospace pages. | `report_content, output_file` -> `TRUE`/`FALSE` | Used by `generate_validation_report`. |
| `theme_soil_diagnostics` | N | ggplot2 theme (minimal, bold title, bottom legend) for the diagnostic plots. | `()` -> ggplot2 theme | Used by `generate_comprehensive_diagnostics`. |
| `save_diagnostic_plot` | N | Saves a plot as an 8x6 in PNG in `output_dir` and returns the path; returns the plot object if no directory or the save fails. | `plot_obj, filename, output_dir` -> path or plot | Used by `generate_comprehensive_diagnostics`. |
| `generate_comprehensive_diagnostics` | N | Builds five independently guarded plot categories: simulated distributions, correlation before/after, GP depth trends, range violations, component quality scores. | `components, validation_results, output_dir` -> `list(monte_carlo_plots, correlation_plots, gp_model_plots, soil_science_plots, summary_plots, plot_generation_status)` | Calls `predict_gp_depth_trends`, `theme_soil_diagnostics`, `save_diagnostic_plot`. Used by `execute_validation_pipeline`. |

#### Design notes and gotchas
- **Two chains, different shapes.** `use_enhanced_chain = FALSE` (default) runs the `_safe` functions, which do no distribution fitting (flat descriptive lists under `fitted_distributions[[prop]]`), IQR-only outliers, no eigen/condition numbers and no stratified/texture blocks. `TRUE` runs the enhanced functions (fit objects keyed by family, three outlier methods, Mahalanobis, stratified and ILR texture correlations). The return shapes are not interchangeable.
- **Known limitation, config nesting.** `default_statistics_config()` nests keys under `$statistical_analysis`, but `analyze_soil_statistics` reads `missing_value_strategy`, `stratify_by_horizon`, `quality_thresholds` and `return_processed_data` from the FLAT top level, so the nested defaults are never consulted for those four (effective defaults: "interpolate", TRUE, `get_default_quality_thresholds()`, FALSE). Give overrides flat, e.g. `analysis_config = list(stratify_by_horizon = FALSE)`. `min_quality_score` and the enhanced functions (via `.stat_cfg`) accept both nested and flat; the `_safe` functions read `minimum_observations` flat only. The `correlation_methods` argument governs; `config$correlation_methods` is unused.
- The result element `correlation_matrices` holds the whole correlation-analysis list (`matrices`, `summary`, `validation`, ...), not a bare matrix list; `print.soilSIM_statistics` reports its "correlation groups" as the number of methods. `processed_data` is `NULL` unless `return_processed_data` is TRUE.
- **Known limitation, unguarded Shapiro test.** `compute_property_statistics` calls `shapiro.test()` unguarded for n <= 5000; a property with < 3 finite values or all-identical values raises an error that is not caught and aborts `analyze_soil_statistics`.
- **Known limitation, threshold units.** `get_default_quality_thresholds()$max_missing_percentage` is 20 (percent) while `validate_data_quality` compares missing fractions (0-1) to it, so it flags no column with the default.
- **Known limitation, `validate_statistical_config`.** All scalar keys plus `correlation_methods` and `missing_value_strategy` are required, so a partial user config fails validation; `default_statistics_config()` passes. Non-strict mode only downgrades numeric-range and over-long-vector problems to warnings. Several default keys (`stratify_by_taxonomy`, `fit_quality_threshold`, `missing_data_threshold`, `quality_recovery_action`, `strict_property_validation`, `error_recovery_action`) are not read by any analysis code.
- **Known limitation, `_safe` validation and reporting are placeholders.** `validate_statistical_results_safe` never sets an error and `overall_valid` is always TRUE; `generate_statistical_quality_report_safe` reports the input data-quality score as the overall score, hardcodes `missing_data_handled = TRUE` and always returns empty recommendations. `validate_correlation_matrices` likewise always returns `valid = TRUE` (warnings only).
- **Known limitation, enhanced quality score.** `calculate_overall_statistics_quality_score` passes the whole `distribution_analysis` object (keys `fitted_distributions`, `distribution_tests`, `summary`) to `assess_distribution_quality`, which expects a per-property list, so that component is always 1.0. The `analysis_quality$distribution_quality` sub-report is computed correctly. `generate_analysis_recommendations` errors if `data_validation$overall_quality$score` is NULL.
- **Distribution fitting.** Candidate families come from a heuristic (`distributions_for_properties`): beta for texture (rescaled to (0,1) with a 0-100 padded domain), normal/gamma for pH, four families otherwise; `distribution_methods` narrows it, and the default list has no weibull. Positive-support families are skipped when any value <= 0; fits need >= 5 values. `perform_distribution_tests` re-fits every candidate (double fitting cost) and groups `gofstat` calls by data scale. `fitdistrplus` is in Imports but checked with `requireNamespace` and a hard `stop()`. Skewness uses the sample sd, so it is not the exact population estimator.
- **Outliers.** `total_outliers` sums the per-property MAXIMUM over methods (not the sum) plus the multivariate count. Mahalanobis uses complete cases and `Matrix::nearPD` repair; `outlier_rate_warn_threshold` (0.15) is an uncalibrated placeholder.
- **Texture closure.** `analyze_texture_correlations` reports raw and ILR correlations side by side because sand/silt/clay sum to 100 and raw correlations are biased by closure. Organic horizons and rock fragments get no special treatment here (`rfv_r` is only a listed property).
- **Conventions.** `diagnose_*` reporters never throw; a failing step becomes `validation_failed = TRUE`, `validation_skipped = TRUE`, `coverage_failed` or `assessment_failed` placeholders. `validate_*` names in this area (`validate_statistical_results`, `validate_statistical_config`, `validate_correlation_matrices`, `validate_distribution_analysis`, `validate_outlier_analysis`, `validate_correlation_matrix_quality`, `validate_horizon_characteristics`, `validate_simulation_depth_trends`, `validate_single_gp_predictions`) are report-style and return lists.
- **Known limitation, integration gap in diagnostics.** The diagnostics layer expects `simulation_data` as a LONG DATA FRAME (`cokey`, `simulation_number`, `hzdept_r`, `hzdepb_r`, property columns), `metadata$distribution_parameters[[prop]] = list(family, fit)` and `correlation_matrices$global_correlation_matrix`. `simulate_monte_carlo()` returns a `[horizon, property, realization]` array without those metadata, so feeding raw simulation output to `diagnose_workflow()` degrades most steps to `validation_failed` or empty results without raising an error. `generate_simulation_diagnostics` (called inside `diagnose_simulation`) needs the array form, which conflicts with the data-frame form the other steps need.
- **Known limitation, result slots and score helpers.** `diagnose_workflow` returns both an empty `gp_model_validation` scaffold and the populated `gp_models_validation`; `diagnose_simulation` and `diagnose_correlation_structures` store step results under keys (`distribution_assessment`, `diagnostics_assessment`; `preservation`, `depth_specific`, `cholesky`) different from the scaffold slots, which stay empty. The score helpers read slots/keys that are never populated (`gp_model_validation`, `preservation_assessment`, `overall_coverage`, `overall_fidelity`, `overall_quality`, `overall_realism_score`, `overall_compliance`, `overall_adherence`). In practice the composite quality score is driven only by the Monte Carlo convergence flag (1.0 or 0.5); other component scores are `NA` and dropped, or the component is absent. The critical-issue rule on a pre-existing `overall_assessment` never fires because that slot is empty when it runs.
- **Known limitation, unweighted scoring.** `get_default_quality_weights()` returns a list, so `weights[names]` is a list and `weighted.mean` errors; the surrounding `tryCatch` falls back to the unweighted mean (a warning is logged). This is pinned by `tests/testthat/test-diagnostics.R`.
- **Known limitation, column-name mismatch.** Soil-science checks use names such as `clay_total`, `ph`, `bulk_density`, `sandtotal`, `claytotal`, `cec7`, `om` (no `_r` suffix, different names), so on SSURGO-named data range, texture-sum and pedology checks typically match nothing and return `NA` or empty results. `soil_science_validation` runs only when `integrated_data` is supplied.
- **Known limitation, criteria defaults.** With `validation_config = NULL`, `default_config("validation")` is a flat list without per-component sub-lists, so each sub-diagnostic gets a NULL config and uses its own defaults. Several default criteria are unused (`min_coverage_percentile`, `max_correlation_difference`, `condition_number_threshold`, `monotonicity_tolerance`, `uncertainty_threshold`, `expected_correlation_ranges`, `gradient_limits`). Correlation preservation samples only the first 5 distinct depths (order of appearance) and compares against the GLOBAL original matrix. `perform_gp_cross_validation` re-fits a fixed exponential kernel on raw training values and does not validate the supplied models.
- **Side effects.** No RNG in `analyze_soil_statistics`; `perform_gp_cross_validation` uses RNG for fold assignment via `k_fold_gp_cv` with no seed set. `verbose = TRUE` temporarily raises the log level via `set_verbose_logging()` and restores `options(soil_workflow_log_config = )` on exit. `diagnose_workflow` writes PNGs (creating `output_dir`) only when `generate_plots` and `output_dir` are set; the correlation plot uses `corrplot` base graphics and falls back to `tempdir()`. ggplot2, `corrplot`, `rmarkdown`, `tinytex`, pandoc are optional (Suggests); missing ones yield empty plot categories or plain-text report fallbacks. `generate_validation_report` names its file `.markdown`/`.html`/`.pdf` after the format string. No network or disk cache use.

#### Configuration and options read
- Options: `ssurgo.verbose` (default of every `verbose` argument), `soil_workflow_log_config` (read and restored via `set_verbose_logging()`), `progress_start_time` (read inside `track_progress`).
- Statistics config keys (flat, or nested under `statistical_analysis` where resolved through `.stat_cfg`): `handle_constant_variables` ("warn"), `stratify_by_horizon` (TRUE), `include_texture_analysis` (TRUE), `minimum_observations` (10), `outlier_methods` (`c("iqr","zscore","modified_zscore")`), `outlier_thresholds` (`list(iqr = 1.5, zscore = 3, modified_zscore = 3.5)`), `detect_multivariate_outliers` (TRUE), `mahalanobis_alpha` (0.975), `outlier_rate_warn_threshold` (0.15), `distribution_methods`, `min_quality_score` (0.6), and flat-only `missing_value_strategy`, `quality_thresholds`, `return_processed_data`.
- Diagnostics config keys: `validation_config$quality_weights`, `$minimum_acceptable_score` (0.7), sub-configs `$monte_carlo`, `$correlation`, `$gp_models`, `$soil_science`, and within them `data_quality_thresholds`, `convergence_criteria` (`tolerance`, `n_batches`), `coverage_criteria`, `distribution_criteria`, `matrix_criteria`, `preservation_criteria`, `depth_criteria`, `cholesky_criteria`, `performance_criteria`, `prediction_criteria`, `realism_criteria`, `cv_criteria` (`n_folds`), `constraint_criteria`, `horizon_criteria`, `relationship_criteria`, `depth_trend_criteria`.
- No environment variables.

#### Handoff contracts
- **Into `analyze_soil_statistics`:** a data frame with `cokey`, `hzdept_r` and numeric SSURGO `*_r` columns (typically the processed horizon table from the data-acquisition/processing area); optional `genhz` for stratified missing-value handling and stratified correlation. `analysis_config` is a (flat) list merged over `default_statistics_config()`.
- **Out of `analyze_soil_statistics`:** class `soilSIM_statistics` (list; `$`/`[[` unchanged) with `correlation_matrices`, `distribution_analysis`, `outlier_analysis`, `property_statistics`, `validation_results`, `analysis_metadata` (timing, methods, counts, `data_quality_score`, `validation_score`), `quality_report`, `data_validation`, `processed_data`. Results are for reporting; the simulation area fits its own correlation and distributions.
- **Into `diagnose_workflow`:** `workflow_results` list with recognised keys `simulation_data` (long data frame), `metadata`, `correlation_structure`, or `integrated_data` (with `original_simulation_data`, `original_metadata`); `gp_models` (a `fit_depth_gp_models()` result with `stratified_grouped` property entries), `correlation_matrices` (with `global_correlation_matrix`), `training_data` (`cokey`, `hzdept_r`, property columns). `original_data` is an optional reference data frame.
- **Out of `diagnose_workflow`:** class `soilSIM_diagnostics` (list) with `workflow_summary` (empty), `monte_carlo_validation`, `correlation_validation`, `gp_model_validation` (empty), `gp_models_validation`, `soil_science_validation`, `performance_metrics`, `overall_assessment` (`quality_score`, `quality_grade`, `component_scores`, `critical_issues`, `workflow_status`, `confidence_level`), `diagnostic_plots`, `recommendations`, `validation_metadata`. `generate_validation_report()` consumes this list and writes a file.
- The two S3 constructors `new_soilSIM_statistics` and `new_soilSIM_diagnostics` and their print/summary methods live in the classes area (`R/classes.R`).

#### Use cases served
- Profile a processed SSURGO horizon table (per-property descriptive statistics, Pearson/Spearman correlation, outliers) with `analyze_soil_statistics()`; vignettes `statistics-diagnostics.Rmd` and `getting-started-monte-carlo.Rmd`.
- Run the richer opt-in analysis (stratified-by-horizon correlations, ILR texture correlation, AIC-ranked distribution fits, multivariate outliers) with `analyze_soil_statistics(use_enhanced_chain = TRUE)`; `statistics-diagnostics.Rmd`, `distribution-fitting-correlations.Rmd`.
- Call the enhanced building blocks directly: `run_comprehensive_correlation_analysis()`, `compute_stratified_correlations()`, `analyze_texture_correlations()`, `fit_property_distributions()`, `distributions_for_properties()`, `detect_comprehensive_outliers()`, `compute_property_statistics()`, `identify_numeric_soil_properties()`.
- Build and check a statistics configuration with `default_statistics_config()` and `validate_statistical_config()`.
- QA a finished simulation workflow (convergence, coverage, distribution fidelity, correlation preservation, GP quality, soil-science realism) with `diagnose_workflow()`; `statistics-diagnostics.Rmd`.
- Inspect a diagnostics result via its summary (component scores, critical issues, recommendations) and export it as HTML/PDF/Markdown with the internal `generate_validation_report()`.


### 4.8 Support layer: utilities, logging, configuration, I/O, parallel dispatch, constants, S3 result classes, package setup
**Files:** `R/utils.R`, `R/logging.R`, `R/config.R`, `R/io.R`, `R/classes.R`, `R/parallel.R`, `R/soilSIM-package.R` (plus `R/constants.R` and the binary `R/sysdata.rda`, described as reference tables). **Layer:** support. **Exported:** 10 of 78 functions (`is_unsuitable`, `classify_horizon_material`, `validate_data_quality`, `default_config`, and the six `new_soilSIM_*()` constructors; the S3 methods are registered with `S3method()`; `new_percentile_rasters` is exported but lives in `R/core-fusion.R`).

#### Purpose and role in the package
This area is the shared foundation that every other subsystem (core statistical engines, the SSURGO and SOLUS100 adapters, the raster fusion orchestrators, diagnostics) calls into. It supplies five things. (1) Horizon-material rules: a single, centralized decision about which soil horizons are unsuitable for property modeling (`is_unsuitable()`) and whether a horizon is organic, mineral or restrictive (`classify_horizon_material()`), combining the structural signal (horizon designation such as `Oi`, `2Oe`, `R`) with the compositional signal (organic matter >= 20 %). (2) Data-quality validation, missing-value handling, outlier detection, correlation and confidence-interval helpers used by the statistics, diagnostics and Monte Carlo engines. (3) A quiet-by-default logging and error-handling framework built on one process-global option, `soil_workflow_log_config`, plus a `verbose` idiom shared by 73 function signatures. (4) Default configuration, parameter validation, configuration merge/load, and file/backup helpers. (5) One `future`/`future.apply` dispatcher, `run_parallel_lapply()`, used by every parallel loop, and the S3 result classes (`soilSIM_simulation`, `soilSIM_statistics`, `soilSIM_gp_models`, `soilSIM_fusion`, `soilSIM_diagnostics`, `soilSIM_property_config`, all inheriting from `soilSIM_result`; `percentile_rasters` is the odd one out, defined with the fusion code) which add readable `print`/`summary`/`plot`/`predict` methods without changing list access. The statistical content is deliberately light: IQR/z-score/modified z-score outlier rules, a weighted completeness score, bootstrap/t/normal confidence intervals and a robust correlation wrapper. The package file also holds the `.onLoad` hook that protects `terra` from a stray `PROJ_LIB`, the roxygen `@importFrom` block and the `globalVariables()` declaration for NSE column names.

#### Data flow
```
verbose arg --> set_verbose_logging() --> options(soil_workflow_log_config)  <-- setup_logging() (explicit, persistent)
                                              |
                                        log_message()  (every file) --> stderr (WARN/ERROR) / stdout (INFO/DEBUG)
                                              |                          [+ rotate_log_file() + log file]
errors   --> handle_workflow_error(): "stop" | "warn" (+status list) | "continue" | "retry" (status list only)
progress --> track_progress() --> log_message("INFO")
parallel --> run_parallel_lapply() --> future.apply::future_lapply (multisession)
                 on error: handle_workflow_error(e, op_name, "warn") --> sequential_fallback() or lapply()

config   default_config() ----+--> merge_configurations() <-- user list
         load_configuration() +        (io.R: JSON / R file, then validate_configuration(), WARN only)
         validate_parameters(): spec-driven argument checks at the top of engines

data     horizon data frame --> is_unsuitable() / classify_horizon_material() / is_organic_material()
                            --> standardize_property_names() (.ssurgo_property_synonyms, get_default_property_mapping)
                            --> validate_data_quality() / validate_numeric_ranges()
         statistics helpers: safe_correlation, detect_outliers (+ _iqr/_zscore/_modified_zscore),
                             compute_confidence_intervals, handle_missing_values (+ _vector), safe_coalesce
         file helpers: read_soil_data / write_soil_data / backup_data / export_workflow_metadata
                       (via read_*_robust, write_excel_with_metadata, create_backup_filename, cleanup_old_backups)

results  engine list --> new_soilSIM_*(x) --> .new_soilSIM(): class(x) <- unique(c(sub, "soilSIM_result", "list"))
                     --> print / summary / plot / predict / as.data.frame methods
```
Layer picture: support (this area, `R/geometry.R`, `R/property-names.R`, `R/cache.R`) -> core (`core-*.R`) -> adapters (`adapter-*.R`, `model-aws.R`) -> orchestrators. Two upward references exist: `.ssurgo_property_synonyms()` (here) holds SSURGO vocabulary data that `R/property-names.R` reads, and `predefined_properties("ssurgo")` in `R/property-names.R` calls into the SSURGO adapter.

#### Function reference

##### Horizon-material classification (`R/utils.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `.is_organic_designated_vec` | N | Structural "is this an O horizon" test. TRUE where `desgnmaster` is `"O"` or the upper-cased, trimmed name matches the regex `(^\|[0-9]+)O` (names such as Oi, Oa, 2Oe, Om; not BO). | `data`, `hzname_col = "hzname"` -> logical vector, all FALSE if the column is absent | Used by `is_unsuitable`, `classify_horizon_material` |
| `.is_restrictive_horizon_vec` | N | Structural "restrictive layer" test: `desgnmaster == "R"`, bedrock names, and the whole words fragipan, duripan, petrocalcic, petrogypsic, cemented, indurated. The `Cr\|Cd\|Cx` and trailing-`m` branches are case-sensitive but run on an upper-cased string, so they never fire. | `data`, `hzname_col = "hzname"` -> logical vector, all FALSE if the column is absent | Used by `is_unsuitable`, `classify_horizon_material` |
| `is_unsuitable` | Y | Centralized "exclude this horizon from property modeling" flag. OR-combines restrictive, organic (unless `exclude_organic`), restriction-depth columns, the `organic_horizon` column, strict-mode rules (`hzdept_r > 250`, transitional C names) and `custom_exclusions` regexes. | `data`, `hzname_col = "hzname"`, `strict_mode = TRUE`, `custom_exclusions = NULL`, `exclude_organic = FALSE`, `verbose` -> logical, length `nrow(data)`, TRUE = unsuitable | Calls `.is_restrictive_horizon_vec`, `.is_organic_designated_vec`, `set_verbose_logging`, `log_message`. Used by the SSURGO acquire, process and infill code, `core-gp.R`, `core-montecarlo.R` |
| `classify_horizon_material` | Y | Labels each horizon `"organic"`, `"mineral"` or `"restrictive"`. Organic if the structural OR the compositional (`om_col >= om_threshold`) signal fires; restrictive overrides organic. Pure: no logging, no options. | `data`, `hzname_col = "hzname"`, `om_col = "om_r"`, `om_threshold = 20` (`ORGANIC_MATERIAL_OM_THRESHOLD`) -> character vector, length `nrow(data)` | Calls the two `.is_*_vec` helpers. Used by `is_organic_material` |
| `is_organic_material` | N | Shorthand `classify_horizon_material(...) == "organic"` for a plain logical organic mask. | same arguments as `classify_horizon_material` -> logical vector | Calls `classify_horizon_material`. Used by the SSURGO infill code (organic-branch pedotransfer and bulk-density logic) |

##### Fusion result naming (`R/utils.R`)

| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `build_depth_window_name` | N | Names a depth window for fusion results. | `window = c(top, bottom)` -> `"<top>-<bottom>"` | Used by `build_ssurgo_prior_source`, `build_solus_likelihood_source`, `execute_fusion_run`, `resolve_fusion_inputs` |

##### Data-quality validation (`R/utils.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `validate_data_quality` | Y | Composite quality assessment: per-column missingness, numeric completeness, an informational IQR outlier count and consistency checks (required columns, duplicate rows) rolled into a weighted score and grade. | `data`, `required_columns`, `numeric_columns`, `quality_thresholds = NULL` (fractions), `verbose` -> plain list: `overall_quality` (`score`, `grade`, `validation_passed`, `component_scores`), `column_assessments` (always empty), `missing_data_summary`, `numeric_data_summary`, `outlier_summary`, `consistency_summary` | Calls `set_verbose_logging`, `log_message`. Used by SSURGO acquire/process, `core-gp.R`, `core-montecarlo.R`, `statistics.R`, `diagnostics.R`, `diagnostics-checks.R`, `read_soil_data` |
| `check_required_columns` | N | Checks that named columns exist and, in `strict_mode`, that `class(x)[1]` matches the given `$type`. No logging. | `data`, `column_specifications`, `strict_mode = TRUE` -> list `missing_columns`, `type_mismatches`, `validation_passed` | No callers in the package |
| `validate_numeric_ranges` | N | Checks numeric columns against `list(min=, max=)` limits; can warn, error at the first violating property, or clip. | `data`, `property_ranges`, `action = "warn"` (`"warn"`, `"error"`, `"clip"`) -> list `range_violations` (per property `n_violations`, `violation_indices`, `out_of_range_values`), `corrected_data` | Used by the SSURGO infill code and `diagnostics.R` |
| `validate_configuration` | N | Structural check of a config list: required sections `data_processing` and `validation`; positive `max_depth`; a valid `missing_value_strategy`; `n_simulations >= 1`; `confidence_level` in (0,1); `log_level` in DEBUG/INFO/WARN/ERROR. | `config` -> `list(valid, errors)` | Used by `load_configuration` (warning only) |
| `get_default_quality_thresholds` | N | Default quality thresholds in PERCENT units: `max_missing_percentage = 20`, `outlier_threshold = 3`, `min_sample_size = 10`, `correlation_threshold = 0.95`. | none -> named list | Used by `statistics.R` (default `quality_thresholds`) |
| `assess_missing_data` | N | Missing-count table via dplyr `summarise_all` and `pivot_longer`. Dead code: not called. | `data`, `thresholds` -> data frame/list | No callers |
| `validate_numeric_data` | N | Per-column numeric check (is_numeric, n_infinite, n_negative, range). Dead code. | `data`, `numeric_columns`, `thresholds` -> list | No callers |
| `assess_outliers` | N | Per-numeric-column IQR outlier percentage. Dead code. | `data`, `thresholds` -> list | Would call `detect_outliers`; no callers |
| `perform_consistency_checks` | N | Duplicate rows and count of `hzdept_r >= hzdepb_r`. Dead code. | `data`, `thresholds` -> list | No callers |
| `calculate_overall_quality_score` | N | Mean of missing/outlier scores with a grade. Dead code, superseded by the inline logic in `validate_data_quality`. | `quality_results` -> list | No callers |

##### Transformation and statistical helpers (`R/utils.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `standardize_property_names` | N | Renames the first present synonym column of each canonical property to its canonical name; other present synonyms are dropped (DEBUG note). | `data`, `property_mapping = NULL`, `target_standard = "ssurgo"`, `verbose` -> renamed data frame | Calls `get_default_property_mapping`. Used by `process_ssurgo_horizons` and component processing (SSURGO process), `core-gp.R` |
| `get_default_property_mapping` | N | `"ssurgo"` -> first 7 entries of the synonym table (`claytotal_r`, `sandtotal_r`, `silttotal_r`, `dbovendry_r`, `ph1to1h2o_r`, `om_r`, `cec7_r`); `"nrcs"` -> a small hand list; else `stop()`. | `standard` -> named list of character vectors | Calls `.ssurgo_property_synonyms`. Used by `standardize_property_names` |
| `.ssurgo_property_synonyms` | N | Single source of truth for SSURGO property aliases: a list keyed by 18 canonical `_r` names (clay, sand, silt, bulk densities, pH, CEC, OM, water contents, AWC, rock fragments, Ksat, EC, CaCO3, ECEC, gypsum, SAR). | none -> named list of alias vectors | Used by `get_default_property_mapping`, and `default_property_synonyms()`, `validate_properties_with_synonyms()` in `property-names.R` |
| `convert_depth_units` | N | Converts depths among cm, m, in, ft via to-cm factors (1, 100, 2.54, 30.48); identity if units equal; errors on unknown unit. | `depths`, `from_unit`, `to_unit`, `round_digits = 2` -> numeric | No callers |
| `safe_coalesce` | N | Priority-ordered coalesce over the existing subset of `column_names`, coercing to `target_type`; WARN and an all-default vector when no column exists. | `data`, `column_names`, `target_type = "numeric"`, `default_value = NA` -> vector | Used by `core-gp.R` |
| `handle_missing_values` | N | Applies a missing-value strategy per column (all numeric columns by default), optionally within `group_by` groups (dplyr grouped mutate). | `data`, `strategy = "interpolate"`, `columns = NULL`, `group_by = NULL`, `verbose` -> data frame | Calls `handle_missing_values_vector`. Used by `statistics.R` (`group_by = "genhz"` when stratified) |
| `handle_missing_values_vector` | N | Vector worker: `remove`, `mean`, `median`, `interpolate` (linear, `approx(rule = 2)`), `forward_fill`; unknown strategy returns `x` unchanged. | `x`, `strategy` -> vector (shorter for `"remove"`) | Used by `handle_missing_values` |
| `safe_correlation` | N | Robust correlation. Matrix mode drops non-numeric, constant and all-NA columns and retries Spearman if Pearson has NA; pair mode needs >= 3 complete cases. Falls back to an identity matrix on error. | `x`, `y = NULL`, `method = "pearson"`, `handle_constant = "warn"`, `verbose` -> matrix or scalar | Used by `statistics.R`, `diagnostics.R`, `diagnostics-checks.R` |
| `compute_confidence_intervals` | N | Confidence interval for a numeric vector: `"normal"`, `"t"` (mean +/- multiplier x sd/sqrt(n)) or `"bootstrap"` (percentile of `n_bootstrap` resamples, ambient RNG). NAs are removed with a WARN. | `data`, `statistic = "mean"`, `confidence_level = 0.95`, `method = "normal"`, `n_bootstrap = 1000` -> list `lower`, `upper`, `estimate`, `confidence_level`, `method` | Used by `statistics.R` (`"t"`, 0.95) |
| `normalize_values` | N | Rescales a vector: `minmax` (constant -> 0.5), `zscore`, `robust` (median/MAD), `quantile` (rank based). | `x`, `method = "minmax"`, `center = TRUE`, `scale = TRUE` -> numeric | No callers |
| `detect_outliers` | N | Outlier flags by `"iqr"`, `"zscore"` or `"modified_zscore"`; default thresholds 1.5, 3, 3.5. | `data`, `method = "iqr"`, `threshold = NULL`, `return_indices = FALSE` -> logical vector or `which()` indices | Calls the three `detect_outliers_*` helpers. Used by the SSURGO infill code, `core-montecarlo.R`, `statistics.R`, `diagnostics.R`, `diagnostics-checks.R` |
| `detect_outliers_iqr` | N | TRUE outside `Q1 - k*IQR` .. `Q3 + k*IQR`. | `x`, `threshold = 1.5` -> logical | Used by `detect_outliers` |
| `detect_outliers_zscore` | N | TRUE where `abs(z) > threshold`. | `x`, `threshold = 3` -> logical | Used by `detect_outliers` |
| `detect_outliers_modified_zscore` | N | TRUE where `abs(0.6745 * (x - median) / MAD) > threshold`. | `x`, `threshold = 3.5` -> logical | Used by `detect_outliers` |

##### File, backup and metadata helpers (`R/utils.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `read_csv_robust` | N | Reads CSV with `readr::read_csv`, falls back to base `read.csv` on error. | `file_path` -> data frame | Used by `read_soil_data` |
| `read_excel_robust` | N | Reads Excel through `readxl` (Suggests; stops if absent). | `file_path`, `sheet_name = NULL` -> data frame | Used by `read_soil_data` |
| `read_tsv_robust` | N | Reads tab-separated text with `readr::read_tsv`, base `read.delim` fallback. | `file_path` -> data frame | Used by `read_soil_data` |
| `write_excel_with_metadata` | N | Writes an xlsx (`openxlsx`, Suggests) with a `Data` sheet and an optional `Metadata` sheet (export date, rows, columns, R version). | `data`, `file_path`, `include_metadata` -> writes file | Used by `write_soil_data` |
| `create_backup_filename` | N | Builds `<base>_backup_<YYYYmmdd_HHMMSS>.<ext>` in `backup_dir` (default: the file's own directory). | `file_path`, `backup_dir = NULL` -> character path | Used by `write_soil_data`, `backup_data` |
| `cleanup_old_backups` | N | Keeps the newest `max_backups` files named `<base>_backup_*` (by mtime) and removes the rest. | `backup_dir`, `base_name`, `max_backups` -> invisible | Used by `backup_data` |
| `rotate_log_file` | N | Renames a log file to `<name>_<timestamp>.<ext>` so a fresh file starts. | `log_file` -> invisible | Used by `log_message` |
| `get_package_versions` | N | Returns installed versions of dplyr, tidyr, terra, soilDB, readr, jsonlite via `installed.packages()`. | none -> named list/character | Used by `export_workflow_metadata`, `core-gp.R`, `diagnostics-checks.R` |
| `extract_execution_summary` | N | Defensive extractor for `processing_metadata` of a workflow-result list; `"Not available"` fallback. | `workflow_results` -> list | Used by `export_workflow_metadata` |
| `extract_configuration_info` | N | Defensive extractor for the configuration part of a workflow result. | `workflow_results` -> list | Used by `export_workflow_metadata` |
| `extract_quality_summary` | N | Defensive extractor for `validation_results`/`quality_report`. | `workflow_results` -> list | Used by `export_workflow_metadata` |
| `extract_data_summary` | N | Defensive extractor for a summary of `processed_data`. | `workflow_results` -> list | Used by `export_workflow_metadata` |

##### Logging and error handling (`R/logging.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `setup_logging` | N | Creates the log directory and stores a persistent process-global `options(soil_workflow_log_config = ...)`, then logs three INFO lines (printed only if the level allows). Not restored automatically. | `log_file = NULL`, `log_level = "INFO"`, `include_timestamp = TRUE`, `max_log_size = 10` (MB) -> config list (visible) | Calls `log_message`. Used by SSURGO acquire (`"DEBUG"`) and `core-montecarlo.R` (`"INFO"`, only when the option is unset) |
| `log_message` | N | Level-filtered logging to console and an optional rotating file. Ambient fallback level is WARN. WARN and ERROR go to `stderr()`, others to stdout. Format `[timestamp] [LEVEL] message [category] - details`. | `level`, `message`, `category = NULL`, `details = NULL` -> NULL invisibly | Calls `rotate_log_file`. Used by every file in the package |
| `set_verbose_logging` | N | If `verbose` is TRUE, sets the option's `log_level` to `raised_level` (assigned, not compared); if FALSE changes nothing. Always returns the prior config so the caller restores it in `on.exit()`. | `verbose`, `raised_level = "INFO"` -> prior config list, invisibly | Used by every function with a `verbose` argument, `track_progress`, `is_unsuitable` |
| `handle_workflow_error` | N | Logs the error (ERROR, plus the deparsed call at DEBUG) and acts by `recovery_action`: `"stop"` raises a fresh error; `"warn"` warns and returns a status list; `"continue"` returns a status list; `"retry"` returns a status list (never loops); anything else logs and stops. | `error`, `context = "Unknown"`, `recovery_action = "stop"`, `max_retries = 3` -> list `status` (`"warning"`, `"error_ignored"`, `"retry"`), `message`, `max_retries` (retry only) | Calls `log_message`. Used by ~100 sites in the core engines, diagnostics, statistics, adapters and `run_parallel_lapply` |
| `track_progress` | N | Throttled INFO progress line with a rough time-remaining estimate, based on the option `progress_start_time`. | `current`, `total`, `message = "Processing"`, `update_frequency = 10`, `verbose` -> NULL invisibly | Calls `set_verbose_logging`, `log_message`. Used by `core-gp.R`, `core-montecarlo.R`, `diagnostics.R`, `diagnostics-checks.R` |

##### Configuration (`R/config.R`) and file I/O (`R/io.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `default_config` | Y | Returns the nested default configuration list (sections `workflow`, `data_processing`, `monte_carlo`, `correlation`, `gp_models`, `validation`, `logging`). | `config_type = "full"` (`"minimal"`, `"validation"` = the bare validation sub-list; any other string returns the full list) -> list | Used by `load_configuration`, SSURGO acquire, `core-gp.R`, `core-montecarlo.R`, `statistics.R`, `diagnostics.R` |
| `validate_parameters` | N | Spec-driven argument check. Each spec may carry `required`, `type`, `range`, `choices`, `min_length`, `max_length`. Absent values skipped unless required. Range and max_length problems are errors only under `strict_mode`. | `parameters`, `parameter_specs`, `strict_mode = TRUE` -> list `valid`, `errors`, `warnings`, `corrected_parameters` (unchanged copy) | Used by SSURGO acquire, `core-gp.R`, `core-montecarlo.R`, `statistics.R`, `diagnostics.R` |
| `merge_configurations` | N | Overlays a user config on the defaults: top-level overwrite, or recursive merge of lists present on both sides (`deep_merge = TRUE`); anything else is replaced wholesale. | `default_config`, `user_config`, `deep_merge = TRUE` -> merged list; NULL user config returns the defaults | Used by `load_configuration`, SSURGO process, `core-montecarlo.R`, `statistics.R` |
| `export_workflow_metadata` | N | Writes a JSON snapshot (`workflow_info`, `execution_summary`, `configuration`, `quality_assessment`, optional `data_summary`) with `jsonlite::write_json`. | `workflow_results`, `output_path`, `include_data_summary = TRUE`, `verbose` -> TRUE/FALSE (errors logged, not raised) | Calls `get_package_versions`, the four `extract_*` helpers. No callers |
| `read_soil_data` | N | Reads a data file with format auto-detection (csv, xlsx/xls, rds, txt; unknown extension -> csv); optionally scores it with `validate_data_quality` and logs a WARN below 0.7. | `file_path`, `file_type = "auto"`, `validate_on_load = TRUE`, `sheet_name = NULL`, `verbose` -> data frame | Calls `read_csv_robust`, `read_excel_robust`, `read_tsv_robust`, `validate_data_quality`. No callers |
| `write_soil_data` | N | Writes csv/xlsx/rds, first copying an existing target to a timestamped backup; creates the directory. | `data`, `file_path`, `file_type = "csv"`, `include_metadata = TRUE`, `create_backup = TRUE`, `verbose` -> TRUE/FALSE | Calls `create_backup_filename`, `write_excel_with_metadata`. No callers |
| `backup_data` | N | Copies a file to a timestamped backup and prunes older ones; stops if the source is missing or the copy fails. | `source_path`, `backup_dir = NULL`, `max_backups = 5` -> backup path | Calls `create_backup_filename`, `cleanup_old_backups`. No callers |
| `load_configuration` | N | Loads a JSON or R config file (`source(path)$value`), deep-merges it over `default_config()`, and optionally validates (warn only). Missing file -> WARN and defaults. | `config_path`, `config_type = "auto"`, `validate_config = TRUE`, `verbose` -> config list | Calls `default_config`, `merge_configurations`, `validate_configuration`. Used by the SSURGO validation-workflow code in `adapter-ssurgo-acquire.R` |

##### Parallel dispatch (`R/parallel.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `run_parallel_lapply` | N | Runs `FUN` over `X` with `future.apply::future_lapply` on a `multisession` plan (workers default `max(1, detectCores() - 1)`, clamped to `length(X)`); `<= 1` worker runs plain `lapply` without touching the plan. Restores the caller's plan in `on.exit()`, forwards the log config to workers, and on error (with `catch_errors = TRUE`) warns and runs `sequential_fallback()` or `lapply`. | `X`, `FUN`, `...`, `n_cores = NULL`, `future_seed = FALSE`, `op_name`, `sequential_fallback = NULL`, `catch_errors = TRUE` -> list in `X` order | Calls `log_message`, `handle_workflow_error`. Used by `maybe_adjust_soil_data_depth_trend`, `simulate_profile_depths` (SoilProfileCollection method), `process_cokeys_parallel`, `run_parallel_simulation` |

##### S3 constructors, methods and helpers (`R/classes.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `.new_soilSIM` | N | Shared constructor: stops unless `x` is a list, then sets `class(x) <- unique(c(subclass, "soilSIM_result", "list"))`. | `x`, `subclass` -> classed list | Used by all `new_soilSIM_*` |
| `print.soilSIM_result` | S3 | Base print: `<class>` line and `Components:` names. Fallback for any class without its own method (e.g. `soilSIM_fusion`, `soilSIM_statistics` summary). | `x` -> invisible `x` | Dispatched by `print()` |
| `summary.soilSIM_result` | S3 | Base summary; just calls `print`. | `object` -> printed | Dispatched by `summary()` |
| `.fmt_num` | N | Formats a scalar with `formatC(format = "g")`; returns `"NA"` for NULL, non-numeric, non-scalar or NA. | `x`, `digits = 3` -> string | Used by the print/summary methods |
| `new_soilSIM_simulation` | Y | Tags a Monte Carlo result list as `soilSIM_simulation`. | `x` (list) -> classed list | Called by `simulate_monte_carlo` |
| `print.soilSIM_simulation` | S3 | Prints properties, realizations, horizons, success rate (x100 %), quality score, processing time (s). | `x` -> invisible `x` | Calls `.fmt_num` |
| `summary.soilSIM_simulation` | S3 | `print` plus the dimensions of `simulation_data`. | `object` -> invisible `object` | Calls `print.soilSIM_simulation` |
| `as.data.frame.soilSIM_simulation` | S3 | Returns `simulation_data` if already a data frame, else `as.data.frame(simulation_data, ...)` (a 3-D array is flattened to long form by base R). | `x`, `...` -> data frame | Dispatched by `as.data.frame()` |
| `plot.soilSIM_simulation` | S3 | ggplot2 histogram (30 bins) of all realizations for one property; needs `simulation_data` to be an array `[horizon, property, realization]`. Message and NULL if ggplot2 is missing or no array. | `x`, `property = NULL` (first property; `match.arg`) -> invisible `x` | Dispatched by `plot()` |
| `new_soilSIM_statistics` | Y | Tags a statistics result as `soilSIM_statistics`. | `x` (list) -> classed list | Called by `analyze_soil_statistics` |
| `print.soilSIM_statistics` | S3 | Prints properties analyzed, quality score, number of correlation groups. | `x` -> invisible `x` | Calls `.fmt_num` |
| `new_soilSIM_gp_models` | Y | Tags a GP model set (one entry per property plus `model_summary`) as `soilSIM_gp_models`. | `x` (list) -> classed list | Called by `fit_depth_gp_models` |
| `print.soilSIM_gp_models` | S3 | Lists property names (all names except `model_summary`) and each `n_groups`. | `x` -> invisible `x` | Dispatched by `print()` |
| `predict.soilSIM_gp_models` | S3 | Predicts the fitted mean at new depths for one property and group, picking `object[[property]]$models[[group]]` (first group by default, with a message when several exist). | `object`, `new_depths`, `property`, `group = NULL`, `...` -> numeric vector of fitted means (no interval) | Calls `predict_gp_depth_trends`. Used by `plot.soilSIM_gp_models` |
| `plot.soilSIM_gp_models` | S3 | ggplot2 line of the predicted mean depth trend, default depths `seq(0, 150, by = 5)`; caption notes no interval. | `x`, `property = NULL`, `group = NULL`, `new_depths = NULL` -> invisible `x` | Calls `predict.soilSIM_gp_models` |
| `new_soilSIM_fusion` | Y | Tags a per-property raster fusion result as `soilSIM_fusion`. | `x` (list) -> classed list | Called by `run_fusion` (both return paths, `core-fusion.R`) |
| `plot.soilSIM_fusion` | S3 | Base/`terra::plot` panels for Prior, Likelihood and Posterior: prior and likelihood panels are the layer whose probability is closest to 0.5; the posterior is the first SpatRaster among `mu`, `value`, `alpha`, `shape` or any SpatRaster in `x$posterior`. Sets and restores `par(mfrow)`. | `x`, `...` -> invisible `x` (message and NULL if no raster panels) | Dispatched by `plot()` |
| `new_soilSIM_diagnostics` | Y | Tags a diagnostic report as `soilSIM_diagnostics`. | `x` (list) -> classed list | Called by `diagnose_workflow` |
| `print.soilSIM_diagnostics` | S3 | Prints status (`overall_status`, `status` or `overall_assessment$workflow_status`), quality score and grade, and section names. | `x` -> invisible `x` | Calls `.fmt_num` |
| `summary.soilSIM_diagnostics` | S3 | `print` plus component scores, number of critical issues and the first 10 recommendations. | `object` -> invisible `object` | Calls `print.soilSIM_diagnostics` |
| `new_soilSIM_property_config` | Y | Tags a property-configuration list as `soilSIM_property_config`. | `x` (list) -> classed list | Called by `default_property_config`, `create_custom_property_config` |
| `print.soilSIM_property_config` | S3 | Prints the number of properties and the first 20 property names. | `x` -> invisible `x` | Dispatched by `print()` |

##### Package file (`R/soilSIM-package.R`)
| Function | Exp | What it does | Key inputs -> returns | Calls / used by |
|---|---|---|---|---|
| `.onLoad` | N | Package load hook: if the environment variable `PROJ_LIB` is non-empty, calls `Sys.unsetenv("PROJ_LIB")`. Silent, idempotent, no-op otherwise. | `libname`, `pkgname` (unused) -> NULL | Run by R on load; protects `terra::resample` used to align SSURGO and SOLUS grids |

The same file also holds: the `"_PACKAGE"` block (the `?soilSIM` topic with one section per subsystem), the `@importFrom` block (stats, Hmisc, Matrix, fitdistrplus, dplyr, rlang, tidyr, jsonlite, readr, tools, utils), the internal null-coalescing operator `%||%` (`if (is.null(x)) y else x`, used package-wide) and `utils::globalVariables()` listing about 100 NSE column names.

##### Constants (`R/constants.R`, all internal, `@noRd`) and reference tables
| Object | Exp | Value and meaning | Used by |
|---|---|---|---|
| `DEFAULT_MAX_DEPTH_CM` | N | 250 cm: maximum profile depth default. | `default_config`, SSURGO acquire/process/infill, `core-gp.R`, `core-montecarlo.R` |
| `RANGE_FALLBACK_HALFWIDTH` | N | 2: when only the `_r` value exists, missing `_l`/`_h` bounds become `_r -/+ 2` (depths and `comppct`). A placeholder, not an uncertainty estimate. | `core-simulation.R`, `core-montecarlo.R` |
| `SAXTON_RAWLS_RANGE_FRAC` | N | 0.15: nominal +/-15 % band around Saxton-Rawls pedotransfer estimates. | SSURGO infill (`compute_saxton_rawls`) |
| `ORGANIC_MATERIAL_OM_THRESHOLD` | N | 20 (percent OM): compositional cutoff for organic material. | `classify_horizon_material` default, SSURGO infill |
| `ORGANIC_BULK_DENSITY_FLOOR` | N | 0.05 g/cm3: dbovendry/dbthirdbar floor on organic horizons (mineral floor is 0.3). | SSURGO infill (`apply_basic_range_limits`) |
| `ORGANIC_MATTER_PARTICLE_BD`, `MINERAL_SOIL_PARTICLE_BD` | N | 0.11 and 1.45 g/cm3: particle densities in the mixing model `Db = 100 / (om/0.11 + (100 - om)/1.45)`. | SSURGO infill (`estimate_organic_bulk_density`) |
| `ORGANIC_BD_RANGE_FRAC` | N | 0.2: nominal +/-20 % band around the organic bulk-density point estimate. | SSURGO infill |
| `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` | N | 20 cm: `remove_organic_layer` returns a group unchanged when its total O thickness is >= 20 cm. | `core-simulation.R` |
| `ORGANIC_WTHIRDBAR_CEILING`, `ORGANIC_WFIFTEENBAR_CEILING`, `ORGANIC_AWC_CEILING`, `ORGANIC_CEC_CEILING` | N | 90, 70, 0.7, 400: upper range limits for organic horizons (the CEC ceiling is shared by cec7, cec82 and ecec). | SSURGO infill (`apply_basic_range_limits`) |
| `TEXTURE_FRACTION_COLUMNS` | N | The clay, sand and silt column names, in each spelling simulation data uses. | `core-gp.R` |
| `kssl_property_matrices`, `kssl_texture_matrices` (in `R/sysdata.rda`) | N | Two bundled reference tables of KSSL-derived correlation matrices keyed by generalized horizon (`genhz`): property-property matrices, and sand/silt/clay matrices. Built from `data-raw/` scripts; reached only through `.kssl_property_matrices()` and `.kssl_texture_matrices()` in `core-correlations.R`. They cover the original property vocabulary; newer properties get an identity extension. | `build_kssl_fallback_matrix`, `simulate_ssurgo_mapunit_draws` |

Related constants defined elsewhere: `OM_TO_SOC_FACTOR` (`core-simulation.R`), `SOLUS_RESTRICTION_CENSOR_CM` (`adapter-solus.R`), `CACHE_TTL_SECONDS` (`cache.R`, exported), `SSURGO_SIM_PROPERTY_COLUMNS` (`adapter-ssurgo-simulate.R`, exported).

##### S3 class reference
All classes except `percentile_rasters` share the base `soilSIM_result` and `list` classes; `$`, `[[` and `names()` behave exactly as on the plain list.

| Class (class vector) | Constructor | Produced by | Key fields expected by methods | Methods |
|---|---|---|---|---|
| `soilSIM_simulation` | `new_soilSIM_simulation(x)` | `simulate_monte_carlo` | `metadata` (`properties`, `n_realizations`, `n_horizons`, `success_rate`, `processing_time`), `quality_assessment$overall_quality_score`, `simulation_data` (array `[horizon, property, realization]` or data frame) | `print`, `summary`, `as.data.frame`, `plot` |
| `soilSIM_statistics` | `new_soilSIM_statistics(x)` | `analyze_soil_statistics` | `analysis_metadata$properties_analyzed`, `quality_report$overall_quality_score`, `correlation_matrices$matrices` | `print` (summary falls back to the base method) |
| `soilSIM_gp_models` | `new_soilSIM_gp_models(x)` | `fit_depth_gp_models` | one entry per property with `models` (named by group) and `n_groups`, plus `model_summary` | `print`, `predict`, `plot` |
| `soilSIM_fusion` | `new_soilSIM_fusion(x)` | `run_fusion` | `prior` and `likelihood` (each `values`, `probs`), `posterior` (SpatRaster elements), plus `dist`, `route`, `n_fallback_cells` | `plot` (print and summary use the base method) |
| `soilSIM_diagnostics` | `new_soilSIM_diagnostics(x)` | `diagnose_workflow` | `overall_assessment` (`workflow_status`, `quality_score`, `quality_grade`, `component_scores`, `critical_issues`), `recommendations` | `print`, `summary` |
| `soilSIM_property_config` | `new_soilSIM_property_config(x)` | `default_property_config`, `create_custom_property_config` | `properties` or the list itself (named by property) | `print` |
| `soilSIM_result` (base) | added by `.new_soilSIM` to every object above | - | any list | `print` (class line and `Components:`), `summary` (= print) |
| `percentile_rasters` | `new_percentile_rasters(x)` (exported, `core-fusion.R`) | the user, before calling `fuse_property` | a list of `terra::SpatRaster` percentile-value layers; class is `c("percentile_rasters", class(x))` | `fuse_property.percentile_rasters` (S3 dispatch to the raster-native fusion; see the fusion section) |

#### Design notes and gotchas
- **Quiet by default.** With no configuration the option `soil_workflow_log_config` is unset and `log_message()` falls back to `list(log_file = NULL, log_level = "WARN", include_timestamp = TRUE)`. Levels are DEBUG=1, INFO=2, WARN=3, ERROR=4; messages below the ambient level, or with an unknown level, are dropped silently. WARN and ERROR lines go to stderr, INFO and DEBUG to stdout.
- **The `verbose` idiom.** Every function with a `verbose` argument (default `getOption("ssurgo.verbose", FALSE)`) starts with `.old_log_cfg <- set_verbose_logging(verbose)` and `on.exit(options(soil_workflow_log_config = .old_log_cfg), add = TRUE)`. `verbose = TRUE` raises the level to INFO for that call, including helpers with no `verbose` argument; `verbose = FALSE` changes nothing, so an outer `TRUE` still applies to nested calls. `options(ssurgo.verbose = TRUE)` flips the whole package.
- **`set_verbose_logging` assigns, not compares.** With an explicit `setup_logging(log_level = "DEBUG")`, a call with `verbose = TRUE` lowers the level to INFO for its duration. DEBUG lines are reachable only through `setup_logging(log_level = "DEBUG")`.
- **`setup_logging` is persistent.** It sets a process-global option that is never restored. A hand-built config that sets `log_file` but lacks `max_log_size` breaks `log_message` (`file_size_mb > NULL`); configs from `setup_logging()` always carry it.
- **`handle_workflow_error`.** `"stop"` loses the original condition class (fresh `stop()`); `"retry"` only returns a status list and never loops; `"warn"` both warns and returns a list.
- **`track_progress`** logs only when `current %% update_frequency == 0` or `current == total`. The start time is set only when a call with `current == 1` passes the throttle, so the time estimate can be meaningless without one.
- **`.onLoad` and PROJ_LIB.** On load, a non-empty `PROJ_LIB` environment variable is unset. A stray system value pointing at an incompatible external GDAL/PROJ install would segfault `terra::resample()`, which the fusion pipeline uses to align SSURGO and SOLUS grids. It is silent, idempotent and a no-op when the variable is unset.
- **Organic-horizon policy.** `is_unsuitable(exclude_organic = FALSE)` flags O horizons by default; the SSURGO infill pipeline is the only caller that passes `TRUE`, so it can estimate organic-appropriate properties. The organic test is inclusive (structural OR compositional), and restrictive beats organic. The `Cr|Cd`, fragipan `x` and trailing-`m` restrictive patterns are matched in the original case; the `is_unsuitable` strict-mode patterns are case-sensitive on the raw name.
- **Two quality-threshold vocabularies.** `validate_data_quality()` uses fractions (0.2, 0.8); `get_default_quality_thresholds()` uses percent (20). `validation_passed` uses `min_completeness` (default 0.8). `read_soil_data` warns on its own at 0.7. Only `max_missing_percentage` and `min_completeness` are read; `max_outlier_percentage` and `min_numeric_columns` are accepted but unused. Steps 2 and 3 of `validate_data_quality` assign their `tryCatch` fallbacks with `<-` (local), so those fallbacks are discarded.
- **`default_config()` quirk.** An unknown `config_type` silently returns the full config. `logging$log_level` and `monte_carlo$random_seed` in the config are not consumed by `setup_logging` or the simulators.
- **`standardize_property_names` drops** duplicate synonym columns beyond the first present. **`handle_missing_values(strategy = "remove")`** returns a shorter vector, which cannot be assigned back into a data frame.
- **RNG.** No `set.seed()` in this area. `compute_confidence_intervals(method = "bootstrap")` uses the ambient RNG; `run_parallel_lapply` only forwards `future_seed`.
- **Parallel.** Workers are fresh `multisession` R processes: `run_parallel_lapply` re-sets the log option inside each dispatched element, but needs soilSIM installed and attached (not just `load_all`) for `future`'s global detection. Callers whose `FUN` touches the RNG (Monte Carlo, profile perturbation, GP fitting) pass `future_seed = TRUE` (or an integer). The caller's `future::plan()` is snapshotted and restored on both success and error.
- **Side effects.** Disk: `setup_logging` (log dir/file), `rotate_log_file`, `write_soil_data`, `backup_data`, `export_workflow_metadata`. Network: none. Options written: `soil_workflow_log_config`, `progress_start_time`.
- **Plotting.** ggplot2 stays in Suggests: `plot.soilSIM_simulation` and `plot.soilSIM_gp_models` print a message and return NULL invisibly if it is absent; `plot.soilSIM_fusion` uses `terra::plot`.
- **Dead or unreferenced helpers** (kept in the source, not on the pipeline): `check_required_columns`, `convert_depth_units`, `normalize_values`, the five `assess_*`/`validate_numeric_data`/`perform_consistency_checks`/`calculate_overall_quality_score` helpers, and the file helpers `read_soil_data`, `write_soil_data`, `backup_data`, `export_workflow_metadata` (reachable with `soilSIM:::`).

#### Configuration and options read
- Options: `soil_workflow_log_config` (list: `log_file`, `log_level`, `include_timestamp`, `max_log_size`, `start_time`; written by `setup_logging`, `set_verbose_logging` and every `on.exit` restore; read by `log_message`, `set_verbose_logging`, `run_parallel_lapply`); `ssurgo.verbose` (default of every `verbose` argument); `progress_start_time` (read and written by `track_progress`).
- Environment: `PROJ_LIB` (read and unset in `.onLoad`).
- Config keys: `default_config()` defines them and `validate_configuration()` reads `data_processing$max_depth`, `data_processing$missing_value_strategy`, `monte_carlo$n_simulations`, `monte_carlo$confidence_level`, `logging$log_level`; `load_configuration()` merges user files onto `default_config()`.
- Constants: `DEFAULT_MAX_DEPTH_CM` (in `default_config`), `ORGANIC_MATERIAL_OM_THRESHOLD` (in `classify_horizon_material`); the rest of `R/constants.R` is consumed by other areas.

#### Handoff contracts
- **Horizon data frames** given to `is_unsuitable()` / `classify_horizon_material()` need a horizon-designation column (`hzname` by default) and optionally `desgnmaster`, `om_r`, `hzdept_r`, `restriction_top`, `is_potentially_restrictive`, `missing_required_properties`, `organic_horizon`; they return logical/character vectors aligned to `nrow(data)`.
- **`validate_data_quality()`** takes a data frame plus optional `required_columns`/`numeric_columns` and returns an unclassed list; callers read `$overall_quality$score`, `$grade`, `$validation_passed`.
- **Engines wrap their result lists** with `new_soilSIM_*()`: the input must be a list (else an error); the return is the same list with class `c(sub, "soilSIM_result", "list")`. Downstream code may keep using `$` access; only `print`, `summary`, `plot`, `predict`, `as.data.frame` change.
- **Parallel callers** supply `X`, a `FUN` taking one element first, an `op_name`, and (for stochastic work) `future_seed`; they get a list in `X` order and must be ready for the sequential fallback (a zero-argument closure) or pass `catch_errors = FALSE`.
- **Config consumers** receive a nested list from `default_config()` / `load_configuration()`; `validate_parameters()` returns `list(valid, errors, warnings, corrected_parameters)` and the caller decides whether to stop.
- **Logging contract:** any function may call `log_message(level, message, category, details)`; visibility is controlled only through `verbose` or `setup_logging()`.

#### Use cases served
- Flag unsuitable or organic horizons before modeling: `is_unsuitable()`, `classify_horizon_material()` (`data-acquisition-processing.Rmd`).
- Assess data quality of a horizon table: `validate_data_quality()` (`data-acquisition-processing.Rmd`, `statistics-diagnostics.Rmd`).
- Inspect and reuse baseline settings: `default_config()` (`statistics-diagnostics.Rmd`).
- Turn on narration for one call or globally: `verbose = TRUE` or `options(ssurgo.verbose = TRUE)` (`data-acquisition-processing.Rmd`, `raster-native-fitting-fusion.Rmd`).
- Work with results as objects: `print()`, `summary()`, `plot()`, `predict()`, `as.data.frame()` on `soilSIM_simulation`, `soilSIM_gp_models`, `soilSIM_diagnostics`, `soilSIM_fusion` results (`getting-started-monte-carlo.Rmd`, `gp-modeling-multivariate-adjustment.Rmd`, `statistics-diagnostics.Rmd`, `raster-fusion-ssurgo-solus.Rmd`).
- Tag raster percentile lists for the raster-native fusion dispatch: `new_percentile_rasters()` (`raster-native-fitting-fusion.Rmd`).
- Load, merge and validate a configuration file (internal): `load_configuration()`, `merge_configurations()`, `validate_parameters()`.

---

## 5. How everything connects

Section 4 describes each area on its own. This section shows the **pipelines** that run through them:
which function calls which, and what object is handed from one stage to the next. Entry points that a
user calls are marked `[E]` (exported) or `[I]` (internal: `soilSIM:::`).

### 5.1 Area dependency map

Arrows mean "calls into". Support is called from everywhere and is omitted from most arrows.

```
                              +-----------------------------+
   users / vignettes -------> |  ORCHESTRATORS              |
                              |  run_fusion* [I]            |
                              |  simulate_ssurgo_mapunit_   |
                              |  draws [E], simulate_       |
                              |  monte_carlo [E]            |
                              +--------------+--------------+
                                             |
        +------------------+-----------------+------------------+------------------+
        v                  v                 v                  v                  v
 SSURGO adapter      SOLUS adapter     Profile/component   GP depth layer     Fusion core
 (4.1, 4.2)          (4.2)             simulation (4.6)    (4.5)              (4.3)
 acquire->process    fetch_solus_*     simulate_cokey_     apply_local_gp_    fuse_property_
 ->infill->simulate                    generalized,        adjustments,       adaptive, update_
        |                  |           simulate_component_ fit_depth_gp_      prior, fuse_texture_
        |                  |           composition         models             group, remarginalize_*
        |                  |                 |                  |                  |
        +------------------+--------+--------+------------------+------------------+
                                    v
                   Distribution fitting, ILR, correlations, Monte Carlo (4.4)
                   fit_percentile_triplet, quantile_from_fit, ilr_*, simulate_monte_carlo,
                   KSSL matrices (core-correlations.R + sysdata.rda), raster fits (4.2)
                                    |
                                    v
   Support (4.8): logging, config, classes (S3), utils (is_unsuitable, validation), cache, parallel

   Statistics & diagnostics (4.7) reads the output of the above; nothing feeds back into simulation.
   AWS / Van Genuchten (4.6) is a leaf: nothing in the fusion path calls it.
```

Cross-area reach-backs worth knowing (all verified in source):

- `core-montecarlo.R` calls `core-fusion.R` (`fuse_observed_data_into_priors()` fuses observed data
  into the fitted priors before correlated draws) and `core-gp.R` calls `simulate_monte_carlo()` once per
  component.
- `core-simulation.R`'s `simulate_cokey_generalized()` uses the KSSL matrices (`core-correlations.R`) and
  ILR helpers (`core-distributions.R`).
- `utils.R`'s `predefined_properties("ssurgo")` reaches into the SSURGO adapter for the property lookup
  (`build_ssurgo_property_lookup()`), inside a `tryCatch`.
- `core-fusion.R` (a core file) contains the internal orchestrators that call both adapters; it is the
  one file that spans layers.

### 5.2 Pipeline A: tabular Monte Carlo from SSURGO

Goal: turn SSURGO's low/representative/high tables for an area into correlated, depth-structured
realizations and QA statistics. Demonstrated by `vignettes/getting-started-monte-carlo.Rmd`.

```
WKT polygon
  |
  v  fetch_ssurgo_data [I] -> download_ssurgo_tabular [I]           (4.1)
        validate WKT (geometry.R) -> mukeys via soilDB::mukey.wcs -> SDA SQL (mapunit x component x chorizon
        x chfrags x restrictions) -> rock-fragment aggregation -> restriction flags -> component recovery
        -> on-disk cache (cache_dir)
  |  returns list(ssurgo_data = horizon data frame with <prop>_l/_r/_h, metadata, ...)
  v  process_ssurgo_data [E]  (process_ssurgo_horizons + process_ssurgo_components + prepare_ssurgo_for_infill)
  |  cleaned, standardized names, soil-aware outlier policy, derived columns
  v  process_soil_properties_comprehensive [E]   (or infill_ssurgo_data [I], a thin wrapper)
  |  Phase 1 foundation (sand/silt/clay, bulk density, om, rfv) -> Phase 2 water retention (Saxton-Rawls)
  |  -> Phase 3 remaining properties; six-strategy hierarchy per property; organic horizons kept and
  |  given organic-appropriate estimates
  v  simulate_monte_carlo [E]                                       (4.4)
  |  config -> filter horizons -> fit_percentile_triplet per horizon/property (texture via ILR)
  |  -> optional fuse_observed_data_into_priors -> correlation matrix (user / estimated / KSSL fallback)
  |  -> Gaussian-copula draws -> ilr_inverse -> constraints -> diagnostics
  |  returns soilSIM_simulation  (simulation_data 3-D array horizon x property x realization + metadata)
  v  (optional) depth structure                                     (4.5)
  |     fit_depth_gp_models [E] (regional) or apply_local_gp_adjustments [E] (per component)
  |     -> apply_depth_gp_to_simulation [I] / apply_gp_depth_trends [E]
  v  analyze_soil_statistics [E] / diagnose_workflow [E]            (4.7)
        soilSIM_statistics / soilSIM_diagnostics
```

Handoff objects: horizon data frame (`cokey`, `hzname`, `hzdept_r`, `hzdepb_r`, `<prop>_l/_r/_h`,
`unsuitable_horizon`) -> `soilSIM_simulation` (`$simulation_data`, `$metadata`, `$correlation_structure`)
-> long data frame for GP and diagnostics.

### 5.3 Pipeline B: SSURGO map-unit simulation (the prior side of fusion)

`simulate_ssurgo_mapunit_draws()` [E] is the SSURGO adapter's production simulator. It differs from
Pipeline A in that it simulates the *whole component/horizon structure per map unit* and applies GP
depth trends by default.

```
aoi (SpatVector) + depth window(s) + requested_properties + seed
  |
  v  ssurgo tabular cache (keyed by AOI alone)  --miss-->  download_ssurgo_tabular [I]
  v  infill_ssurgo_data [I]                                        organic horizons kept
  v  classify_genhz                                                genhz per horizon (for KSSL matrices)
  v  attach_osd_boundary_distinctness                              adds bound_sd from OSD distinctness
  v  simulate_component_composition [E]                            sim_comppct per component
  v  build_kssl_fallback_matrix -> simulate_cokey_generalized [I]  per cokey: ILR texture + copula over
  |                                                                properties (independent fallback if a
  |                                                                joint draw fails)
  v  maybe_adjust_soil_data_depth_trend                            per cokey: adjust_one_cokey_depth_trend
  |     -> apply_local_gp_adjustments [E] -> joint copula depth adjustment (or gp_quantile_retrofit)
  v  aggregate_depth_window_by_replicate                           thickness-weighted window mean per replicate
  => draws data frame [mukey, cokey, simulation_number, <sim columns>, top, bottom]
     (named list "top-bottom" when several depth_windows are requested)
  v  percentiles_from_draws -> rasterize_mukey_percentiles         P05, P25, P50, P75, P95 SpatRasters
  => prior percentile list  list(values = ..., probs = ...)
```

`fetch_ssurgo_percentiles()` [E] wraps the whole chain (mukey raster + draws + percentiles) in one call.

### 5.4 Pipeline C: SSURGO x SOLUS100 raster fusion

Demonstrated by `raster-fusion-ssurgo-solus.Rmd`, `raster-native-fitting-fusion.Rmd`,
`raster-fusion-perpixel-awc.Rmd`.

```
run_fusion(aoi, property_config, top, bottom) [I]          (single property, single window)
  |  build_cache_key / cache_get_valid_percentiles  (30-day disk cache; kinds "mukey_grid", "ssurgo_tabular",
  |  "ssurgo", "solus", "texture_group", "osd_series")
  |
  |-- prior:      Pipeline B (fetch_ssurgo_mukey_raster + simulate_ssurgo_mapunit_draws + percentiles_from_draws)
  |               or raw per-mukey draws (raw_draws fusion) held in memory for the call
  |-- likelihood: fetch_solus_percentiles  (soilDB::fetchSOLUS, depth-window averaging with
  |               solus_depth_window_weights; P025 / P50 / P975)
  |-- resampling: "down" (default: SOLUS grid) or "up" (SSURGO's native finer grid)
  v  align_prior_likelihood -> fuse_property_adaptive               (4.3)
  |     align_percentile_probs -> resolve_property_dist (normal/beta/gamma/lognormal/metalog/auto)
  |     -> fuse_adaptive: <= 80,000 cells: fuse_general_kde ; larger: fuse_closed_form
  |     lognormal: fuse_lognormal_adaptive ; metalog: fuse_metalog_adapter
  v  posterior list(mu, sigma | alpha, beta | shape, rate, percentiles P1..P99, route, n_fallback_cells)
  => new_soilSIM_fusion(prior, likelihood, posterior, dist, dist_source, route, ...)

run_fusion_group(aoi, "texture", ...) [I]                  (sand/silt/clay jointly)
  |  shared simulation -> per-member SOLUS -> fuse_texture_group (ILR bivariate normal per cell,
  |  ilr_inverse) => three posterior rasters that sum to 100

run_fusion_multiproperty(aoi, property_configs, depth_windows) [I]
  |  ONE simulate_ssurgo_mapunit_draws(depth_windows = ...) + one batched fetchSOLUS per window
  |  => result[[property_id]][["<top>-<bottom>"]] (soilSIM_fusion leaves), consistent NA masks
```

The `seed` argument on the SSURGO simulation entry points and the three `run_fusion*` functions gives
opt-in reproducibility (default `NULL` = stochastic).

### 5.5 Pipeline D: per-pixel ensembles and available water capacity

```
extract_mukey_joint_ensemble(aoi, depth_windows) [I]   -> per-mukey joint realizations across properties/windows
run_fusion_multiproperty(..., simplify = TRUE)          -> posterior rasters per property and window
  v remarginalize_ensemble_to_posterior [E]             re-express each mukey's joint ensemble on the
  |                                                     posterior CDF of every pixel (copula preserved)
  v remarginalize_awc [E]                               per-pixel Saxton-Rawls available water capacity
  |    (rock_fragment = TRUE, soc_to_om = 1.724, tile_rows, restriction_depth from
  |     fetch_solus_restriction_depth [I] to truncate below bedrock)
  => awc_cm percentile rasters (P05..P95), n_kept, windows_used
```

### 5.6 Pipeline E: profile, depth and water storage (stand-alone)

```
simulate_profile_depths(mukey, n_simulations, seed) [I]            S3 generic: mukey or SoilProfileCollection
  fetch_ssurgo_aws_data (SDA) -> simulate_component_composition (sim_comppct per component)
  -> SoilProfileCollection (one profile per component) -> per profile simulate_and_perturb_soil_profiles:
       simulate_soil_profile_thickness (top-down or bottom-up, tri_dist) -> query_osd_distinctness
       (fetch_osd_horizons_cached: 30-day cache of soilDB::fetchOSD) -> aqp::perturb (thickness, then
       boundaries) -> clamp to the l/h depth bounds
  -> aqp::combine -> evaluate_simulated_depths (optional QC)
compute_aws(sim_data) [I]:   soilDB::ROSETTA (network) -> simulate_vg_aws -> van_genuchten [E] at -33 and
                             -1500 kPa -> aqp::slab over 0-5, 5-15, 15-30, 30-60, 60-100 cm -> AWHC per slab
```

### 5.7 Pipeline F: regional GP depth models (training path)

```
NRCS/SSURGO component x horizon data
  -> prepare_nrcs_training_data [E]  (validation, name standardization, grouping, small-group drop)
  -> fit_depth_gp_models [E]         (per property x group: GPfit, optional cross-validated hyperparameters)
  -> soilSIM_gp_models               (print / summary / plot / predict methods)
  -> predict_gp_depth_trends [E], validate_gp_models [E], export_gp_models / load_gp_models [I]
  -> apply_nrcs_trend_adjustments [E] -> apply_gp_depth_trends [E]     (apply to simulated data)
```

### 5.8 Object and data contracts between areas

| Passed from -> to | Object | Shape |
|---|---|---|
| Acquisition -> processing -> infill | SSURGO horizon frame | one row per horizon: `mukey, cokey, chkey, compname, hzname, hzdept_r, hzdepb_r`, `<prop>_l/_r/_h` for 15 properties (e.g. `sandtotal, claytotal, silttotal, dbovendry, om, rfv, wthirdbar, wfifteenbar, ph1to1h2o, cec7, caco3, ec, ecec, gypsum, sar`), `unsuitable_horizon`, restriction flags |
| Infill -> Monte Carlo | infilled horizon frame | `_l/_r/_h` triplets filled wherever the infilling hierarchy could estimate them (remaining gaps become NA and the horizon/property is skipped) |
| Monte Carlo -> GP / diagnostics | `soilSIM_simulation` | `$simulation_data` array `[horizon, property, realization]`, `$metadata`, `$correlation_structure` |
| Cokey simulation -> depth adjustment | long draws frame | `mukey, cokey, simulation_number, hzdept_r, hzdepb_r, <short-code properties>, bound_sd` |
| SSURGO adapter -> fusion | percentile list | `list(values = list(P05..P95 SpatRaster), probs)`; optional raw draws per mukey |
| SOLUS adapter -> fusion | percentile list | `list(values = list(P025, P50, P975), probs = c(0.025, 0.5, 0.975))` |
| Fusion -> user | `soilSIM_fusion` | `$prior`, `$likelihood`, `$posterior` (parameter rasters + `percentiles` `P1..P99`), `$dist`, `$route` |
| Regional GP -> application | `soilSIM_gp_models` | list of per-property, per-group fitted GP models plus `model_summary` |
| Any engine -> diagnostics | classed result | `soilSIM_simulation`, `soilSIM_gp_models`, `soilSIM_statistics`; diagnostics reads long data frames |

Property-id vocabulary: adapters use two spellings that must be mapped: SSURGO/SOLUS long names
(`claytotal`, `dbovendry`, `ph1to1h2o`, `wthirdbar`) versus the short simulation columns
(`clay_total`, `db`, `ph`, `wr_3b`). `property_to_sim_column()` [E] is the mapping function.

---

## 6. Use cases

Each use case gives the goal, the functions to use (entry point first), inputs, outputs, and where it
is demonstrated. "Vignette" refers to `vignettes/<name>.Rmd`.

**U1. Propagate SSURGO uncertainty into a tabular ensemble.** Fetch and clean SSURGO for an area, infill
gaps, and draw correlated realizations for every horizon. Use `fetch_ssurgo_data()` [I] ->
`process_ssurgo_data()` -> `process_soil_properties_comprehensive()` -> `simulate_monte_carlo()`. Input: a WKT
polygon and a property list. Output: a `soilSIM_simulation` (`$simulation_data`). Vignettes:
`getting-started-monte-carlo`, `data-acquisition-processing`.

**U2. Sample from any percentile-described distribution.** Given `low/rep/high` (or many percentiles) from
any product, fit and sample. Use `fit_percentile_triplet()` + `quantile_from_fit()`, the family fitters, and
`compare_percentile_methods()`; `simulate_from_percentiles()` [I] for arbitrary percentile counts (linear
CDF, spline or KDE). Vignette: `distribution-fitting-correlations`.

**U3. Simulate texture that always sums to 100.** Use the ILR route: `ilr_forward()`/`ilr_inverse()`, or
let `simulate_monte_carlo()` handle it through the default `composition_groups$texture`. Also the
per-cell equivalent in fusion (`fuse_texture_group`). Vignettes: `distribution-fitting-correlations`,
`bayesian-updating`.

**U4. Control cross-property correlation.** Supply a `correlation_matrix`, set `auto_correlation = TRUE`,
or opt into `correlation_fallback = "kssl_global"` (bundled KSSL matrices by generalized horizon). Use
`simulate_monte_carlo()`, `classify_genhz()`, `ensure_positive_definite_matrix()`,
`validate_correlation_matrix()`. Vignette: `distribution-fitting-correlations`.

**U5. Model soil property depth trends with Gaussian processes.** Fit regional models
(`prepare_nrcs_training_data()` -> `fit_depth_gp_models()`) and predict (`predict_gp_depth_trends()`, or
`predict()` on the result), or fit per component on the fly (`apply_local_gp_adjustments()`). Vignette:
`gp-modeling-multivariate-adjustment`.

**U6. Give realizations realistic vertical structure.** Apply the joint depth-by-property copula (default
`vertical_correlation_method = "joint_copula"`) or the older quantile retrofit through
`apply_gp_depth_trends()`, `adjust_simulation_depthwise()`, `apply_depth_gp_to_simulation()` [I]. Vignette:
`gp-modeling-multivariate-adjustment`.

**U7. Gap-fill SSURGO.** Six-strategy infilling per property (interpolation within/among components,
horizon-name means, depth-weighted values, related-property estimation, group fallback), Saxton-Rawls
water retention, rock-fragment and organic-horizon estimates. Use `process_soil_properties_comprehensive()`,
`infill_missing_property_data()`, `impute_rfv_values()`, `infill_water_retention_saxton_rawls_integrated()`,
plus `is_unsuitable()`/`classify_horizon_material()` for horizon eligibility. Vignette:
`data-acquisition-processing`.

**U8. Handle organic horizons correctly.** Keep O horizons at their true depth and estimate organic bulk
density, water retention, CEC, pH and rock-fragment volume (never overwriting reported values); or explicitly
strip a thin organic layer with `remove_organic_layer()`. Use `is_unsuitable(exclude_organic = TRUE)`,
`classify_horizon_material()`, `simulate_ssurgo_mapunit_draws()`.

**U9. Produce per-map-unit percentile products (prior rasters).** `fetch_ssurgo_percentiles()` for one
property/window, or `simulate_ssurgo_mapunit_draws()` + `percentiles_from_draws()` [I] for control.
Output: `P05..P95` `SpatRaster`s on the gSSURGO grid. Vignette: `raster-fusion-ssurgo-solus`.

**U10. Get SOLUS100 percentile layers for a depth window.** `fetch_solus_percentiles()` (trapezoidal
depth averaging) and `fetch_solus_percentiles_multiproperty()`; `closest_solus_depth_slice()` and
`solus_depth_window_weights()` for the depth logic; `fetch_solus_restriction_depth()` [I] for depth to
bedrock. Vignette: `raster-fusion-ssurgo-solus`.

**U11. Fuse SSURGO and SOLUS100 into a posterior map.** `run_fusion()` [I] for one property, `run_fusion_group()`
[I] for a composition group (texture), `run_fusion_multiproperty()` [I] for many properties and depth windows
from one simulation. Output: `soilSIM_fusion` with prior, likelihood, posterior parameter rasters and
percentiles; plot with `plot()`. Vignettes: `raster-fusion-ssurgo-solus`, `raster-native-fitting-fusion`.

**U12. Fuse two arbitrary sources.** With your own percentile rasters: `fuse_property()` on
`new_percentile_rasters()` inputs or `fuse_adaptive()`; on plain numbers: `fuse_normal_normal()`,
`fuse_beta()`, `fuse_gamma()`, `fuse_distribution()`, or `update_prior()` for arbitrary sample vectors.
Vignettes: `bayesian-updating`, `raster-native-fitting-fusion`.

**U13. Update a prior with observed data (tabular).** Pass `observed_data` to `simulate_monte_carlo()` so
each horizon's fitted prior is fused with observations before drawing (`fuse_observed_data_into_priors()`
via `fuse_property()`). Vignette: `bayesian-updating`.

**U14. Per-pixel uncertainty and available water capacity.** Combine `extract_mukey_joint_ensemble()` [I],
`run_fusion_multiproperty(simplify = TRUE)` [I], `remarginalize_ensemble_to_posterior()` and
`remarginalize_awc()` (optionally with `restriction_depth`) for per-pixel AWC percentiles that preserve
cross-property correlation. Vignette: `raster-fusion-perpixel-awc`.

**U15. Simulate soil profiles (depths and composition).** `simulate_component_composition()` for
component percentages; `simulate_profile_depths()` [I] to perturb horizon thicknesses and boundaries using
OSD distinctness. Vignette: `profile-depth-simulation`.

**U16. Add a new data-source adapter.** Implement, in a new `adapter-<source>.R`, (1) a fetch function that
returns a percentile list (`list(values = list(P.. SpatRaster), probs)` on a known grid), (2) optional
depth-window logic, and (3) an entry in the orchestrators' property config (`solus_variable`-style key);
reuse the core unchanged (`fuse_property_adaptive()`, `fit_*_raster()`, `simulate_monte_carlo()`).
Contract details: [5.8](#58-object-and-data-contracts-between-areas). Naming rule from `CONTRIBUTING.md`:
`<verb>_<source>_<object>()`; generic-core functions never name a data source.

**U17. Available water storage via ROSETTA and Van Genuchten.** `compute_aws()` [I] (network) and
`van_genuchten()` to evaluate curves; `infill_water_retention_saxton_rawls_integrated()` for the
pedotransfer route. Vignette: `aws-van-genuchten`.

**U18. Describe a dataset statistically.** `analyze_soil_statistics()` (correlations, distributions, outliers,
per-property statistics, quality report) and the individual analysis functions. Vignette:
`statistics-diagnostics`.

**U19. Quality-check a whole workflow.** `diagnose_workflow()` combines simulation, correlation, GP and
integration checks into a scored report; `validate_gp_models()`, `validate_statistical_results()`,
`validate_data_quality()`. Vignette: `statistics-diagnostics`.

**U20. Reproducible runs and caching.** Seeds (`seed`, `random_seed`), the 30-day disk cache
(`build_cache_key()`, `cache_get()`, `cache_set()`), `CACHE_TTL_SECONDS`, quiet-by-default logging with
`verbose = TRUE`. See [7](#7-configuration-and-options-reference).

**U21. Downstream integration in another project.** The SOLUS and SSURGO simulation functions were
exported for use by the reanalysis platform: `fetch_ssurgo_percentiles()`, `simulate_ssurgo_mapunit_draws()`,
`fetch_solus_percentiles()`, `solus_depth_window_weights()`, `property_to_sim_column()`, and the per-pixel
`remarginalize_*` functions provide the SSURGO Monte Carlo prior and SOLUS depth harmonization without
re-implementing them.

---

## 7. Configuration and options reference

### 7.1 Function arguments that are shared across the package

| Argument | Where | Meaning |
|---|---|---|
| `verbose` | nearly every function that logs | Default `getOption("ssurgo.verbose", FALSE)`. `TRUE` shows INFO-level narration for that call only. |
| `seed` | `simulate_monte_carlo()`, `simulate_ssurgo_mapunit_draws()`, `fetch_ssurgo_percentiles()`, `extract_mukey_joint_ensemble()`, `run_fusion*()`, `simulate_profile_depths()` | Opt-in reproducibility. `NULL` (default) leaves the RNG stream alone. Seeds the sequential stream and the parallel `future.seed`. |
| `parallel`, `n_cores` | Monte Carlo (used above `parallel_threshold` = 1000 realizations), GP per-cokey processing, depth-trend adjustment, profile-depth simulation | Dispatch through `run_parallel_lapply()` (`future` multisession). Requires the package to be installed and attached (workers reload it). |
| `config` / `simulation_config` | Monte Carlo, GP, statistics, diagnostics | A list overlaid on the defaults by `merge_configurations()`. Monte Carlo accepts either the nested shape (`list(monte_carlo = list(...))`) or a flat list, which `normalize_monte_carlo_config()` nests. |
| `requested_properties` | SSURGO simulation entry points | Restricts the Monte Carlo to the properties actually needed (the per-cokey GP fit dominates cost). Honored only with `vertical_correlation_method = "joint_copula"`. |
| `resampling` | `run_fusion*()` | `"down"` (default, SOLUS100 grid) or `"up"` (SSURGO's native, finer grid). |
| `depth_windows` / `top_depth`, `bottom_depth` | SSURGO/SOLUS adapters, `run_fusion*()` | Depth window in cm, measured from the true ground surface (organic horizons included). |

### 7.2 The default configuration (`default_config()`)

Returned as a nested list; `config_type = "minimal"` returns only `data_processing`, `monte_carlo$n_simulations`,
and `validation$run_validation`; `"validation"` returns just the `validation` block.

| Section | Keys and defaults |
|---|---|
| `workflow` | `version = "1.0.0"`, `description` |
| `data_processing` | `max_depth = 250` (cm, `DEFAULT_MAX_DEPTH_CM`), `exclude_unsuitable_horizons = TRUE`, `depth_units = "cm"`, `missing_value_strategy = "interpolate"` |
| `monte_carlo` | `n_simulations = 100`, `distribution_type = "triangular"`, `confidence_level = 0.95`, `random_seed = 12345` |
| `correlation` | `method = "pearson"`, `minimum_samples = 30`, `handle_missing = "pairwise.complete.obs"` |
| `gp_models` | `grouping_strategy = "auto"`, `min_profiles_per_group = 3`, `min_observations_per_group = 15`, `optimize_hyperparameters = TRUE` |
| `validation` | `run_validation = TRUE`, `quality_threshold = 0.7`, `generate_plots = TRUE`, `max_outlier_percentage = 5` |
| `logging` | `log_level = "INFO"`, `log_file = NULL`, `include_timestamp = TRUE` |

### 7.3 Monte Carlo configuration (`default_monte_carlo_config()`, under `config$monte_carlo`)

| Key | Default | Effect |
|---|---|---|
| `distribution_type` | `"triangular"` | Fallback family when a property has no `property_distributions` entry (`"auto"` resolves per horizon from the triplet's skew). The fitted family travels with each fit. |
| `lh_percentile` | `c(0.05, 0.95)` | Probabilities the SSURGO low/high values are assumed to represent. |
| `property_distributions` | `list()` | Per-property family overrides, e.g. `list(claytotal = list(family = "beta", bounds = c(0, 100)))`. |
| `composition_groups` | texture: members `(sandtotal, silttotal, claytotal)`, pseudo `(ilr1, ilr2)` | Properties simulated jointly in ILR space. Members are positional roles. |
| `max_depth` | 250 | Horizons deeper than this are dropped. |
| `auto_correlation` | `FALSE` | `TRUE` estimates the cross-property correlation from the data (across horizons, grouped by genhz when available). |
| `correlation_fallback` | `"identity"` | When estimation is infeasible: `"identity"` (independent) or `"kssl_global"` (bundled KSSL matrices). |
| `vertical_correlation_method` | `"joint_copula"` | Depth-to-depth correlation in `apply_gp_depth_trends()`: joint Kronecker copula, or `"gp_quantile_retrofit"`. |
| `vertical_correlation_gating` | `FALSE` | Optional `bound_sd`-based discontinuity gating of the copula's depth kernel. |
| `parallel_threshold` | 1000 | Parallel path only above this many realizations. |
| `min_quality_score`, `min_success_rate`, `outlier_threshold`, `max_outlier_rate`, `min_data_points`, `error_recovery_action`, `strict_property_validation`, `strict_unsuitability`, `apply_physical_constraints`, `normalization_method`, `quality_thresholds` | see `default_monte_carlo_config()` | Quality control, error handling, constraint switches. Several toggles are defined but not read (see [8](#8-known-limitations-and-open-issues)). |

### 7.4 Property configuration for fusion (`property_config`)

| Key | Meaning |
|---|---|
| `id` | Simulation-side property id (short code such as `clay`, `ph`, `soc`; see `property_to_sim_column()`). |
| `solus_variable` | SOLUS100 variable name (falls back to `id`). |
| `dist` | `"normal"`, `"beta"`, `"gamma"`, `"lognormal"`, `"metalog"` or `"auto"`. |
| `bounds`, `boundedness` | Bounds for beta; boundedness code (default `"b"`). |
| `auto_skew_threshold` | Skew proxy threshold for `"auto"` (default 0.15). |
| `composition_group` | Name of a composition group (texture) for joint fusion. |
| `prior_fusion_method` | `"raw_draws"`, `"percentile"`, or `NULL`. Raw-draws is the default for auto/normal/beta/gamma/lognormal; percentile-reconstruction otherwise. |

### 7.5 Statistics and diagnostics configuration

`default_statistics_config()` merges `default_config("full")` with a `statistical_analysis` block (strata,
texture, strategy, methods, thresholds, quality keys); helpers look keys up nested-first, then flat. Four keys
are read flat only and must be overridden flat (see [8](#8-known-limitations-and-open-issues)).
`default_diagnostics_config(context, crs)` returns validation defaults for a context. `validate_statistical_config()`
reports problems without throwing.

### 7.6 R options

| Option | Purpose |
|---|---|
| `ssurgo.verbose` | Default for every `verbose` argument. `options(ssurgo.verbose = TRUE)` turns on INFO narration package-wide. |
| `soil_workflow_log_config` | Internal: the active logging config `list(log_file, log_level, include_timestamp)`. `setup_logging()` sets it; `set_verbose_logging()` raises it for one call and restores it with `on.exit()`. |
| `progress_start_time` | Internal: clock for `track_progress()`. |

### 7.7 Environment variables

`PROJ_LIB`: unset by `.onLoad()` when present, because a stray value silently crashes `terra::resample()` on
some Windows setups. If it is set before R starts and `terra` has already touched PROJ, the in-R fix cannot help;
unset it in the shell before starting R.

### 7.8 Caches and files the package writes

| What | Where | Lifetime / key |
|---|---|---|
| Raster/percentile/tabular results (kinds `mukey_grid`, `ssurgo_tabular`, `ssurgo`, `solus`, `texture_group`, `osd_series`) | `tools::R_user_dir("soilSIM", "cache")`, one `<key>.rds` per entry | 30 days (`CACHE_TTL_SECONDS`); key = AOI + id + depth window + kind (`digest`). No purge function: delete files to refresh. Rasters are stored `terra::wrap()`ped. |
| SSURGO tabular cache used by `download_ssurgo_tabular()` | the `cache_dir` you pass | keyed by AOI + properties + flags, 30-day age check on file mtime |
| OSD series horizons | same package cache (`osd_series`) | keyed by series name |
| Log file | only if `setup_logging(log_file = )` is called | rotated by `rotate_log_file()` |

### 7.9 Package constants

| Constant | Value | Meaning |
|---|---|---|
| `DEFAULT_MAX_DEPTH_CM` | 250 | Default maximum depth (cm). |
| `RANGE_FALLBACK_HALFWIDTH` | 2 | Fallback half-width when `_l`/`_h` are missing. |
| `SAXTON_RAWLS_RANGE_FRAC` | 0.15 | Relative half-range applied to Saxton-Rawls estimates (no native interval). |
| `ORGANIC_MATERIAL_OM_THRESHOLD` | 20 | Organic matter (%) at or above which a horizon is organic material. |
| `ORGANIC_BULK_DENSITY_FLOOR`, `ORGANIC_BD_RANGE_FRAC` | 0.05, 0.2 | Organic bulk-density floor and relative range. |
| `ORGANIC_MATTER_PARTICLE_BD`, `MINERAL_SOIL_PARTICLE_BD` | 0.11, 1.45 | Particle densities in the Adams-style organic bulk-density model. |
| `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` | 20 | `remove_organic_layer()` strips only groups thinner than this. |
| `ORGANIC_WTHIRDBAR_CEILING`, `ORGANIC_WFIFTEENBAR_CEILING`, `ORGANIC_AWC_CEILING`, `ORGANIC_CEC_CEILING` | 90, 70, 0.7, 400 | Upper bounds for organic-horizon estimates. |
| `OM_TO_SOC_FACTOR` | 1/1.724 | Organic matter to organic carbon (Van Bemmelen). |
| `CACHE_TTL_SECONDS` (exported) | 30 days | Cache time-to-live. |
| `SOLUS_RESTRICTION_CENSOR_CM` | 201 | SOLUS100 restriction-depth right-censoring; values at or above become `Inf`. |
| `FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION`, `FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS`, `FUSE_POSTERIOR_DEFAULT_PROBS` | 0.1, `c(0.01, 0.99)`, 1/5/10/25/50/75/90/95/99 % | Fusion defaults. |
| `SSURGO_SIM_PROPERTY_COLUMNS` (exported) | character vector of short simulation columns | Columns aggregated by the SSURGO pipeline (e.g. `db, wr_3b, wr_15b, rfv, ph, cec, soc, sand_total, ...`). |

### 7.10 Bundled reference data

`R/sysdata.rda` holds KSSL correlation matrices for nine properties (`dbovendry`, `wthirdbar`, `wfifteenbar`,
`ph1to1h2o`, `cec7`, `om`, `rfv`, `ilr1`, `ilr2`) keyed by generalized horizon, plus texture matrices. `om` maps to
the KSSL `soc` column. Properties absent from the matrices (`caco3`, `ec`, `ecec`, `gypsum`, `sar`) simulate
uncorrelated with everything else. Provenance: `data-raw/build_kssl_reference_correlations.R`.

---

## 8. Known limitations and open issues

Compiled from the code (all verified while writing this reference) and the package's issue tracker. None
of these blocks normal use, but each changes what you should trust.

### 8.1 Behavior worth knowing (by design)

- **SSURGO low/high are treated as 5th/95th percentiles** (`lh_percentile`), an overridable assumption;
  SSURGO does not state them as exact percentiles.
- **Correlation is within a horizon only.** Vertical (depth-to-depth) structure comes from the GP layer.
- **`sim_comppct`** is derived as `round(sum of 1000 triangular draws / 100)`: an unusual construction kept
  as-is.
- **Raw-draws fusion** improves the prior side only; the SOLUS likelihood has no raw-draws equivalent, and
  raw draws are held only in memory for one call, so a fresh simulation runs even when the percentile cache
  is warm.
- **Texture marginal percentiles do not sum to 100**; only the ILR-inverse point estimate does.
- **Vignette data are cached snapshots** and predate the organic-horizon and rock-fragment fixes; live
  results can differ.
- **`resampling = "up"`** gives SSURGO's native grid with many more cells but no extra SOLUS information.
- **Metalog moments** (`metalog_moments_raster()`) are new glue code with no independently validated
  reference: spot-check before production use.
- **Depth windows** always include organic horizons; there is no mineral-surface datum unless you call
  `remove_organic_layer()`.

### 8.2 Defects found in the code (not fixed)

Logged in the package's known-issues tracker (`planning-docs/KNOWN_ISSUES_TRACKER.md`) by area. The ones a
user is most likely to hit:

| Area | Defect |
|---|---|
| Acquisition | `fetch_ssurgo_data()`'s default `properties` are short names the query does not match, so only `rfv` is requested by default: pass the long SSURGO names explicitly. |
| Processing | `process_ssurgo_data()` cuts at 250 cm regardless of `max_depth` and validates even when `validate_results = FALSE`. |
| Rock fragments | Horizon totals are capped at 95; `impute_rfv_values()` overwrites reported `rfv_l`/`rfv_h`. |
| Monte Carlo | Config toggles `apply_range_constraints`, `apply_sum_constraints`, `apply_relationship_constraints`, `use_robust_methods`, `preserve_correlations`, `minimum_observations` are never read; a fused `linear_cdf` posterior has no median knot, so correlation estimation silently falls back to identity. |
| GP | `apply_depth_gp_to_simulation()` counts failed (NULL) cokeys as successes; `adjust_simulation_depthwise()`'s `primary_property` has no numeric effect; it breaks for a single depth. |
| Profile / AWS | `compute_aws()` can misattribute depths when `simulate_vg_aws()` skips a row; `simulate_vg_aws()` resets the global RNG with `set.seed(123)`; `sim_comppct` is not seeded by `seed`. |
| Fusion | `run_fusion_multiproperty()` always fetches the mukey raster even with warm caches; a config with no `solus_variable` fails with a cryptic `fetchSOLUS()` error; `update_prior()` percentile names collide if two probabilities round to the same whole percent. |
| Cache | `build_cache_key()` hashes only the first geometry of the AOI. |
| Statistics / diagnostics | The composite quality score is effectively the Monte Carlo convergence flag (scoring reads slots that nothing populates); `diagnose_workflow()` expects a long data frame and metadata that `simulate_monte_carlo()` does not return, so most of its steps degrade quietly; `compute_property_statistics()` errors on a constant or 1-2 value property; four statistics config keys must be set flat. |
| Logging | `set_verbose_logging()` lowers an explicit DEBUG level to INFO; `simulate_monte_carlo()` turns INFO on even with `verbose = FALSE`; `validate_download_inputs_ssurgo_with_config()` can leave the session at DEBUG. |

### 8.3 Open tracker items

- SOLUS100 variable names for bulk density and organic carbon are unconfirmed against the live service.
- `update_prior()`'s default KDE bandwidth may bias raw-draws fusion for heavy-tailed priors against weak
  likelihoods (uncharacterized on real data).
- The export-count cap test in `test-naming-conventions.R` is permanently skipped (no guardrail against the
  public API growing again).
- Roughly a dozen exported/internal helpers have no in-package callers (for example `check_required_columns()`,
  `export_workflow_metadata()`, `read_soil_data()`, `write_soil_data()`).

### 8.4 Platform notes

- `run_parallel_lapply()` needs the package installed and attached; a `devtools::load_all()` session cannot
  parallelize (workers cannot see the dev namespace).
- Windows PROJ/GDAL conflicts (`PROJ_LIB`) can crash `terra` operations; see [7.7](#77-environment-variables).
- Live-network functions (`soilDB` SDA, OSD, `fetchSOLUS`, `ROSETTA`) are covered by network-gated tests and
  are unavailable offline; vignettes use cached data.

---

## 9. Documentation map

State: all documents below were audited against the code on 2026-09-20 and updated to match it (no removed
names, no nonexistent file names; every export is described).

| Document | Covers | Read it for |
|---|---|---|
| `docs/00_overview.md` | Layers, exported vs internal table, workflow diagram, file-to-document map | The short architecture overview. |
| `docs/01_data_acquisition_processing.md` | SSURGO acquisition, cleaning, infilling (4.1) | Signatures and algorithms of the tabular pipeline; organic-horizon and rock-fragment behavior. |
| `docs/02_statistics_diagnostics.md` | Statistics and diagnostics (4.7) | Analysis steps, chains, diagnose/validate conventions, known limitations. |
| `docs/03_distribution_fitting_correlations.md` | Fitters, quantile functions, ILR, correlations (4.4) | Distribution families and correlation handling. |
| `docs/04_monte_carlo_simulation.md` | Monte Carlo engine (4.4) | Call tree, constraints, config keys. |
| `docs/05_gp_modeling_multivariate_adjustment.md` | GP models and depth adjustment (4.5) | Training and application paths, joint copula. |
| `docs/06_profile_component_depth_simulation.md` | Profile/component/depth simulation (4.6) | Cokey simulation, OSD-based depth perturbation. |
| `docs/07_aws_van_genuchten_modeling.md` | Van Genuchten and ROSETTA (4.6) | AWS model and its limits. |
| `docs/08_bayesian_updating.md` | Scalar fusion (4.3) | Conjugate updates, `update_prior()`. |
| `docs/09_multi_source_raster_fusion_pipeline.md` | Raster fusion, SSURGO/SOLUS adapters, cache (4.2, 4.3) | The full raster pipeline (longest document). |
| `docs/10_utilities.md` | Support layer (4.8) | Logging, config, I/O, geometry, S3 classes. |

| Vignette (`vignettes/`) | Demonstrates | Data |
|---|---|---|
| `getting-started-monte-carlo` | SSURGO -> infill -> triplet fit -> Monte Carlo -> statistics -> GP (U1, U5) | cached Amador-area SSURGO |
| `data-acquisition-processing` | Function-by-function tour of acquisition/cleaning/infilling (U7, U8) | cached Amador-area SSURGO |
| `distribution-fitting-correlations` | Fitters, ILR, correlation options, KSSL fallback (U2-U4) | synthetic |
| `gp-modeling-multivariate-adjustment` | GP fitting, joint copula vs retrofit (U5, U6) | cached Amador-area SSURGO |
| `statistics-diagnostics` | Statistics and QA functions (U18, U19) | synthetic with known structure |
| `profile-depth-simulation` | Component and depth simulation (U15) | cached real mukey (462255) |
| `aws-van-genuchten` | ROSETTA and Van Genuchten (U17) | cached ROSETTA result |
| `bayesian-updating` | Scalar fusion families, `update_prior()`, tabular fusion (U12, U13) | synthetic |
| `raster-native-fitting-fusion` | Raster fits and fusion internals (U11, U12) | cached Salinas Valley rasters |
| `raster-fusion-ssurgo-solus` | End-to-end SSURGO x SOLUS100 fusion, texture group (U9-U11) | cached Salinas Valley |
| `raster-fusion-perpixel-awc` | Per-pixel ensemble and AWC (U14) | cached Salinas Valley |

Also: `README.md` (landing page), `CONTRIBUTING.md` (naming lexicon, exports, logging rule), `NEWS.md` (changes),
the pkgdown site (function reference grouped by area; architecture articles generated from `docs/`).

---

## Appendix A: alphabetical function index

Every top-level function defined in `R/` (590), plus the exported constants. "Exp" is `Y` for names in `NAMESPACE` (`export()`),
`S3` for methods registered or dispatched by class, `N` for internal. "Section" is where the function is described in
[4. Subsystem reference](#4-subsystem-reference).

| Function | File | Exp | Section |
|---|---|---|---|
| `add_range_rule` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `add_relationship_rule` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `add_restriction_indicators_working` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `adjust_one_cokey_depth_trend` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `adjust_simulation_depthwise` | `core-gp.R` | Y | 4.5 |
| `advanced_string_parser_vectorized` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `aggregate_depth_window_by_replicate` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `aggregate_property_by_depth` | `core-gp.R` | N | 4.5 |
| `aggregate_rock_fragment_volume_working` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `align_percentile_probs` | `core-fusion.R` | Y | 4.3 |
| `align_prior_likelihood` | `core-fusion.R` | N | 4.3 |
| `analyze_property_distributions` | `statistics.R` | Y | 4.7 |
| `analyze_property_distributions_safe` | `statistics.R` | N | 4.7 |
| `analyze_property_simulation_quality` | `core-montecarlo.R` | N | 4.4 |
| `analyze_soil_statistics` | `statistics.R` | Y | 4.7 |
| `analyze_texture_correlations` | `statistics.R` | Y | 4.7 |
| `apply_basic_range_limits` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `apply_composition_constraints` | `core-montecarlo.R` | N | 4.4 |
| `apply_copula_to_marginals` | `core-gp.R` | N | 4.5 |
| `apply_cross_property_constraints` | `core-gp.R` | N | 4.5 |
| `apply_data_filtering` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `apply_depth_gp_to_simulation` | `core-gp.R` | N | 4.5 |
| `apply_gp_depth_trends` | `core-gp.R` | Y | 4.5 |
| `apply_group_fallback_mean` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `apply_hierarchical_grouping` | `core-gp.R` | N | 4.5 |
| `apply_individual_adjustments` | `core-gp.R` | N | 4.5 |
| `apply_local_depth_trends` | `core-gp.R` | N | 4.5 |
| `apply_local_gp_adjustments` | `core-gp.R` | Y | 4.5 |
| `apply_local_gp_adjustments_with_correlations` | `core-gp.R` | N | 4.5 |
| `apply_matching_hierarchy` | `core-gp.R` | N | 4.5 |
| `apply_nrcs_gp_adjustments_with_correlations` | `core-gp.R` | N | 4.5 |
| `apply_nrcs_trend_adjustments` | `core-gp.R` | Y | 4.5 |
| `apply_physical_constraints` | `core-montecarlo.R` | N | 4.4 |
| `apply_property_constraints` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `apply_quantile_adjustment` | `core-gp.R` | N | 4.5 |
| `apply_range_constraints` | `core-gp.R` | N | 4.5 |
| `apply_range_constraints_batch` | `core-montecarlo.R` | N | 4.4 |
| `apply_relationship_constraints` | `core-montecarlo.R` | N | 4.4 |
| `apply_simulation_constraints` | `core-montecarlo.R` | N | 4.4 |
| `apply_sum_constraints` | `core-montecarlo.R` | N | 4.4 |
| `apply_validation_rules` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `as.data.frame.soilSIM_simulation` | `classes.R` | S3 | 4.8 |
| `as_lrh_triplet` | `core-montecarlo.R` | N | 4.4 |
| `assess_component_quality` | `core-montecarlo.R` | N | 4.4 |
| `assess_correlation_differences` | `diagnostics-checks.R` | N | 4.7 |
| `assess_correlation_matrix_properties` | `diagnostics-checks.R` | N | 4.7 |
| `assess_correlation_quality` | `statistics.R` | N | 4.7 |
| `assess_correlation_stability_across_depths` | `diagnostics-checks.R` | N | 4.7 |
| `assess_cross_property_constraints` | `diagnostics-checks.R` | N | 4.7 |
| `assess_depth_correlation_preservation` | `diagnostics-checks.R` | N | 4.7 |
| `assess_distribution_quality` | `statistics.R` | N | 4.7 |
| `assess_distributional_coverage` | `diagnostics-checks.R` | N | 4.7 |
| `assess_group_representation` | `diagnostics-checks.R` | N | 4.7 |
| `assess_missing_data` | `utils.R` | N | 4.8 |
| `assess_outlier_quality` | `statistics.R` | N | 4.7 |
| `assess_outliers` | `utils.R` | N | 4.8 |
| `assess_overall_distributions` | `statistics.R` | N | 4.7 |
| `assess_pedological_relationships` | `diagnostics-checks.R` | N | 4.7 |
| `assess_property_coverage` | `diagnostics-checks.R` | N | 4.7 |
| `assess_realistic_values` | `core-gp.R` | N | 4.5 |
| `assess_simulation_convergence` | `diagnostics-checks.R` | N | 4.7 |
| `assess_simulation_quality` | `core-montecarlo.R` | N | 4.4 |
| `assess_single_cholesky_decomposition` | `diagnostics-checks.R` | N | 4.7 |
| `assess_single_gp_performance` | `diagnostics-checks.R` | N | 4.7 |
| `assess_trend_monotonicity` | `core-gp.R` | N | 4.5 |
| `assess_trend_realism` | `diagnostics-checks.R` | N | 4.7 |
| `assess_workflow_quality` | `diagnostics.R` | N | 4.7 |
| `attach_osd_boundary_distinctness` | `core-simulation.R` | N | 4.6 |
| `auto_detect_soil_properties` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `available_properties` | `property-names.R` | Y | 4.1 |
| `.awc_block` | `core-fusion.R` | N | 4.3 |
| `.aws_slab_mean` | `model-aws.R` | N | 4.6 |
| `backup_data` | `io.R` | N | 4.8 |
| `build_cache_key` | `cache.R` | Y | 4.2 |
| `build_depth_correlation_kernel` | `core-gp.R` | N | 4.5 |
| `build_kssl_fallback_matrix` | `core-correlations.R` | N | 4.4 |
| `build_ssurgo_property_lookup` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `cache_get` | `cache.R` | Y | 4.2 |
| `cache_get_valid_percentiles` | `cache.R` | N | 4.2 |
| `cache_set` | `cache.R` | Y | 4.2 |
| `cache_ssurgo_data` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `CACHE_TTL_SECONDS` | `cache.R` | Y (constant) | 4.2 |
| `calculate_component_quality_scores` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_component_stats_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `calculate_condition_number` | `statistics.R` | N | 4.7 |
| `calculate_confidence_level` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_correlation_score` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_depth_weighted_mean` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `calculate_derived_horizon_properties_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `calculate_gp_model_score` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_horizon_similarity` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `calculate_kurtosis` | `statistics.R` | N | 4.7 |
| `calculate_matrix_statistics` | `core-montecarlo.R` | N | 4.4 |
| `calculate_missing_data_improvement` | `statistics.R` | N | 4.7 |
| `calculate_model_diagnostics` | `core-gp.R` | N | 4.5 |
| `calculate_monte_carlo_score` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_overall_gp_performance` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_overall_quality_score` | `utils.R` | N | 4.8 |
| `calculate_overall_statistics_quality_score` | `statistics.R` | N | 4.7 |
| `calculate_overall_validation_score` | `statistics.R` | N | 4.7 |
| `calculate_overall_validation_score_integration` | `core-gp.R` | N | 4.5 |
| `calculate_property_completeness_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `calculate_property_lower_bound` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `calculate_property_upper_bound` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `calculate_safe_gp_ratio` | `core-gp.R` | N | 4.5 |
| `calculate_simulation_quality_metrics` | `core-montecarlo.R` | N | 4.4 |
| `calculate_skewness` | `statistics.R` | N | 4.7 |
| `calculate_soil_science_score` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_weighted_quality_score` | `diagnostics-checks.R` | N | 4.7 |
| `calculate_workflow_performance` | `diagnostics-checks.R` | N | 4.7 |
| `check_data_sufficiency` | `core-montecarlo.R` | N | 4.4 |
| `check_metalog_feasibility_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `check_metalog_feasible` | `core-distributions.R` | N | 4.4 |
| `check_missing_values_increase` | `core-gp.R` | N | 4.5 |
| `.check_one_distribution` | `statistics.R` | N | 4.7 |
| `.check_one_outlier_property` | `statistics.R` | N | 4.7 |
| `check_property_data_availability` | `core-montecarlo.R` | N | 4.4 |
| `check_required_columns` | `utils.R` | N | 4.8 |
| `check_ssurgo_cache` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `classify_genhz` | `core-correlations.R` | Y | 4.4 |
| `classify_horizon_material` | `utils.R` | Y | 4.8 |
| `build_depth_window_name` | `utils.R` | N | 4.8 |
| `clean_property_data` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `clean_ssurgo_property_data` | `adapter-ssurgo-process.R` | N | 4.1 |
| `cleanup_old_backups` | `utils.R` | N | 4.8 |
| `closed_form_percentiles_raster` | `core-fusion.R` | N | 4.3 |
| `closest_solus_depth_slice` | `adapter-solus.R` | Y | 4.2 |
| `combine_and_validate_results` | `core-gp.R` | N | 4.5 |
| `compare_distribution_moments` | `diagnostics-checks.R` | N | 4.7 |
| `compare_distribution_quantiles` | `diagnostics-checks.R` | N | 4.7 |
| `compare_percentile_methods` | `core-distributions.R` | Y | 4.4 |
| `compute_aws` | `model-aws.R` | N | 4.6 |
| `compute_complexity_score` | `geometry.R` | N | 4.1 |
| `compute_confidence_intervals` | `utils.R` | N | 4.8 |
| `compute_mode` | `core-simulation.R` | N | 4.6 |
| `compute_mukey_horizon_quantiles` | `adapter-ssurgo-process.R` | N | 4.1 |
| `compute_property_statistics` | `statistics.R` | Y | 4.7 |
| `compute_saxton_rawls` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `compute_stratified_correlations` | `statistics.R` | Y | 4.7 |
| `compute_summary_statistics` | `core-distributions.R` | N | 4.4 |
| `configure_correlation_structure` | `core-montecarlo.R` | N | 4.4 |
| `convert_beta_to_moments` | `core-fusion.R` | Y | 4.3 |
| `convert_depth_units` | `utils.R` | N | 4.8 |
| `convert_gamma_to_moments` | `core-fusion.R` | Y | 4.3 |
| `convert_lognormal_to_normal` | `core-fusion.R` | Y | 4.3 |
| `convert_moments_to_beta` | `core-fusion.R` | Y | 4.3 |
| `convert_moments_to_gamma` | `core-fusion.R` | Y | 4.3 |
| `convert_normal_to_lognormal` | `core-fusion.R` | Y | 4.3 |
| `convert_to_long_format` | `core-gp.R` | N | 4.5 |
| `convert_to_property_matrices` | `core-gp.R` | Y | 4.5 |
| `correct_distribution_shape` | `core-gp.R` | N | 4.5 |
| `correct_distribution_shapes` | `core-gp.R` | N | 4.5 |
| `correct_property_distribution` | `core-gp.R` | N | 4.5 |
| `create_backup_filename` | `utils.R` | N | 4.8 |
| `create_custom_property_config` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `create_detailed_results` | `diagnostics-checks.R` | N | 4.7 |
| `create_distribution_config` | `core-montecarlo.R` | N | 4.4 |
| `create_download_metadata` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `create_executive_summary` | `diagnostics-checks.R` | N | 4.7 |
| `create_fallback_distribution` | `core-montecarlo.R` | N | 4.4 |
| `create_integration_results` | `core-gp.R` | N | 4.5 |
| `create_model_summary` | `core-gp.R` | N | 4.5 |
| `create_property_lookup` | `property-names.R` | N | 4.1 |
| `create_quality_assessment` | `diagnostics-checks.R` | N | 4.7 |
| `create_report_content` | `diagnostics-checks.R` | N | 4.7 |
| `create_soil_groups` | `core-gp.R` | N | 4.5 |
| `create_test_grouping` | `core-gp.R` | N | 4.5 |
| `create_validation_config` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `cross_component_property_interpolation` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `default_config` | `config.R` | Y | 4.8 |
| `default_diagnostics_config` | `geometry.R` | Y | 4.1 |
| `default_monte_carlo_config` | `core-montecarlo.R` | Y | 4.4 |
| `default_property_config` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `.default_property_config_raw` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `default_property_synonyms` | `property-names.R` | Y | 4.1 |
| `default_statistics_config` | `statistics.R` | Y | 4.7 |
| `depth_weighted_property_infill` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `detect_comprehensive_outliers` | `statistics.R` | Y | 4.7 |
| `detect_comprehensive_outliers_safe` | `statistics.R` | N | 4.7 |
| `detect_distribution_anomalies` | `diagnostics-checks.R` | N | 4.7 |
| `detect_multivariate_outliers` | `statistics.R` | N | 4.7 |
| `detect_outliers` | `utils.R` | N | 4.8 |
| `detect_outliers_iqr` | `utils.R` | N | 4.8 |
| `detect_outliers_modified_zscore` | `utils.R` | N | 4.8 |
| `detect_outliers_zscore` | `utils.R` | N | 4.8 |
| `detect_simulation_properties` | `core-gp.R` | N | 4.5 |
| `detect_statistical_outliers_soil_aware` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `determine_grouping_column` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `determine_quality_grade` | `diagnostics-checks.R` | N | 4.7 |
| `diagnose_cholesky` | `diagnostics.R` | N | 4.7 |
| `diagnose_correlation_preservation` | `diagnostics.R` | N | 4.7 |
| `diagnose_correlation_structures` | `diagnostics.R` | N | 4.7 |
| `diagnose_depth_trend_realism` | `diagnostics.R` | N | 4.7 |
| `diagnose_distribution_fidelity` | `diagnostics.R` | N | 4.7 |
| `diagnose_gp_models` | `diagnostics.R` | N | 4.7 |
| `diagnose_gp_performance` | `diagnostics.R` | N | 4.7 |
| `diagnose_gp_predictions` | `diagnostics.R` | N | 4.7 |
| `diagnose_property_constraints` | `diagnostics.R` | N | 4.7 |
| `diagnose_simulation` | `diagnostics.R` | N | 4.7 |
| `diagnose_simulation_coverage` | `diagnostics.R` | N | 4.7 |
| `diagnose_soil_science_realism` | `diagnostics.R` | N | 4.7 |
| `diagnose_ssurgo_download` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `diagnose_within_depth_correlations` | `diagnostics.R` | N | 4.7 |
| `diagnose_workflow` | `diagnostics.R` | Y | 4.7 |
| `distributions_for_properties` | `statistics.R` | Y | 4.7 |
| `download_ssurgo_tabular` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `ensure_essential_columns_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `ensure_infilling_columns` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `ensure_positive_definite_matrix` | `core-distributions.R` | Y | 4.4 |
| `escape_html_text` | `diagnostics-checks.R` | N | 4.7 |
| `estimate_correlation_matrix_robust` | `core-distributions.R` | N | 4.4 |
| `estimate_ilr_moments_mc` | `core-distributions.R` | N | 4.4 |
| `estimate_organic_bulk_density` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `estimate_organic_water_retention` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `estimate_property_correlations` | `core-montecarlo.R` | N | 4.4 |
| `evaluate_simulated_depths` | `core-simulation.R` | N | 4.6 |
| `execute_ssurgo_query_working` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `execute_validation_pipeline` | `diagnostics-checks.R` | N | 4.7 |
| `export_gp_models` | `core-gp.R` | N | 4.5 |
| `export_workflow_metadata` | `config.R` | N | 4.8 |
| `extend_corr_matrix_with_identity` | `core-simulation.R` | N | 4.6 |
| `extract_and_validate_components` | `diagnostics-checks.R` | N | 4.7 |
| `extract_component_parameters` | `core-montecarlo.R` | N | 4.4 |
| `extract_configuration_info` | `utils.R` | N | 4.8 |
| `extract_data_summary` | `utils.R` | N | 4.8 |
| `extract_depth_length_scale` | `core-gp.R` | Y | 4.5 |
| `extract_execution_summary` | `utils.R` | N | 4.8 |
| `extract_mukey_joint_ensemble` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `extract_nrcs_depth_trends` | `core-gp.R` | N | 4.5 |
| `extract_percentile_pairs` | `core-distributions.R` | N | 4.4 |
| `extract_properties_from_dataframe` | `property-names.R` | N | 4.1 |
| `extract_property_parameters` | `core-montecarlo.R` | N | 4.4 |
| `extract_quality_summary` | `utils.R` | N | 4.8 |
| `fetch_osd_horizons_cached` | `core-simulation.R` | N | 4.6 |
| `fetch_solus_low_pred_high` | `adapter-solus.R` | Y | 4.2 |
| `fetch_solus_low_pred_high_multiproperty` | `adapter-solus.R` | N | 4.2 |
| `fetch_solus_percentiles` | `adapter-solus.R` | Y | 4.2 |
| `fetch_solus_percentiles_multiproperty` | `adapter-solus.R` | Y | 4.2 |
| `fetch_solus_restriction_depth` | `adapter-solus.R` | N | 4.2 |
| `fetch_solus_site_level` | `adapter-solus.R` | N | 4.2 |
| `fetch_ssurgo_all_components_working` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `fetch_ssurgo_aws_data` | `core-simulation.R` | N | 4.6 |
| `fetch_ssurgo_data` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `fetch_ssurgo_mukey_raster` | `adapter-ssurgo-simulate.R` | Y | 4.2 |
| `fetch_ssurgo_percentiles` | `adapter-ssurgo-simulate.R` | Y | 4.2 |
| `filter_valid_numeric_properties` | `statistics.R` | N | 4.7 |
| `finalize_validation_results` | `diagnostics-checks.R` | N | 4.7 |
| `fit_beta_mle_newton` | `core-distributions.R` | Y | 4.4 |
| `fit_beta_mle_newton_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `fit_beta_mle_newton_vec` | `core-distributions.R` | N | 4.4 |
| `fit_beta_mom` | `core-distributions.R` | N | 4.4 |
| `fit_beta_mom_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `fit_depth_gp_models` | `core-gp.R` | Y | 4.5 |
| `fit_gamma_mom_raster` | `core-fusion.R` | Y | 4.3 |
| `fit_individual_gp_model` | `core-gp.R` | Y | 4.5 |
| `fit_local_gp_model_single` | `core-gp.R` | N | 4.5 |
| `fit_local_gp_models` | `core-gp.R` | N | 4.5 |
| `fit_metalog_linear` | `core-distributions.R` | Y | 4.4 |
| `fit_metalog_linear_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `fit_normal_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `fit_normal_triplet` | `core-distributions.R` | Y | 4.4 |
| `fit_percentile_triplet` | `core-distributions.R` | Y | 4.4 |
| `fit_property_distributions` | `statistics.R` | Y | 4.7 |
| `fit_single_distribution` | `statistics.R` | N | 4.7 |
| `flatten_simulation_array_to_long` | `core-gp.R` | N | 4.5 |
| `.fmt_num` | `classes.R` | N | 4.8 |
| `fuse_adaptive` | `core-fusion.R` | Y | 4.3 |
| `fuse_beta` | `core-fusion.R` | Y | 4.3 |
| `fuse_bivariate_normal` | `core-fusion.R` | Y | 4.3 |
| `fuse_closed_form` | `core-fusion.R` | N | 4.3 |
| `fuse_distribution` | `core-fusion.R` | Y | 4.3 |
| `fuse_gamma` | `core-fusion.R` | Y | 4.3 |
| `fuse_general_kde` | `core-fusion.R` | N | 4.3 |
| `fuse_lognormal_adaptive` | `core-fusion.R` | N | 4.3 |
| `fuse_metalog_adapter` | `core-fusion.R` | N | 4.3 |
| `fuse_normal_normal` | `core-fusion.R` | Y | 4.3 |
| `fuse_observed_data_into_priors` | `core-montecarlo.R` | N | 4.4 |
| `fuse_one_property_prior` | `core-montecarlo.R` | N | 4.4 |
| `fuse_property` | `core-fusion.R` | Y | 4.3 |
| `fuse_property.default` | `core-fusion.R` | S3 | 4.3 |
| `fuse_property.percentile_rasters` | `core-fusion.R` | S3 | 4.3 |
| `fuse_property_adaptive` | `core-fusion.R` | N | 4.3 |
| `fuse_texture_group` | `core-fusion.R` | N | 4.3 |
| `fuse_texture_group_batch` | `core-fusion.R` | N | 4.3 |
| `fuse_texture_group_batch_core` | `core-fusion.R` | N | 4.3 |
| `fuse_texture_group_from_triplets` | `core-fusion.R` | N | 4.3 |
| `generate_analysis_recommendations` | `statistics.R` | N | 4.7 |
| `generate_component_values` | `core-montecarlo.R` | N | 4.4 |
| `generate_comprehensive_diagnostics` | `diagnostics-checks.R` | N | 4.7 |
| `generate_correlation_summary` | `statistics.R` | N | 4.7 |
| `generate_gp_processing_summary` | `core-gp.R` | N | 4.5 |
| `generate_html_report` | `diagnostics-checks.R` | N | 4.7 |
| `generate_inverse_cdf_distribution` | `core-distributions.R` | N | 4.4 |
| `generate_local_predictions` | `core-gp.R` | N | 4.5 |
| `generate_markdown_report` | `diagnostics-checks.R` | N | 4.7 |
| `generate_outlier_summary` | `statistics.R` | N | 4.7 |
| `generate_pdf_report` | `diagnostics-checks.R` | N | 4.7 |
| `generate_processing_quality_report` | `adapter-ssurgo-process.R` | N | 4.1 |
| `generate_processing_summary` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `generate_simulation_diagnostics` | `core-montecarlo.R` | N | 4.4 |
| `generate_ssurgo_cache_key` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `generate_statistical_quality_report` | `statistics.R` | Y | 4.7 |
| `generate_statistical_quality_report_safe` | `statistics.R` | N | 4.7 |
| `generate_validation_report` | `diagnostics.R` | N | 4.7 |
| `generate_workflow_recommendations` | `diagnostics-checks.R` | N | 4.7 |
| `get_constraint_rules` | `core-montecarlo.R` | N | 4.4 |
| `get_contextual_spread` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `get_default_property_constraints` | `diagnostics-checks.R` | N | 4.7 |
| `get_default_property_mapping` | `utils.R` | N | 4.8 |
| `get_default_quality_thresholds` | `utils.R` | N | 4.8 |
| `get_default_quality_weights` | `diagnostics-checks.R` | N | 4.7 |
| `get_local_property_means` | `core-gp.R` | N | 4.5 |
| `get_nrcs_gp_predictions` | `core-gp.R` | N | 4.5 |
| `get_nrcs_property_mapping` | `core-gp.R` | N | 4.5 |
| `get_package_versions` | `utils.R` | N | 4.8 |
| `get_physical_constraints` | `core-montecarlo.R` | N | 4.4 |
| `get_property_constraints` | `core-gp.R` | N | 4.5 |
| `get_range_constraints` | `core-montecarlo.R` | N | 4.4 |
| `get_realistic_gradients` | `diagnostics-checks.R` | N | 4.7 |
| `get_realistic_property_ranges` | `diagnostics-checks.R` | N | 4.7 |
| `get_relationship_constraints` | `core-montecarlo.R` | N | 4.4 |
| `get_sum_constraints` | `core-montecarlo.R` | N | 4.4 |
| `group_members` | `core-fusion.R` | N | 4.3 |
| `handle_missing_values` | `utils.R` | N | 4.8 |
| `handle_missing_values_vector` | `utils.R` | N | 4.8 |
| `handle_workflow_error` | `logging.R` | N | 4.8 |
| `identify_critical_issues` | `diagnostics-checks.R` | N | 4.7 |
| `identify_numeric_soil_properties` | `statistics.R` | Y | 4.7 |
| `identify_soil_property_columns_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `ilr_forward` | `core-distributions.R` | Y | 4.4 |
| `ilr_inverse` | `core-distributions.R` | Y | 4.4 |
| `impute_rfv_values` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `infer_simulation_properties` | `core-gp.R` | N | 4.5 |
| `infill_missing_depth_variability` | `core-simulation.R` | N | 4.6 |
| `infill_missing_distinctness` | `core-simulation.R` | N | 4.6 |
| `infill_missing_property_data` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `infill_property_by_horizon_name` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `infill_property_range_values` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `infill_rfv_property_integrated` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `infill_soil_property` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `infill_ssurgo_data` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `infill_water_retention_saxton_rawls_integrated` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `initialize_validation_structure` | `diagnostics-checks.R` | N | 4.7 |
| `invert_posterior_cdf_raster` | `core-fusion.R` | N | 4.3 |
| `.is_organic_designated_vec` | `utils.R` | N | 4.8 |
| `is_organic_material` | `utils.R` | N | 4.8 |
| `.is_restrictive_horizon_vec` | `utils.R` | N | 4.8 |
| `is_unsuitable` | `utils.R` | Y | 4.8 |
| `is_valid_percentile_list` | `cache.R` | N | 4.2 |
| `k_fold_gp_cv` | `core-gp.R` | N | 4.5 |
| `.kssl_property_matrices` | `core-correlations.R` | N | 4.4 |
| `.kssl_texture_matrices` | `core-correlations.R` | N | 4.4 |
| `learn_property_ranges` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `load_configuration` | `io.R` | N | 4.8 |
| `load_gp_models` | `core-gp.R` | N | 4.5 |
| `log_message` | `logging.R` | N | 4.8 |
| `log_validation_summary` | `core-gp.R` | N | 4.5 |
| `lookup_mukey_draws` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `lookup_mukey_texture_draws` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `match_simulations_to_nrcs_models` | `core-gp.R` | N | 4.5 |
| `match_soils_to_gp_models` | `core-gp.R` | N | 4.5 |
| `maybe_adjust_soil_data_depth_trend` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `merge_adjusted_data` | `core-gp.R` | N | 4.5 |
| `merge_configurations` | `config.R` | N | 4.8 |
| `merge_configurations_safe` | `core-montecarlo.R` | N | 4.4 |
| `metalog_basis_matrix` | `core-distributions.R` | N | 4.4 |
| `metalog_from_z` | `core-distributions.R` | N | 4.4 |
| `metalog_moments_raster` | `core-fusion.R` | N | 4.3 |
| `metalog_to_z` | `core-distributions.R` | N | 4.4 |
| `mukey_draws_closed_form_fit_raster` | `core-fusion.R` | N | 4.3 |
| `mukey_draws_percentiles_raster` | `core-fusion.R` | N | 4.3 |
| `mukey_grid_cache_key` | `cache.R` | N | 4.2 |
| `new_percentile_rasters` | `core-fusion.R` | Y | 4.3 |
| `.new_soilSIM` | `classes.R` | N | 4.8 |
| `new_soilSIM_diagnostics` | `classes.R` | Y | 4.8 |
| `new_soilSIM_fusion` | `classes.R` | Y | 4.8 |
| `new_soilSIM_gp_models` | `classes.R` | Y | 4.8 |
| `new_soilSIM_property_config` | `classes.R` | Y | 4.8 |
| `new_soilSIM_simulation` | `classes.R` | Y | 4.8 |
| `new_soilSIM_statistics` | `classes.R` | Y | 4.8 |
| `normalize_component_realizations` | `core-montecarlo.R` | N | 4.4 |
| `normalize_monte_carlo_config` | `core-montecarlo.R` | N | 4.4 |
| `normalize_requested_properties` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `normalize_values` | `utils.R` | N | 4.8 |
| `.onLoad` | `soilSIM-package.R` | N | 4.8 |
| `optimize_gp_hyperparameters` | `core-gp.R` | N | 4.5 |
| `parse_single_string_advanced` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `parse_wkt_geometry` | `geometry.R` | N | 4.1 |
| `percentile_index` | `core-fusion.R` | N | 4.3 |
| `percentile_interior` | `core-fusion.R` | N | 4.3 |
| `percentiles_from_draws` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `perform_consistency_checks` | `utils.R` | N | 4.8 |
| `perform_distribution_tests` | `statistics.R` | N | 4.7 |
| `perform_gp_cross_validation` | `diagnostics-checks.R` | N | 4.7 |
| `plot.soilSIM_fusion` | `classes.R` | S3 | 4.8 |
| `plot.soilSIM_gp_models` | `classes.R` | S3 | 4.8 |
| `plot.soilSIM_simulation` | `classes.R` | S3 | 4.8 |
| `posterior_percentile_probs` | `core-fusion.R` | N | 4.3 |
| `predefined_properties` | `property-names.R` | Y | 4.1 |
| `predict.soilSIM_gp_models` | `classes.R` | S3 | 4.8 |
| `predict_gp_depth_trends` | `core-gp.R` | Y | 4.5 |
| `prepare_nrcs_training_data` | `core-gp.R` | Y | 4.5 |
| `prepare_simulation_data` | `core-montecarlo.R` | N | 4.4 |
| `prepare_simulation_parameters` | `core-montecarlo.R` | N | 4.4 |
| `prepare_ssurgo_for_infill` | `adapter-ssurgo-process.R` | N | 4.1 |
| `preserve_correlation_structure` | `core-gp.R` | N | 4.5 |
| `preserve_correlation_structure_joint` | `core-gp.R` | N | 4.5 |
| `print.soilSIM_diagnostics` | `classes.R` | S3 | 4.8 |
| `print.soilSIM_gp_models` | `classes.R` | S3 | 4.8 |
| `print.soilSIM_property_config` | `classes.R` | S3 | 4.8 |
| `print.soilSIM_result` | `classes.R` | S3 | 4.8 |
| `print.soilSIM_simulation` | `classes.R` | S3 | 4.8 |
| `print.soilSIM_statistics` | `classes.R` | S3 | 4.8 |
| `process_aoi_and_get_mukeys_working` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `process_cokeys_parallel` | `core-gp.R` | N | 4.5 |
| `process_cokeys_sequential` | `core-gp.R` | N | 4.5 |
| `process_property_group` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `process_property_group_fallback` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `process_single_cokey` | `core-gp.R` | N | 4.5 |
| `process_single_property` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `process_soil_properties_comprehensive` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `process_ssurgo_components` | `adapter-ssurgo-process.R` | Y | 4.1 |
| `process_ssurgo_data` | `adapter-ssurgo-process.R` | Y | 4.1 |
| `process_ssurgo_horizons` | `adapter-ssurgo-process.R` | Y | 4.1 |
| `property_contextual_ranges` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `property_to_sim_column` | `adapter-ssurgo-simulate.R` | Y | 4.2 |
| `qnorm_percentiles_raster` | `core-fusion.R` | N | 4.3 |
| `quantile_beta` | `core-distributions.R` | Y | 4.4 |
| `quantile_beta_mle_newton_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `quantile_beta_mom_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `quantile_from_fit` | `core-distributions.R` | Y | 4.4 |
| `quantile_linear_cdf` | `core-distributions.R` | Y | 4.4 |
| `quantile_linear_cdf_raster` | `core-distributions-raster.R` | N | 4.2 |
| `quantile_metalog_linear` | `core-distributions.R` | Y | 4.4 |
| `quantile_metalog_linear_fallback` | `core-distributions.R` | N | 4.4 |
| `quantile_metalog_linear_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `quantile_metalog_linear_with_fallback_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `quantile_normal` | `core-distributions.R` | Y | 4.4 |
| `quantile_normal_raster` | `core-distributions-raster.R` | Y | 4.2 |
| `quantile_triangular` | `core-distributions.R` | Y | 4.4 |
| `query_osd_distinctness` | `core-simulation.R` | N | 4.6 |
| `rank_distribution_fits` | `statistics.R` | N | 4.7 |
| `raster_cache_dir` | `cache.R` | N | 4.2 |
| `raster_digamma` | `core-distributions-raster.R` | N | 4.2 |
| `raster_trigamma` | `core-distributions-raster.R` | N | 4.2 |
| `rasterize_mukey_percentiles` | `adapter-ssurgo-simulate.R` | N | 4.2 |
| `read_csv_robust` | `utils.R` | N | 4.8 |
| `read_excel_robust` | `utils.R` | N | 4.8 |
| `read_soil_data` | `io.R` | N | 4.8 |
| `read_tsv_robust` | `utils.R` | N | 4.8 |
| `recover_missing_horizon_components` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `related_property_estimation` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `remarginalize_awc` | `core-fusion.R` | Y | 4.3 |
| `remarginalize_ensemble_to_posterior` | `core-fusion.R` | Y | 4.3 |
| `remove_invalid_components_working` | `adapter-ssurgo-process.R` | N | 4.1 |
| `remove_invalid_horizons_working_compatible` | `adapter-ssurgo-process.R` | N | 4.1 |
| `remove_organic_layer` | `core-simulation.R` | Y | 4.6 |
| `render_report_as_markdown_lines` | `diagnostics-checks.R` | N | 4.7 |
| `render_value_as_lines` | `diagnostics-checks.R` | N | 4.7 |
| `resolve_composition_groups` | `core-distributions.R` | N | 4.4 |
| `resolve_property_dist` | `core-fusion.R` | Y | 4.3 |
| `resolve_property_family` | `core-distributions.R` | Y | 4.4 |
| `resolve_real_properties` | `core-montecarlo.R` | N | 4.4 |
| `resolve_want_raw_draws` | `core-fusion.R` | N | 4.3 |
| `restore_composition_properties` | `core-distributions.R` | N | 4.4 |
| `rfv_range_category` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `rotate_log_file` | `utils.R` | N | 4.8 |
| `run_comprehensive_correlation_analysis` | `statistics.R` | Y | 4.7 |
| `run_comprehensive_correlation_analysis_safe` | `statistics.R` | N | 4.7 |
| `run_fusion` | `orchestrate-fusion.R` | N | 4.3 |
| `run_fusion_group` | `orchestrate-fusion.R` | N | 4.3 |
| `run_fusion_multiproperty` | `orchestrate-fusion.R` | N | 4.3 |
| `build_solus_likelihood_source` | `adapter-solus.R` | N | 4.3 |
| `build_ssurgo_prior_source` | `adapter-ssurgo-simulate.R` | N | 4.3 |
| `run_parallel_lapply` | `parallel.R` | N | 4.8 |
| `run_parallel_simulation` | `core-montecarlo.R` | N | 4.4 |
| `run_sequential_simulation` | `core-montecarlo.R` | N | 4.4 |
| `safe_coalesce` | `utils.R` | N | 4.8 |
| `safe_correlation` | `utils.R` | N | 4.8 |
| `sample_ilr_posterior` | `core-distributions.R` | N | 4.4 |
| `sample_joint_depth_property_copula` | `core-gp.R` | N | 4.5 |
| `save_diagnostic_plot` | `diagnostics-checks.R` | N | 4.7 |
| `.saxton_rawls_gravimetric` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `saxton_rawls_raster` | `core-fusion.R` | N | 4.3 |
| `select_optimal_grouping` | `core-gp.R` | Y | 4.5 |
| `select_simulation_correlation_matrix` | `core-gp.R` | N | 4.5 |
| `set_verbose_logging` | `logging.R` | N | 4.8 |
| `setup_distributions` | `core-montecarlo.R` | N | 4.4 |
| `setup_logging` | `logging.R` | N | 4.8 |
| `sim_beta` | `core-distributions.R` | N | 4.4 |
| `sim_kde` | `core-distributions.R` | N | 4.4 |
| `sim_linear_cdf` | `core-distributions.R` | N | 4.4 |
| `sim_linear_cdf_batch` | `core-distributions.R` | N | 4.4 |
| `sim_normal` | `core-distributions.R` | N | 4.4 |
| `sim_spline` | `core-distributions.R` | N | 4.4 |
| `simulate_and_perturb_soil_profiles` | `core-simulation.R` | N | 4.6 |
| `simulate_cokey_generalized` | `core-simulation.R` | N | 4.6 |
| `simulate_component_composition` | `core-simulation.R` | Y | 4.6 |
| `simulate_component_compositions_batch` | `core-montecarlo.R` | N | 4.4 |
| `simulate_correlated_properties` | `core-montecarlo.R` | N | 4.4 |
| `simulate_correlated_triangular` | `core-simulation.R` | N | 4.6 |
| `simulate_from_percentiles` | `core-distributions.R` | N | 4.4 |
| `simulate_monte_carlo` | `core-montecarlo.R` | Y | 4.4 |
| `simulate_profile_depths` | `core-simulation.R` | N | 4.6 |
| `simulate_profile_depths.default` | `core-simulation.R` | S3 | 4.6 |
| `simulate_profile_depths.SoilProfileCollection` | `core-simulation.R` | S3 | 4.6 |
| `simulate_soil_profile_bottom_up` | `core-simulation.R` | N | 4.6 |
| `simulate_soil_profile_thickness` | `core-simulation.R` | N | 4.6 |
| `simulate_soil_profile_top_down` | `core-simulation.R` | N | 4.6 |
| `simulate_soil_properties` | `core-gp.R` | N | 4.5 |
| `simulate_ssurgo_mapunit_draws` | `adapter-ssurgo-simulate.R` | Y | 4.2 |
| `simulate_vg_aws` | `model-aws.R` | N | 4.6 |
| `slice_and_aggregate_soil_data` | `core-simulation.R` | N | 4.6 |
| `solus_depth_window_weights` | `adapter-solus.R` | Y | 4.2 |
| `.ssurgo_property_synonyms` | `utils.R` | N | 4.8 |
| `SSURGO_SIM_PROPERTY_COLUMNS` | `adapter-ssurgo-simulate.R` | Y (constant) | 4.2 |
| `ssurgo_tabular_cache_key` | `cache.R` | N | 4.2 |
| `stage1_fuse_prior_likelihood` | `core-fusion.R` | N | 4.3 |
| `stage1_fuse_texture_group_from_fetched` | `core-fusion.R` | N | 4.3 |
| `standardize_horizon_name` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `standardize_property_names` | `utils.R` | N | 4.8 |
| `.stat_cfg` | `statistics.R` | N | 4.7 |
| `summarize_constraint_violations` | `diagnostics-checks.R` | N | 4.7 |
| `summarize_distributions` | `core-montecarlo.R` | N | 4.4 |
| `summarize_parameter_extraction` | `core-montecarlo.R` | N | 4.4 |
| `summarize_unsuitable_horizons` | `adapter-ssurgo-infill.R` | Y | 4.1 |
| `summary.soilSIM_diagnostics` | `classes.R` | S3 | 4.8 |
| `summary.soilSIM_result` | `classes.R` | S3 | 4.8 |
| `summary.soilSIM_simulation` | `classes.R` | S3 | 4.8 |
| `synthesize_component_horizons_from_siblings` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `test_distribution_fidelity` | `diagnostics-checks.R` | N | 4.7 |
| `texture_group_percentiles_raster` | `core-fusion.R` | N | 4.3 |
| `theme_soil_diagnostics` | `diagnostics-checks.R` | N | 4.7 |
| `track_progress` | `logging.R` | N | 4.8 |
| `tri_dist` | `core-distributions.R` | N | 4.4 |
| `unwrap_nested_rasters` | `cache.R` | Y | 4.2 |
| `unwrap_percentile_list` | `cache.R` | N | 4.2 |
| `update_prior` | `core-fusion.R` | Y | 4.3 |
| `validate_component_data` | `core-montecarlo.R` | N | 4.4 |
| `validate_configuration` | `utils.R` | N | 4.8 |
| `validate_coordinate_bounds` | `geometry.R` | N | 4.1 |
| `validate_correlation_matrices` | `statistics.R` | N | 4.7 |
| `validate_correlation_matrix` | `core-distributions.R` | Y | 4.4 |
| `validate_correlation_matrix_quality` | `diagnostics-checks.R` | N | 4.7 |
| `validate_correlation_preservation` | `core-gp.R` | N | 4.5 |
| `validate_correlation_preservation_integration` | `core-gp.R` | N | 4.5 |
| `validate_data_integrity` | `core-gp.R` | N | 4.5 |
| `validate_data_quality` | `utils.R` | Y | 4.8 |
| `validate_depth_trends` | `core-gp.R` | N | 4.5 |
| `validate_distribution_analysis` | `statistics.R` | N | 4.7 |
| `validate_distribution_parameters` | `core-montecarlo.R` | N | 4.4 |
| `validate_distribution_setup` | `core-montecarlo.R` | N | 4.4 |
| `validate_download_inputs_ssurgo` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `validate_download_inputs_ssurgo_with_config` | `adapter-ssurgo-acquire.R` | N | 4.1 |
| `validate_enhanced_simulations` | `core-gp.R` | N | 4.5 |
| `validate_fit_parameters` | `core-distributions.R` | N | 4.4 |
| `validate_geographic_context` | `geometry.R` | N | 4.1 |
| `validate_geometry_area` | `geometry.R` | N | 4.1 |
| `validate_geometry_complexity` | `geometry.R` | N | 4.1 |
| `validate_geometry_validity` | `geometry.R` | N | 4.1 |
| `validate_gp_models` | `core-gp.R` | Y | 4.5 |
| `validate_horizon_characteristics` | `diagnostics-checks.R` | N | 4.7 |
| `validate_integration_results` | `core-gp.R` | N | 4.5 |
| `validate_joint_correlation_structure` | `core-gp.R` | Y | 4.5 |
| `validate_monte_carlo_config` | `core-montecarlo.R` | N | 4.4 |
| `validate_monte_carlo_inputs` | `core-montecarlo.R` | N | 4.4 |
| `validate_numeric_data` | `utils.R` | N | 4.8 |
| `validate_numeric_ranges` | `utils.R` | N | 4.8 |
| `validate_outlier_analysis` | `statistics.R` | N | 4.7 |
| `validate_parameters` | `config.R` | N | 4.8 |
| `validate_percentile_methods_synthetic` | `core-distributions.R` | N | 4.4 |
| `validate_projected_context` | `geometry.R` | N | 4.1 |
| `validate_properties` | `property-names.R` | N | 4.1 |
| `validate_properties_with_synonyms` | `property-names.R` | N | 4.1 |
| `validate_property_config` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `validate_simulated_array` | `core-montecarlo.R` | N | 4.4 |
| `validate_simulation_depth_trends` | `diagnostics-checks.R` | N | 4.7 |
| `validate_simulation_output` | `core-montecarlo.R` | N | 4.4 |
| `validate_single_gp_predictions` | `diagnostics-checks.R` | N | 4.7 |
| `validate_statistical_config` | `statistics.R` | Y | 4.7 |
| `validate_statistical_results` | `statistics.R` | Y | 4.7 |
| `validate_statistical_results_safe` | `statistics.R` | N | 4.7 |
| `validate_training_groups` | `core-gp.R` | N | 4.5 |
| `validate_wkt_geometry` | `geometry.R` | N | 4.1 |
| `validate_wkt_string` | `geometry.R` | N | 4.1 |
| `van_genuchten` | `model-aws.R` | Y | 4.6 |
| `vectorized_type_conversion` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `within_component_property_interpolation` | `adapter-ssurgo-infill.R` | N | 4.1 |
| `wrap_nested_rasters` | `cache.R` | N | 4.2 |
| `wrap_percentile_list` | `cache.R` | N | 4.2 |
| `write_excel_with_metadata` | `utils.R` | N | 4.8 |
| `write_soil_data` | `io.R` | N | 4.8 |
| `zonal_distribution_from_posterior` | `core-fusion.R` | N | 4.3 |
