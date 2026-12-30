# soilSIM: Architecture Overview

*Entry point for the detailed developer documentation in this directory.
Read this first, then follow the links below into whichever functional
area you need.*

## What soilSIM is

`soilSIM` simulates soil properties and fuses estimates from multiple
soil data products under uncertainty. Its core statistical machinery -
percentile-triplet and arbitrary-percentile distribution fitting,
correlated Monte Carlo simulation, Gaussian-process depth-trend
modeling, and Bayesian updating/fusion (scalar and raster-native) - is
**data-source-agnostic by design**: it operates on any
low/representative/high triplet or prior/likelihood pair, regardless of
where the numbers came from. SSURGO and SOLUS100 are the two concrete
data-source **adapters** wired in today, supplying the prior and
likelihood sides (respectively) of the raster fusion pipeline. The
architecture is split this way so that additional data sources
(e.g. HWSD, SoilGrids) can plug in as new adapters alongside
SSURGO/SOLUS, reusing the same simulation/fusion core rather than
duplicating it. See
[`?soilSIM`](https://jjmaynard.github.io/soilSIM/reference/soilSIM-package.md)
for the package-level roxygen summary of this framing.

The ten group documents (01-10) go one level deeper than that package
doc or the per-function `.Rd`/roxygen reference: each covers a
functional group’s full function signatures, internal call graphs,
cross-file dependencies, data flow, and known limitations. They are the
source of the “Architecture” articles on the pkgdown site
(`data-raw/generate_architecture_articles.R` regenerates
`vignettes/articles/architecture-*.Rmd` from them). For one consolidated
description of every function, how the functions connect, and all use
cases, see `SOILSIM_MASTER_REFERENCE.md` in this directory (it is not an
article and is not regenerated from these documents).

## The layers

Code is organized in four layers; each layer calls only the layers below
it in this list.

       ORCHESTRATORS   run_fusion(), run_fusion_group(), run_fusion_multiproperty()        (orchestrate-fusion.R)
       (glue a whole  simulate_ssurgo_mapunit_draws(), infill_ssurgo_data()               (adapter-ssurgo-simulate.R)
        pipeline)      fetch_ssurgo_data(), diagnose_workflow(), simulate_monte_carlo()
                                        │
       ADAPTERS        SSURGO: adapter-ssurgo-acquire.R / -process.R / -infill.R / -simulate.R
       (data-source    SOLUS100: adapter-solus.R            AWS model: model-aws.R
        specific)      (further adapters, e.g. HWSD or SoilGrids, would plug in here)
                                        │
       CORE            core-distributions.R, core-distributions-raster.R, core-correlations.R,
       (data-source    core-montecarlo.R, core-gp.R, core-simulation.R, core-fusion.R,
        agnostic)      statistics.R, diagnostics.R, diagnostics-checks.R
                                        │
       SUPPORT         utils.R, logging.R, config.R, io.R, parallel.R, constants.R, classes.R,
       (shared,        geometry.R, property-names.R, cache.R, soilSIM-package.R, sysdata.rda
        leaf)

- **Support**
  ([Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md),
  plus `cache.R` in `09`): validation, horizon classification
  ([`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)),
  logging (quiet by default; `verbose` arguments raise it per call),
  configuration, file I/O, the `future`-based parallel helper, package
  constants, WKT/property-name validation, and the S3 result classes.
  Nothing here depends on the simulation or fusion code; the two reaches
  into the SSURGO adapter are described in `10`.
- **Core** (`03`, `04`, `05`, `06`, `08`, `09`, `02`): the statistical
  machinery. It names no data source.
- **Adapters** (`01`, `06`, `07`, `09`): acquire, clean and shape one
  data product’s output into the generic low/representative/high or
  percentile form the core consumes.
- **Orchestrators**: chain adapters and core into end-to-end runs (a
  fused raster, a Monte Carlo ensemble, a diagnostic report).

## Exported versus internal

Only user-facing building blocks are exported (`@export`); most pipeline
orchestrators are documented but `@keywords internal`, so a user who
only did [`library(soilSIM)`](https://jjmaynard.github.io/soilSIM/)
calls them as `soilSIM:::name()`. The group documents state the status
of every function. For the main entry points:

| Group | Exported | Internal (`soilSIM:::`) |
|----|----|----|
| 01 SSURGO acquisition/processing/infilling | [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md), [`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md), [`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md), [`create_custom_property_config()`](https://jjmaynard.github.io/soilSIM/reference/create_custom_property_config.md) and the other exports of `adapter-ssurgo-*.R` | [`fetch_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_data.md), [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md), [`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md), [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md) |
| 02 Statistics & diagnostics | [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md) and the other statistics functions, [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md) | [`generate_validation_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_validation_report.md), [`diagnose_simulation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation.md) and every `diagnostics-checks.R` helper |
| 03 Distributions & correlations | [`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md), [`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md), [`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md), [`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md) and the other fitters/quantile functions | [`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md) and the `sim_*` samplers |
| 04 Monte Carlo | [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md), [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md) | [`simulate_correlated_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_properties.md) and the rest of the engine |
| 05 GP modeling | [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md), [`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md), [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md), [`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md), [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md), [`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md) | [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md), [`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md) |
| 06 Profile/component/depth simulation | [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md), [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md) | [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md), [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md), [`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md) |
| 07 AWS / Van Genuchten | [`van_genuchten()`](https://jjmaynard.github.io/soilSIM/reference/van_genuchten.md) | [`compute_aws()`](https://jjmaynard.github.io/soilSIM/reference/compute_aws.md), [`simulate_vg_aws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_vg_aws.md) |
| 08 Scalar Bayesian updating | [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md), [`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md), [`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md), [`fuse_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fuse_distribution.md), [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md), [`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md) and the `convert_*` moment converters | \- |
| 09 Raster fusion + adapters | [`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md) (generic), [`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md), [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md), [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md), [`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md), [`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md) and the other exported SOLUS functions, [`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md), [`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md) | [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md), [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md), [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md), [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md), [`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md), [`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md) |
| 10 Utilities | [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md), [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md), [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md), [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md), `new_soilSIM_*()` constructors and S3 methods | logging, configuration, I/O, [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md), statistical helpers |

## End-to-end workflow (SSURGO/SOLUS raster fusion path)

Exported entry points are marked `[E]`; internal orchestrators `[I]`
(call with `soilSIM:::`).

    AOI (WKT / SpatVector) + property list
            │
            ▼
    ┌───────────────────────────────┐
    │ 01 fetch_ssurgo_data [I] /     │──► raw SSURGO tabular data (cached on disk)
    │    download_ssurgo_tabular [I] │
    └───────────────────────────────┘
            │
            ▼
    ┌───────────────────────────────┐
    │ 01 process_ssurgo_data [E] /   │──► cleaned, standardized horizon/component tables;
    │    process_soil_properties_    │    missing _l/_r/_h values infilled (organic horizons kept
    │    comprehensive [E]           │    and given organic-appropriate estimates)
    └───────────────────────────────┘
            │
            ▼
    ┌───────────────────────────────┐
    │ 03 fit_percentile_triplet [E]  │──► fitted distributions per property
    └───────────────────────────────┘
            │
            ▼
    ┌───────────────────────────────┐
    │ 04 simulate_monte_carlo [E]    │──► correlated property realizations
    └───────────────────────────────┘
            │
            ▼
    ┌───────────────────────────────┐
    │ 05 fit_depth_gp_models [E] /   │──► GP-depth-adjusted, correlation-preserved
    │    adjust_simulation_depthwise │    realizations
    │    [E]                         │
    └───────────────────────────────┘
            │
            ├──► 06 simulate_component_composition [E] (component composition);
            │    simulate_profile_depths [I] (horizon depth/thickness variability)
            │
            ├──► 07 compute_aws [I] (available water storage via ROSETTA/Van Genuchten;
            │    a leaf: nothing in the fusion path calls it)
            │
            ▼   (raster fusion path, driven by run_fusion() / run_fusion_multiproperty() [I])
    ┌───────────────────────────────┐        ┌───────────────────────────────┐
    │ 09 simulate_ssurgo_mapunit_    │        │ 09 fetch_solus_percentiles [E] │
    │    draws [E] -> prior raster   │        │    -> likelihood raster        │
    └──────────────┬────────────────┘        └──────────────┬────────────────┘
                   └──────────────────┬──────────────────────┘
                                      ▼
                        ┌───────────────────────────────┐
                        │ 09 fuse_property_adaptive [I]  │──► fused posterior SpatRaster
                        │    (built on 08's fusion       │    (returned as a soilSIM_fusion)
                        │    primitives, raster-native)  │
                        └───────────────────────────────┘
                                      │
                                      ▼
                        ┌───────────────────────────────┐
                        │ 02 diagnose_workflow [E]       │──► quality/validation report
                        └───────────────────────────────┘                (soilSIM_diagnostics)

Not every path runs through all of this - e.g. a caller who only wants
tabular Monte Carlo estimates from SSURGO alone stops after step 05/06
and never touches the raster fusion group.
`08 Bayesian updating (scalar)` provides the same fusion primitives
`09`’s raster pipeline is built on, as standalone building blocks;
`04`’s tabular pipeline does not call them directly.

## R files and their documents

Every file in `R/` and where it is documented. The layer column uses the
layers above.

| R file | Layer | Document |
|----|----|----|
| `adapter-ssurgo-acquire.R` | adapter | [Data Acquisition & Processing](https://jjmaynard.github.io/soilSIM/articles/architecture-data-acquisition-processing.md) |
| `adapter-ssurgo-process.R` | adapter | [Data Acquisition & Processing](https://jjmaynard.github.io/soilSIM/articles/architecture-data-acquisition-processing.md) |
| `adapter-ssurgo-infill.R` | adapter | [Data Acquisition & Processing](https://jjmaynard.github.io/soilSIM/articles/architecture-data-acquisition-processing.md) |
| `adapter-ssurgo-simulate.R` | adapter / orchestrator | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) (also referenced from [Profile, Component & Depth Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-profile-component-depth-simulation.md)) |
| `adapter-solus.R` | adapter | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |
| `statistics.R` | core | [Statistics & Diagnostics](https://jjmaynard.github.io/soilSIM/articles/architecture-statistics-diagnostics.md) |
| `diagnostics.R`, `diagnostics-checks.R` | core (QA) | [Statistics & Diagnostics](https://jjmaynard.github.io/soilSIM/articles/architecture-statistics-diagnostics.md) |
| `core-distributions.R`, `core-correlations.R` | core | [Distribution Fitting & Correlation Matrices](https://jjmaynard.github.io/soilSIM/articles/architecture-distribution-fitting-correlations.md) |
| `core-montecarlo.R` | core | [Monte Carlo Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-monte-carlo-simulation.md) |
| `core-gp.R` | core | [GP Depth Modeling & Multivariate Adjustment](https://jjmaynard.github.io/soilSIM/articles/architecture-gp-modeling-multivariate-adjustment.md) |
| `core-simulation.R` | core | [Profile, Component & Depth Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-profile-component-depth-simulation.md) |
| `model-aws.R` | adapter-side model (leaf) | [AWS / Van Genuchten Modeling](https://jjmaynard.github.io/soilSIM/articles/architecture-aws-van-genuchten-modeling.md) |
| `core-fusion.R` | core | scalar primitives: [Bayesian Updating (Scalar)](https://jjmaynard.github.io/soilSIM/articles/architecture-bayesian-updating.md); raster fusion, per-pixel bridge: [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |
| `orchestrate-fusion.R` | orchestrator | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |
| `core-distributions-raster.R` | core | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |
| `cache.R` | support | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |
| `utils.R`, `logging.R`, `config.R`, `io.R`, `parallel.R`, `constants.R`, `classes.R`, `soilSIM-package.R` | support | [Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md) |
| `geometry.R`, `property-names.R` | support | [Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md) |
| `sysdata.rda` (bundled KSSL correlation matrices) | data | [Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md), read through `core-correlations.R` ([Distribution Fitting & Correlation Matrices](https://jjmaynard.github.io/soilSIM/articles/architecture-distribution-fitting-correlations.md)) |

## Group documents

| \# | Document | Functional area | Key R/ files |
|----|----|----|----|
| 01 | [Data Acquisition & Processing](https://jjmaynard.github.io/soilSIM/articles/architecture-data-acquisition-processing.md) | SSURGO data acquisition, cleaning, infilling | `adapter-ssurgo-acquire.R`, `adapter-ssurgo-process.R`, `adapter-ssurgo-infill.R` |
| 02 | [Statistics & Diagnostics](https://jjmaynard.github.io/soilSIM/articles/architecture-statistics-diagnostics.md) | Statistical characterization + workflow QA | `statistics.R`, `diagnostics.R`, `diagnostics-checks.R` |
| 03 | [Distribution Fitting & Correlation Matrices](https://jjmaynard.github.io/soilSIM/articles/architecture-distribution-fitting-correlations.md) | Percentile fitting, ILR transforms, correlation matrices (core) | `core-distributions.R`, `core-correlations.R` |
| 04 | [Monte Carlo Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-monte-carlo-simulation.md) | Correlated Monte Carlo simulation engine (core) | `core-montecarlo.R` |
| 05 | [GP Depth Modeling & Multivariate Adjustment](https://jjmaynard.github.io/soilSIM/articles/architecture-gp-modeling-multivariate-adjustment.md) | GP depth-trend modeling + multivariate (copula) adjustment | `core-gp.R` |
| 06 | [Profile, Component & Depth Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-profile-component-depth-simulation.md) | Component composition + horizon depth/thickness simulation | `core-simulation.R` |
| 07 | [AWS / Van Genuchten Modeling](https://jjmaynard.github.io/soilSIM/articles/architecture-aws-van-genuchten-modeling.md) | Available water storage / Van Genuchten modeling | `model-aws.R` |
| 08 | [Bayesian Updating (Scalar)](https://jjmaynard.github.io/soilSIM/articles/architecture-bayesian-updating.md) | Scalar Bayesian updating/fusion (core) | `core-fusion.R` (scalar primitives) |
| 09 | [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) | Raster-native fusion core + SSURGO/SOLUS100 adapters | `core-distributions-raster.R`, `core-fusion.R` (raster fusion), `orchestrate-fusion.R`, `cache.R`, `adapter-ssurgo-simulate.R`, `adapter-solus.R` |
| 10 | [Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md) | Shared validation, logging, config, I/O, parallel, S3 classes (support layer) | `utils.R`, `logging.R`, `config.R`, `io.R`, `parallel.R`, `constants.R`, `classes.R`, `geometry.R`, `property-names.R`, `soilSIM-package.R`, `sysdata.rda` |

`02 Statistics & diagnostics`, `07 AWS/Van Genuchten modeling`, and
`10 Utilities` sit alongside the core/adapter split: Statistics &
Diagnostics validates output from the core and both adapters; AWS
modeling is a self-contained leaf that consumes component/texture data
(from either adapter’s simulation output) but nothing calls into it;
Utilities is the shared support layer everything else builds on
(validation, logging, configuration, I/O, S3 classes - see
[Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md)
for the narrow reaches back into the SSURGO adapter).

## Cross-cutting behavior worth knowing before reading a group document

- **Quiet by default.**
  [`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md)
  defaults to the `WARN` level; passing `verbose = TRUE` to a function
  (or `options(ssurgo.verbose = TRUE)`) prints `INFO` narration for that
  call.
- **Organic (O) horizons.** The SSURGO infill and simulation path keeps
  organic horizons at their true depths and gives them
  organic-appropriate estimates
  (`is_unsuitable(exclude_organic = TRUE)`,
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md));
  [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
  is an opt-in utility, no longer called by
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md).
- **Result classes.** Engines return classed lists
  (`soilSIM_simulation`, `soilSIM_statistics`, `soilSIM_gp_models`,
  `soilSIM_fusion`, `soilSIM_diagnostics`, `soilSIM_property_config`;
  `$` access is unchanged); see `10`.
- **Parallel work** goes through one `future`-based helper
  ([`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md));
  RNG-using callers use `future_seed`, and the SSURGO simulation entry
  points accept an optional `seed`.
