# soilSIM: Architecture Overview

*Entry point for the detailed developer documentation in this directory. Read this first, then
follow the links below into whichever functional area you need.*

## What soilSIM is

`soilSIM` simulates soil properties and fuses estimates from multiple soil data products under
uncertainty. Its core statistical machinery - percentile-triplet and arbitrary-percentile
distribution fitting, correlated Monte Carlo simulation, Gaussian-process depth-trend modeling, and
Bayesian updating/fusion (scalar and raster-native) - is **data-source-agnostic by design**: it
operates on any low/representative/high triplet or prior/likelihood pair, regardless of where the
numbers came from. SSURGO and SOLUS100 are the two concrete data-source **adapters** wired in
today, supplying the prior and likelihood sides (respectively) of the raster fusion pipeline. The
architecture is split this way so that additional data sources (e.g. HWSD, SoilGrids) can
plug in as new adapters alongside SSURGO/SOLUS, reusing the same simulation/fusion core rather than
duplicating it. See `?soilSIM` for the package-level roxygen summary of this framing.

The ten group documents (01-10) go one level deeper than that package doc or the per-function
`.Rd`/roxygen reference: each covers a functional group's full function signatures, internal call
graphs, cross-file dependencies, data flow, and known limitations. They are the source of the
"Architecture" articles on the pkgdown site (`data-raw/generate_architecture_articles.R` regenerates
`vignettes/articles/architecture-*.Rmd` from them). For one consolidated description of every function,
how the functions connect, and all use cases, see `SOILSIM_MASTER_REFERENCE.md` in this directory (it is
not an article and is not regenerated from these documents).

## The layers

Code is organized in four layers; each layer calls only the layers below it in this list.

```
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
```

- **Support** (`10_utilities.md`, plus `cache.R` in `09`): validation, horizon classification
  (`is_unsuitable()`, `classify_horizon_material()`), logging (quiet by default; `verbose` arguments
  raise it per call), configuration, file I/O, the `future`-based parallel helper, package constants,
  WKT/property-name validation, and the S3 result classes. Nothing here depends on the simulation
  or fusion code; the two reaches into the SSURGO adapter are described in `10`.
- **Core** (`03`, `04`, `05`, `06`, `08`, `09`, `02`): the statistical machinery. It names no data source.
- **Adapters** (`01`, `06`, `07`, `09`): acquire, clean and shape one data product's output into
  the generic low/representative/high or percentile form the core consumes.
- **Orchestrators**: chain adapters and core into end-to-end runs (a fused raster, a Monte Carlo
  ensemble, a diagnostic report).

## Exported versus internal

Only user-facing building blocks are exported (`@export`); most pipeline orchestrators are documented
but `@keywords internal`, so a user who only did `library(soilSIM)` calls them as `soilSIM:::name()`.
The group documents state the status of every function. For the main entry points:

| Group | Exported | Internal (`soilSIM:::`) |
|---|---|---|
| 01 SSURGO acquisition/processing/infilling | `process_ssurgo_data()`, `process_soil_properties_comprehensive()`, `default_property_config()`, `create_custom_property_config()` and the other exports of `adapter-ssurgo-*.R` | `fetch_ssurgo_data()`, `download_ssurgo_tabular()`, `infill_soil_property()`, `validate_wkt_geometry()` |
| 02 Statistics & diagnostics | `analyze_soil_statistics()` and the other statistics functions, `diagnose_workflow()` | `generate_validation_report()`, `diagnose_simulation()` and every `diagnostics-checks.R` helper |
| 03 Distributions & correlations | `fit_percentile_triplet()`, `quantile_from_fit()`, `ilr_forward()`, `ilr_inverse()` and the other fitters/quantile functions | `simulate_from_percentiles()` and the `sim_*` samplers |
| 04 Monte Carlo | `simulate_monte_carlo()`, `default_monte_carlo_config()` | `simulate_correlated_properties()` and the rest of the engine |
| 05 GP modeling | `fit_depth_gp_models()`, `adjust_simulation_depthwise()`, `apply_gp_depth_trends()`, `apply_nrcs_trend_adjustments()`, `apply_local_gp_adjustments()`, `predict_gp_depth_trends()` | `apply_depth_gp_to_simulation()`, `simulate_soil_properties()` |
| 06 Profile/component/depth simulation | `simulate_component_composition()`, `remove_organic_layer()` | `simulate_cokey_generalized()`, `simulate_and_perturb_soil_profiles()`, `simulate_profile_depths()` |
| 07 AWS / Van Genuchten | `van_genuchten()` | `compute_aws()`, `simulate_vg_aws()` |
| 08 Scalar Bayesian updating | `fuse_normal_normal()`, `fuse_beta()`, `fuse_gamma()`, `fuse_distribution()`, `update_prior()`, `fuse_bivariate_normal()` and the `convert_*` moment converters | - |
| 09 Raster fusion + adapters | `fuse_property()` (generic), `fuse_adaptive()`, `simulate_ssurgo_mapunit_draws()`, `fetch_ssurgo_percentiles()`, `fetch_ssurgo_mukey_raster()`, `fetch_solus_percentiles()` and the other exported SOLUS functions, `cache_get()`/`cache_set()`, `remarginalize_awc()` | `run_fusion()`, `run_fusion_group()`, `run_fusion_multiproperty()`, `fuse_property_adaptive()`, `fuse_texture_group()`, `infill_ssurgo_data()` |
| 10 Utilities | `is_unsuitable()`, `classify_horizon_material()`, `validate_data_quality()`, `default_config()`, `new_soilSIM_*()` constructors and S3 methods | logging, configuration, I/O, `run_parallel_lapply()`, statistical helpers |

## End-to-end workflow (SSURGO/SOLUS raster fusion path)

Exported entry points are marked `[E]`; internal orchestrators `[I]` (call with `soilSIM:::`).

```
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
```

Not every path runs through all of this - e.g. a caller who only wants tabular Monte Carlo
estimates from SSURGO alone stops after step 05/06 and never touches the raster fusion group.
`08 Bayesian updating (scalar)` provides the same fusion primitives `09`'s raster pipeline is built
on, as standalone building blocks; `04`'s tabular pipeline does not call them directly.

## R files and their documents

Every file in `R/` and where it is documented. The layer column uses the layers above.

| R file | Layer | Document |
|---|---|---|
| `adapter-ssurgo-acquire.R` | adapter | [01](01_data_acquisition_processing.md) |
| `adapter-ssurgo-process.R` | adapter | [01](01_data_acquisition_processing.md) |
| `adapter-ssurgo-infill.R` | adapter | [01](01_data_acquisition_processing.md) |
| `adapter-ssurgo-simulate.R` | adapter / orchestrator | [09](09_multi_source_raster_fusion_pipeline.md) (also referenced from [06](06_profile_component_depth_simulation.md)) |
| `adapter-solus.R` | adapter | [09](09_multi_source_raster_fusion_pipeline.md) |
| `statistics.R` | core | [02](02_statistics_diagnostics.md) |
| `diagnostics.R`, `diagnostics-checks.R` | core (QA) | [02](02_statistics_diagnostics.md) |
| `core-distributions.R`, `core-correlations.R` | core | [03](03_distribution_fitting_correlations.md) |
| `core-montecarlo.R` | core | [04](04_monte_carlo_simulation.md) |
| `core-gp.R` | core | [05](05_gp_modeling_multivariate_adjustment.md) |
| `core-simulation.R` | core | [06](06_profile_component_depth_simulation.md) |
| `model-aws.R` | adapter-side model (leaf) | [07](07_aws_van_genuchten_modeling.md) |
| `core-fusion.R` | core | scalar primitives: [08](08_bayesian_updating.md); raster fusion, per-pixel bridge: [09](09_multi_source_raster_fusion_pipeline.md) |
| `orchestrate-fusion.R` | orchestrator | [09](09_multi_source_raster_fusion_pipeline.md) |
| `core-distributions-raster.R` | core | [09](09_multi_source_raster_fusion_pipeline.md) |
| `cache.R` | support | [09](09_multi_source_raster_fusion_pipeline.md) |
| `utils.R`, `logging.R`, `config.R`, `io.R`, `parallel.R`, `constants.R`, `classes.R`, `soilSIM-package.R` | support | [10](10_utilities.md) |
| `geometry.R`, `property-names.R` | support | [10](10_utilities.md) |
| `sysdata.rda` (bundled KSSL correlation matrices) | data | [10](10_utilities.md), read through `core-correlations.R` ([03](03_distribution_fitting_correlations.md)) |

## Group documents

| #  | Document                                                                              | Functional area                                                 | Key R/ files                                                                                                                |
| -- | ------------------------------------------------------------------------------------- | --------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| 01 | [01_data_acquisition_processing.md](01_data_acquisition_processing.md)                 | SSURGO data acquisition, cleaning, infilling                    | `adapter-ssurgo-acquire.R`, `adapter-ssurgo-process.R`, `adapter-ssurgo-infill.R`                                           |
| 02 | [02_statistics_diagnostics.md](02_statistics_diagnostics.md)                           | Statistical characterization + workflow QA                      | `statistics.R`, `diagnostics.R`, `diagnostics-checks.R`                                                                     |
| 03 | [03_distribution_fitting_correlations.md](03_distribution_fitting_correlations.md)     | Percentile fitting, ILR transforms, correlation matrices (core) | `core-distributions.R`, `core-correlations.R`                                                                               |
| 04 | [04_monte_carlo_simulation.md](04_monte_carlo_simulation.md)                           | Correlated Monte Carlo simulation engine (core)                 | `core-montecarlo.R`                                                                                                         |
| 05 | [05_gp_modeling_multivariate_adjustment.md](05_gp_modeling_multivariate_adjustment.md) | GP depth-trend modeling + multivariate (copula) adjustment      | `core-gp.R`                                                                                                                 |
| 06 | [06_profile_component_depth_simulation.md](06_profile_component_depth_simulation.md)   | Component composition + horizon depth/thickness simulation      | `core-simulation.R`                                                                                                         |
| 07 | [07_aws_van_genuchten_modeling.md](07_aws_van_genuchten_modeling.md)                   | Available water storage / Van Genuchten modeling                | `model-aws.R`                                                                                                               |
| 08 | [08_bayesian_updating.md](08_bayesian_updating.md)                                     | Scalar Bayesian updating/fusion (core)                          | `core-fusion.R` (scalar primitives)                                                                                         |
| 09 | [09_multi_source_raster_fusion_pipeline.md](09_multi_source_raster_fusion_pipeline.md) | Raster-native fusion core + SSURGO/SOLUS100 adapters            | `core-distributions-raster.R`, `core-fusion.R` (raster fusion), `orchestrate-fusion.R`, `cache.R`, `adapter-ssurgo-simulate.R`, `adapter-solus.R` |
| 10 | [10_utilities.md](10_utilities.md)                                                     | Shared validation, logging, config, I/O, parallel, S3 classes (support layer) | `utils.R`, `logging.R`, `config.R`, `io.R`, `parallel.R`, `constants.R`, `classes.R`, `geometry.R`, `property-names.R`, `soilSIM-package.R`, `sysdata.rda` |

`02 Statistics & diagnostics`, `07 AWS/Van Genuchten modeling`, and `10 Utilities` sit alongside
the core/adapter split: Statistics & Diagnostics validates output from the core and both adapters;
AWS modeling is a self-contained leaf that consumes component/texture data (from either adapter's
simulation output) but nothing calls into it; Utilities is the shared support layer everything
else builds on (validation, logging, configuration, I/O, S3 classes - see `10_utilities.md` for the
narrow reaches back into the SSURGO adapter).

## Cross-cutting behavior worth knowing before reading a group document

- **Quiet by default.** `log_message()` defaults to the `WARN` level; passing `verbose = TRUE` to a
  function (or `options(ssurgo.verbose = TRUE)`) prints `INFO` narration for that call.
- **Organic (O) horizons.** The SSURGO infill and simulation path keeps organic horizons at their true
  depths and gives them organic-appropriate estimates (`is_unsuitable(exclude_organic = TRUE)`,
  `classify_horizon_material()`); `remove_organic_layer()` is an opt-in utility, no longer called by
  `simulate_ssurgo_mapunit_draws()`.
- **Result classes.** Engines return classed lists (`soilSIM_simulation`, `soilSIM_statistics`,
  `soilSIM_gp_models`, `soilSIM_fusion`, `soilSIM_diagnostics`, `soilSIM_property_config`; `$` access is
  unchanged); see `10`.
- **Parallel work** goes through one `future`-based helper (`run_parallel_lapply()`); RNG-using
  callers use `future_seed`, and the SSURGO simulation entry points accept an optional `seed`.
