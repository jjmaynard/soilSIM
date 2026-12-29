# Shared `future`/`future.apply` Parallel Dispatch Helper

A single internal helper,
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md),
through which the package runs its parallel work on
`future`/`future.apply`
([`future::multisession`](https://future.futureverse.org/reference/multisession.html),
which behaves identically on Windows and Unix). It handles worker-count
resolution, plan setup and restoration, propagation of the
`soil_workflow_log_config` option to workers, and the sequential
fallback. Callers: `process_cokeys_parallel()` (`core-gp.R`),
[`run_parallel_simulation()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_simulation.md)
(`core-montecarlo.R`),
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md)
(`adapter-ssurgo-simulate.R`) and
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)
for a `SoilProfileCollection` (`core-simulation.R`).
