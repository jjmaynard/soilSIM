# Simulate and Perturb Soil Profiles

Takes a `SoilProfileCollection` object and perturbs its horizons to
simulate variability in soil profile thickness and boundary depths. The
simulation is performed in two steps: first, horizon thickness is
perturbed based on simulated thickness variability (using a top-down or
bottom-up simulation method), and then the boundary depths are perturbed
using distinctness-derived offsets. If the profile contains only one
horizon, the function simply replicates the profile.

## Usage

``` r
simulate_and_perturb_soil_profiles(soil_profile)
```

## Arguments

- soil_profile:

  A single-profile
  [`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html)
  whose horizons carry `mukey`, `id`, `cokey`, `compname`, `hzname`,
  `sim_comppct`, `hzdept_l/r/h`, `hzdepb_l/r/h` and `hzthk_l` columns
  (`sim_comppct` a single value per profile).

## Value

A SoilProfileCollection of `sim_comppct` perturbed realizations. Horizon
columns are `mukey`, `id`, `cokey`, `compname`, `hzname`, `sim_comppct`,
`hzdept_r`, `hzdepb_r`, `thickness_sd`, `bound_sd` and the final clamped
`top`/`bottom`. A one-horizon profile is replicated unchanged (IDs
suffixed `_sim_<i>`) without any OSD lookup. Simulated depths are
clamped to each horizon's original `hzdept_l`/`hzdepb_h` when those are
present.

## Known limitation

This function requires `soil_profile`'s horizons to already carry a
`sim_comppct` column (it derives the number of simulations to run from
`unique(horizons(soil_profile)$sim_comppct)`).
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
(`R/core-simulation.R`) produces this column, but at component (`cokey`)
grain, not horizon grain - callers must
`dplyr::left_join(horizon_data, simulate_component_composition(component_data), by = "cokey")`
before calling this function; it will still error with a missing-column
condition if that join hasn't been done first.
