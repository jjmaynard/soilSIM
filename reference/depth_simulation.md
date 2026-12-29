# Soil Profile Depth Simulation

SSURGO-based soil-profile horizon-depth simulation: top-down/bottom-up
depth simulation, thickness-variability estimation via repeated
simulation, OSD-distinctness-derived boundary perturbation, and
[`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html)-level
orchestration through the internal S3 generic
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)
(a `SoilProfileCollection`, sequential or parallel, or a mukey that is
fetched from SSURGO first).

Except for
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
(used by the property-simulation pipeline), these functions are internal
(`soilSIM:::`). The random triangular-distribution sampler they rely on,
[`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md),
lives in `R/core-distributions.R`.
