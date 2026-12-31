# Distribution Fitting, ILR Composition Utilities, Correlation-Matrix Utilities, and Percentile Sampling

Data-source-agnostic statistical core shared by `core-montecarlo.R`
(percentile-triplet fitting, composition groups, correlation-matrix
utilities), `core-fusion.R` (ILR transforms, percentile sampling),
`core-simulation.R`
([`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md),
ILR, matrix repair), `core-gp.R` (matrix repair), `statistics.R`
([`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)),
and `diagnostics-checks.R`
([`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)).

Contents: (1) percentile-triplet fitters and quantile dispatch
([`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
/
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
and the family-specific helpers); (2) the ILR (isometric log-ratio)
transform for 3-part compositions; (3) correlation-matrix repair,
validation, and robust estimation; (4) composition-group orchestration
used by the Monte Carlo engine; (5) arbitrary-percentile-count sampling
([`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
documented under the `percentile_sampling` topic below).

The percentile-triplet fitting/quantile functions are closed-form base-R
vector arithmetic. The Beta fit is a vectorized Newton-Raphson MLE
(agrees with
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
to ~1e-3 to 1e-5); the metalog fit is an exact linear solve when the
number of interior percentiles equals the number of terms (agrees with
`rmetalog::metalog()` to ~1e-12), so the `rmetalog` package is not
required.

`ilr_forward(clay, sand, silt)` equals `compositions::ilr()` of (silt,
sand, clay) with the two columns swapped, so the `compositions` package
is not required either.
