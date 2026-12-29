# Flexible Percentile-Based Distribution Sampling

Several "simulate a distribution from summary percentiles" approaches (a
piecewise-linear inverse-CDF, a monotonic-spline inverse-CDF, a
KDE/truncated-normal approach, and beta/normal parametric fits) behind a
single `method` argument of
[`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
for arbitrary percentile counts (not just SSURGO's low/rep/high
triplet). Complements
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)/[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
(section 1 of this file), which are the Monte Carlo engine's fixed
3-point fitter/evaluator. Only
[`compare_percentile_methods()`](https://jjmaynard.github.io/soilSIM/reference/compare_percentile_methods.md)
is exported; the other functions here are internal
([`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
[`extract_percentile_pairs()`](https://jjmaynard.github.io/soilSIM/reference/extract_percentile_pairs.md),
the `sim_*()` samplers,
[`compute_summary_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_summary_statistics.md),
[`validate_percentile_methods_synthetic()`](https://jjmaynard.github.io/soilSIM/reference/validate_percentile_methods_synthetic.md)).

`method = "metalog"` is not provided here (it would need the `rmetalog`
package, which soilSIM does not depend on); the dependency-free metalog
fitter
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)/[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md)
covers that need for the fixed-triplet case.
