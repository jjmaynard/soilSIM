# Raster-Native Percentile-Based Distribution Fitting

Fits a distribution to a property's percentile-value rasters (e.g.
SSURGO low/rep/high, SOLUS low/pred/high) as pure
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
arithmetic and/or
[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)/[`terra::lapp()`](https://rspatial.github.io/terra/reference/lapp.html)
calls to *vectorized* base-R math functions (`qnorm`, `qbeta`,
`digamma`/`trigamma`) - never a per-cell optimizer, which is what makes
these fast across whole rasters.

Reuses `R/core-distributions.R`'s existing
[`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md)/
[`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md)/[`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md)
directly rather than duplicating them: those functions are pure
elementwise arithmetic (`log`/`exp`/`/` plus building a small,
non-spatial coefficient matrix from the fixed probability grid), so they
already work unchanged whether their `x`/`z` arguments are plain
numerics or
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s.

Family status:

- [`fit_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md)
  /
  [`quantile_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md) -
  EXACT.

- [`quantile_linear_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf_raster.md)
  (internal) - EXACT (nonparametric fallback target).

- [`fit_beta_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom_raster.md)
  /
  [`quantile_beta_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom_raster.md) -
  method-of-moments Beta fit, APPROXIMATE relative to MLE, used only as
  the Newton-Raphson seed below.

- [`fit_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md)
  /
  [`quantile_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md) -
  vectorized Newton-Raphson Beta MLE, validated against
  [`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
  (~1e-3 to 1e-5).

- [`fit_metalog_linear_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear_raster.md)
  /
  [`quantile_metalog_linear_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear_raster.md)
  /
  [`check_metalog_feasibility_raster()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasibility_raster.md)
  /
  [`quantile_metalog_linear_with_fallback_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_with_fallback_raster.md) -
  exact linear-solve metalog reformulation (matches
  `rmetalog::metalog()` to ~1e-12 when its own fit is feasible), with a
  fallback to `linear_cdf` for the cells where it isn't.

- [`raster_digamma()`](https://jjmaynard.github.io/soilSIM/reference/raster_digamma.md)
  /
  [`raster_trigamma()`](https://jjmaynard.github.io/soilSIM/reference/raster_digamma.md)
  (internal) -
  [`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
  wrappers used by the Newton-Raphson Beta fit.

`spline` is not provided as a raster family: its accuracy relative to
R's `splinefun(method = "monoH.FC")` is not confirmed bit-exact.

The fusion routes in `R/core-fusion.R`
([`fuse_closed_form()`](https://jjmaynard.github.io/soilSIM/reference/fuse_closed_form.md),
[`fuse_metalog_adapter()`](https://jjmaynard.github.io/soilSIM/reference/fuse_metalog_adapter.md),
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md),
...) are the only in-package callers.
