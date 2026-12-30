# Bayesian Updating (Scalar)

## Overview

This functional area is the scalar (plain-vector) toolkit for fusing a
prior belief distribution with observed/likelihood data via Bayesian
updating, implemented in the first section of `R/core-fusion.R` (the
rest of the file is the raster-native fusion pipeline, covered by
`docs/09_multi_source_raster_fusion_pipeline.md`; a map of it is at the
end of this document). It offers both exact closed-form fusion (for
Normal, Beta, and Gamma families, plus a joint bivariate-Normal/ILR
route for clay/sand/silt texture) and a fully general grid-based kernel
density estimation (KDE) route that works for arbitrary distribution
shapes given raw samples on both sides. The scalar functions assume no
particular data source - only that a caller has a prior and a likelihood
expressed either as distributional parameters or as raw samples - and
they are pure, vectorized arithmetic, so the raster pipeline in the same
file reuses them unchanged on `SpatRaster` cell values. The tabular
Monte Carlo pipeline uses them through one bridge,
[`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)
in `core-montecarlo.R` (see Integration status below).

All functions in this document are exported (`@family bayesian-fusion`)
except
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md),
which is `@keywords internal` (call it as
`soilSIM:::fuse_texture_group_from_triplets()`).

## Core Functions

### Tier 1: Exact closed-form Normal-Normal fusion

#### 1. `fuse_normal_normal()` - Precision-Weighted Conjugate Normal-Normal Posterior

**Purpose**: Exact, closed-form Bayesian fusion of two Normal
distributions (a prior and a likelihood) into a posterior Normal, via
precision-weighted averaging.

**Parameters**:

``` r

fuse_normal_normal(prior_mu, prior_sigma, lik_mu, lik_sigma)
```

- `prior_mu`, `prior_sigma` - Prior mean/sd (numeric scalar or vector).
- `lik_mu`, `lik_sigma` - Likelihood mean/sd (numeric scalar or vector,
  same length as the prior args).

**Returns**: `list(mu = posterior mean, sigma = posterior sd)`.

**Algorithm/behavior**: Converts each side’s sd to precision
(`1 / sigma^2`), sums the two precisions to get the posterior precision
(`post_prec <- prior_prec + lik_prec`), takes the posterior sd as
`sqrt(1 / post_prec)`, and computes the posterior mean as the
precision-weighted average
`(prior_mu * prior_prec + lik_mu * lik_prec) / post_prec`. This is the
standard conjugate-Normal update rule: precisions (not variances) add.
Documented invariants, enforced by `tests/testthat/test-core-fusion.R`:
posterior `sigma <= min(prior_sigma, lik_sigma)` (fusing two beliefs can
only sharpen, never widen, the estimate); posterior `mu` is bounded
between `prior_mu` and `lik_mu`; and the function is symmetric under
swapping `(prior_mu, prior_sigma)` with `(lik_mu, lik_sigma)`
(prior/likelihood are just labels - the math doesn’t care which side is
which). It is fully vectorized, so
`prior_mu`/`prior_sigma`/`lik_mu`/`lik_sigma` can all be equal-length
vectors for elementwise fusion of many quantities/cells at once - the
property `R/core-fusion.R` relies on to apply this function unchanged to
`SpatRaster` cell values.

#### 2. `convert_normal_to_lognormal()` - Raw-Space to Log-Space Moment Conversion

**Purpose**: Moment-matches a raw-space Lognormal distribution’s mean/sd
onto the mu/sigma of its underlying (log-space) Normal, so that
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
can be reused in log-space for strictly-positive, right-skewed
properties (e.g. SOC, CEC) where fusing raw mean/sd as if Normal would
let the posterior place probability mass below zero.

**Parameters**:

``` r

convert_normal_to_lognormal(mu, sigma)
```

- `mu`, `sigma` - Raw-space mean/sd.

**Returns**: `list(mu = log-space mu, sigma = log-space sigma)`.

**Algorithm/behavior**: Computes
`sigma_log <- sqrt(log(1 + (sigma / mu)^2))` and
`mu_log <- log(mu) - sigma_log^2 / 2` - the standard closed-form
moment-matching formulas relating a Lognormal’s raw-space mean/sd to its
underlying Normal’s mu/sigma. The caller is expected to fuse in
log-space via
`fuse_normal_normal(mu_log_prior, sigma_log_prior, mu_log_lik, sigma_log_lik)`
and then convert the result back with
[`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md).

#### 3. `convert_lognormal_to_normal()` - Log-Space to Raw-Space Moment Conversion

**Purpose**: Inverse of
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md) -
converts log-space Normal(mu, sigma) parameters (e.g. a posterior
produced by fusing in log-space) back to the raw-space Lognormal’s
mean/sd.

**Parameters**:

``` r

convert_lognormal_to_normal(mu_log, sigma_log)
```

- `mu_log`, `sigma_log` - Log-space mean/sd.

**Returns**: `list(mu = raw-space mean, sigma = raw-space sd)`.

**Algorithm/behavior**: Computes `mu <- exp(mu_log + sigma_log^2 / 2)`
and
`sigma <- sqrt((exp(sigma_log^2) - 1) * exp(2 * mu_log + sigma_log^2))` -
the standard closed-form Lognormal moment formulas, the exact algebraic
inverse of
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md).

### Tier 2: Exact closed-form same-family fusion (Beta/Gamma)

#### 4. `fuse_beta()` - Beta-Beta Conjugate Fusion via Density Multiplication

**Purpose**: Exact, closed-form fusion of two independent Beta belief
distributions of the same family, derived from multiplying their
kernels: `Beta(a1,b1) x Beta(a2,b2) -> Beta(a1+a2-1, b1+b2-1)`.

**Parameters**:

``` r

fuse_beta(prior_alpha, prior_beta, lik_alpha, lik_beta)
```

- `prior_alpha`, `prior_beta` - Prior Beta shape parameters (numeric
  scalar or vector).
- `lik_alpha`, `lik_beta` - Likelihood Beta shape parameters (numeric
  scalar or vector).

**Returns**: `list(alpha = , beta = , feasible = )`.

**Algorithm/behavior**: Computes `alpha <- prior_alpha + lik_alpha - 1`
and `beta <- prior_beta + lik_beta - 1`, following directly from
multiplying the two Beta kernels `x^(a-1)(1-x)^(b-1)` and recognizing
the product as another (unnormalized) Beta kernel. This
addition-of-shape-parameters-minus-one is the Beta-family analogue of
Tier 1’s addition of Normal precisions. Because the resulting
`alpha`/`beta` must both stay positive to remain a valid distribution,
the function also returns a `feasible` flag:
`(prior_alpha + lik_alpha > 1) & (prior_beta + lik_beta > 1)`. Where
`feasible` is `FALSE`, the documented fallback route is to re-express
both input Betas as Normal moments via
[`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md),
fuse those moments with
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
and convert the result back with
[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md).

#### 5. `fuse_gamma()` - Gamma-Gamma Conjugate Fusion via Density Multiplication

**Purpose**: Exact, closed-form fusion of two independent Gamma
(shape/rate) belief distributions of the same family:
`Gamma(k1,r1) x Gamma(k2,r2) -> Gamma(k1+k2-1, r1+r2)`.

**Parameters**:

``` r

fuse_gamma(prior_shape, prior_rate, lik_shape, lik_rate)
```

- `prior_shape`, `prior_rate` - Prior Gamma shape/rate parameters
  (numeric scalar or vector).
- `lik_shape`, `lik_rate` - Likelihood Gamma shape/rate parameters
  (numeric scalar or vector).

**Returns**: `list(shape = , rate = , feasible = )`.

**Algorithm/behavior**: Computes `shape <- prior_shape + lik_shape - 1`
and `rate <- prior_rate + lik_rate`, derived from multiplying the two
Gamma kernels `x^(k-1)exp(-r*x)` - rates add outright (like Normal
precisions), while shapes add minus one (like Beta’s `alpha`/`beta`).
Validity requires the fused shape to stay positive, so
`feasible <- (prior_shape + lik_shape > 1)` is returned alongside. As
with
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
the documented infeasible-cell fallback is to re-express both sides as
Normal moments via
[`convert_gamma_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_gamma_to_moments.md),
fuse with
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
and convert back with
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md).

#### 6. `convert_moments_to_gamma()` - Method-of-Moments Gamma Fit

**Purpose**: Converts a mean/variance pair into Gamma shape/rate
parameters; used by the closed-form same-family route’s infeasible-cell
fallback.

**Parameters**:

``` r

convert_moments_to_gamma(mean, var)
```

- `mean`, `var` - Mean/variance to convert.

**Returns**: `list(shape = mean^2 / var, rate = mean / var)`.

**Algorithm/behavior**: Direct application of the standard Gamma
method-of-moments formulas (`shape = mean^2/var`, `rate = mean/var`); a
one-line closed-form conversion, no iteration.

#### 7. `convert_moments_to_beta()` - Method-of-Moments Beta Fit

**Purpose**: Converts a mean/variance pair into Beta alpha/beta
parameters; used by the closed-form same-family route’s infeasible-cell
fallback.

**Parameters**:

``` r

convert_moments_to_beta(mean, var)
```

- `mean`, `var` - Mean/variance to convert.

**Returns**: `list(alpha = , beta = )`.

**Algorithm/behavior**: Computes the common factor
`common <- mean * (1 - mean) / var - 1`, then `alpha <- mean * common`
and `beta <- (1 - mean) * common` - the standard Beta method-of-moments
formulas.

#### 8. `convert_beta_to_moments()` - Beta’s Own Mean/Variance

**Purpose**: The inverse direction of
[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md) -
computes a Beta distribution’s mean/variance from its own
`(alpha, beta)` parameters, used to re-express an infeasible same-family
fusion’s inputs as Normal moments before falling back to
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md).

**Parameters**:

``` r

convert_beta_to_moments(alpha, beta)
```

- `alpha`, `beta` - Beta shape parameters.

**Returns**:
`list(mean = alpha / (alpha + beta), var = (alpha * beta) / ((alpha + beta)^2 * (alpha + beta + 1)))`.

**Algorithm/behavior**: Direct application of the standard closed-form
Beta mean/variance formulas.

#### 9. `convert_gamma_to_moments()` - Gamma’s Own Mean/Variance

**Purpose**: The inverse direction of
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md) -
computes a Gamma distribution’s mean/variance from its own
`(shape, rate)` parameters, used the same way as
[`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md)
in the infeasible-cell fallback.

**Parameters**:

``` r

convert_gamma_to_moments(shape, rate)
```

- `shape`, `rate` - Gamma shape/rate parameters.

**Returns**: `list(mean = shape / rate, var = shape / rate^2)`.

**Algorithm/behavior**: Direct application of the standard closed-form
Gamma mean/variance formulas.

#### 10. `fuse_distribution()` - Same-Family Dispatcher

**Purpose**: Dispatches to the correct closed-form fusion function (Tier
1 or Tier 2) based on a `family` argument, given both sides’ parameters
as named lists.

**Parameters**:

``` r

fuse_distribution(prior_params, lik_params, family = c("normal", "beta", "gamma"))
```

- `prior_params`, `lik_params` - Named lists of that family’s
  parameters: `list(mu=, sigma=)` for `"normal"`, `list(alpha=, beta=)`
  for `"beta"`, `list(shape=, rate=)` for `"gamma"`.
- `family` - One of `"normal"`, `"beta"`, `"gamma"` (matched via
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html)). Both sides
  must already be fit in this same family - there is no closed form for
  fusing mismatched families;
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
  (Tier 3) is required for that.

**Returns**: The matching `fuse_*()` function’s return value
(i.e. [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)’s,
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)’s,
or
[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md)’s
return shape, depending on `family`).

**Algorithm/behavior**: A plain
[`switch()`](https://rdrr.io/r/base/switch.html) on `family` (after
[`match.arg()`](https://rdrr.io/r/base/match.arg.html)
validates/defaults it) that unpacks `prior_params`/`lik_params`’s named
elements and forwards them positionally to
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
or
[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md).
No logic of its own beyond argument routing.

### Tier 3: Fully general grid-KDE fusion

#### 11. `update_prior()` - Grid-Based KDE Bayesian Update

**Purpose**: Fully general Bayesian fusion of a prior and likelihood
distribution, given only raw samples on both sides - no distributional
family assumption, and the two sides need not even match families. Works
by estimating both densities on a shared grid via kernel density
estimation (KDE), multiplying them per Bayes’ rule, normalizing, and
resampling from the resulting posterior. Optionally reports grid-exact
posterior moments and percentiles.

**Parameters**:

``` r

update_prior(prior_distribution, likelihood_distribution, grid_range = NULL,
             grid_resolution = 0.01, n = 1000, winsorize_probs = NULL,
             posterior_probs = NULL)
```

- `prior_distribution`, `likelihood_distribution` - Numeric vectors of
  raw samples (not distributional parameters).
- `grid_range` - Optional length-2 vector giving the grid’s min/max. If
  `NULL` (the default), derived from the combined range of both inputs,
  padded by 1 on each side.
- `grid_resolution` - Step size of the evaluation grid (default `0.01`).
- `n` - Number of posterior samples to draw (default `1000`).
- `winsorize_probs` - Optional length-2 vector `c(lower, upper)`
  (e.g. `c(0.01, 0.99)`). When supplied, each side’s sample is
  independently clipped to its OWN
  [`quantile()`](https://rdrr.io/r/stats/quantile.html) range at these
  probabilities before the density estimate. `NULL` (default) applies no
  clipping.
- `posterior_probs` - Optional probabilities (0-1) at which to report
  posterior percentiles. `NULL` (default) returns the plain sample
  vector.

**Returns**: With `posterior_probs = NULL`, a numeric vector of `n`
samples drawn from the posterior. With `posterior_probs` supplied, a
list: `samples` (the same `n`-length resample), `mean`/`var` (computed
exactly from the discretized posterior,
`sum(value_grid * posterior_prob)` and its variance analogue - no
resampling noise), `percentiles` (a named numeric vector, names
`paste0("P", round(posterior_probs * 100))`, e.g. `"P5"`, `"P50"`, read
off `cumsum(posterior_prob)`, accurate to within `grid_resolution`), and
`value_grid`/`posterior_prob` (the discretized posterior itself).

**Algorithm/behavior**: If `winsorize_probs` is set, each side is
clipped to its own quantile range first. If `grid_range` is not
supplied, the grid bounds are set to
`min(c(prior_distribution, likelihood_distribution)) - 1` and
`max(...) + 1`; otherwise the supplied bounds are used directly. A
regular grid
`value_grid <- seq(grid_min, grid_max, by = grid_resolution)` is built.
[`stats::density()`](https://rdrr.io/r/stats/density.html) (with
`bw = "nrd0"`, the default bandwidth-selection rule) estimates each
side’s density evaluated over exactly that grid
(`from = grid_min, to = grid_max, n = length(value_grid)`). Each density
is then interpolated back onto `value_grid` via
[`stats::approxfun()`](https://rdrr.io/r/stats/approxfun.html), and both
are individually normalized to sum to 1 so they behave as discrete
probability masses over the grid. The two normalized densities are
multiplied elementwise (Bayes’ rule: posterior proportional to prior
times likelihood) and renormalized to sum to 1, giving `posterior_prob`.
Finally, `n` samples are drawn from `value_grid` with
`sample(..., prob = posterior_prob, replace = TRUE)`. When
`posterior_probs` is supplied, the percentiles come from
`findInterval(posterior_probs, cumsum(posterior_prob)) + 1` on the grid
and the moments from the grid distribution directly, so they do not
depend on `n`. The function consumes the RNG
([`sample()`](https://rdrr.io/r/base/sample.html)) and never sets a
seed. This is fully general (any shape, any family, even mismatched
sides between prior and likelihood) but considerably more expensive than
the closed-form tiers, and it needs raw samples rather than
distributional parameters on both sides. The raster pipeline calls it
once per cell with `posterior_probs` set (see the map at the end of this
document).

### Joint (compositional) fusion for texture (clay/sand/silt)

#### 12. `fuse_bivariate_normal()` - Precision-Matrix Fusion for 2D Normal Beliefs

**Purpose**: Fuses two independent bivariate Normal beliefs about the
same 2D quantity (used here for ILR-transformed clay/sand/silt texture
coordinates), the direct multivariate generalization of
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)’s
scalar-precision addition: precision MATRICES add instead of scalar
precisions.

**Parameters**:

``` r

fuse_bivariate_normal(mu1, Sigma1, mu2, Sigma2)
```

- `mu1`, `mu2` - Length-2 mean vectors.
- `Sigma1`, `Sigma2` - 2x2 covariance matrices.

**Returns**:
`list(mu = fused mean vector, Sigma = fused covariance matrix)`.

**Algorithm/behavior**: Inverts each covariance matrix to get its
precision matrix (`P1 <- solve(Sigma1)`, `P2 <- solve(Sigma2)`), sums
the precision matrices and inverts back to get the posterior covariance
(`Sigma_post <- solve(P1 + P2)`), and computes the posterior mean as
`Sigma_post %*% (P1 %*% mu1 + P2 %*% mu2)` (the precision-weighted
average, in matrix form) coerced to a plain numeric vector via
[`as.numeric()`](https://rdrr.io/r/base/numeric.html).

#### 13. `fuse_texture_group_from_triplets()` - Joint ILR-Space Texture Fusion

Internal (`@keywords internal`; call as
`soilSIM:::fuse_texture_group_from_triplets()`).

**Purpose**: Fuses two full clay/sand/silt low-representative-high
triplets (a prior set and a likelihood/observed set) jointly, in ILR
(isometric log-ratio) space, so the fused posterior composition is
guaranteed to sum to 100 by construction. This exists because
independent per-fraction fusion (e.g. three separate
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)
calls, one per texture fraction) measurably breaks sum-to-100 - an error
of up to 10.5 percentage points on realistic synthetic data - since it
ignores the negative cross-fraction correlation inherent to any 3-part
composition.

**Parameters**:

``` r

fuse_texture_group_from_triplets(prior_triplets, lik_triplets, z_prior, z_lik,
                                  n_mc = 2000, n_samples = 1000, total = 100)
```

- `prior_triplets`, `lik_triplets` - Named lists with elements `clay`,
  `sand`, `silt`, each a length-3 numeric vector `c(low, rep, high)`.
  These keys are positional-role placeholders matching
  `core-distributions.R`’s
  [`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)
  parameter naming (`low_clay`/`low_sand`/`low_silt`, i.e. position
  1/2/3 of the ILR sequential binary partition), not an identity
  requirement - callers (`core-montecarlo.R`’s
  [`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md),
  once per horizon) build them from `composition_groups$texture$members`
  in whatever order that configuration specifies.
- `z_prior`, `z_lik` - Standard-normal quantile matching each side’s
  low/high interval (e.g. `qnorm(0.95)` for a 5th/95th-percentile
  low/high).
- `n_mc` - Monte Carlo sample size passed to
  [`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)
  (default `2000`).
- `n_samples` - Number of posterior composition samples to draw (default
  `1000`).
- `total` - Composition target sum (default `100`).

**Returns**:
`list(posterior_samples = <n_samples x 3 matrix, columns clay/sand/silt, guaranteed sum-to-`total`by construction>, ilr_mu = , ilr_Sigma = )`.

**Algorithm/behavior**: Calls `core-distributions.R`’s
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)
once per side (prior and likelihood), each time unpacking that side’s
`clay`/`sand`/`silt` triplets into the `low_*`/`rep_*`/`high_*`
arguments that function expects, along with that side’s own `z` quantile
and the shared `n_mc`. Each call returns an ILR-space `(mu, Sigma)` pair
summarizing that side’s belief about the 2D ILR-transformed composition.
The two `(mu, Sigma)` pairs are then fused with
[`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md)
(precision matrices add). Finally, `core-distributions.R`’s
`sample_ilr_posterior(fused$mu, fused$Sigma, n = n_samples, total = total)`
draws `n_samples` posterior composition samples in raw clay/sand/silt
space, guaranteed by construction (via
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md))
to sum to `total` and stay within `[0, total]`. The function returns
those samples alongside the fused ILR-space `mu`/`Sigma` for diagnostic
use.

### Shape-based dispatcher

#### 14. `fuse_property()` - Top-Level Fusion Entry Point (S3 generic)

**Purpose**:
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
is an S3 generic that dispatches on the CLASS of `prior`. The default
method
([`fuse_property.default()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md))
is the scalar/tabular entry point: it dispatches between the general
(Tier 3) and closed-form (Tiers 1/2) routes based on the SHAPE of the
`prior`/`likelihood` arguments, rather than on a caller-supplied or
heuristically-guessed method flag. This contrasts with the raster-native
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
which dispatches between routes by AOI cell count - a concept with no
tabular analogue. A list tagged by
[`new_percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/new_percentile_rasters.md)
instead goes to
[`fuse_property.percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md),
the raster method (below).

**Parameters** (default method):

``` r

fuse_property(prior, likelihood, ...)      # generic
fuse_property.default(prior, likelihood, family = NULL, bounds = NULL, method = NULL,
                      n_samples = 1000, grid_resolution = 0.01, ...)
```

- `prior`, `likelihood` - Either numeric vectors of raw samples (both
  sides must be vectors), or named lists of family-native parameters
  matching `family` (both sides must be lists). Mixing shapes across
  `prior`/`likelihood` is an error.
- `family` - Required when `prior`/`likelihood` are parameter lists; one
  of `"normal"`, `"beta"`, `"gamma"`. Ignored (and implicitly “general”)
  when `prior`/`likelihood` are raw-sample vectors.
- `bounds` - Unused currently; kept for interface symmetry with
  percentile-triplet-based callers.
- `method` - Optional assertion/override: `"general"` or
  `"closed_form"`. The function errors if this doesn’t match what the
  input shape implies, rather than silently overriding the shape-implied
  route.
- `n_samples`, `grid_resolution` - Passed through to
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
  for the general route.

**Returns**: For the general route, a numeric vector of posterior
samples
([`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)’s
native output). For the closed-form route, the family-native posterior
parameter list
([`fuse_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fuse_distribution.md)’s
native output). These two return shapes are deliberately NOT unified
into a fake-common contract - documented explicitly in the source, since
the caller already knows which shape it passed in and therefore which
shape it gets back.

**Algorithm/behavior**: Determines `prior_is_vector`/`lik_is_vector` via
`is.atomic(x) && is.numeric(x)` for each side, and errors immediately if
they disagree (mixed shapes). `resolved_method` is set to `"general"` if
both sides are vectors, else `"closed_form"`. If the caller supplied
`method` and it doesn’t
[`identical()`](https://rdrr.io/r/base/identical.html)-match
`resolved_method`, the function errors with a message naming both the
requested and shape-implied methods, rather than silently picking one.
For the general route, it forwards straight to
`update_prior(prior, likelihood, grid_resolution = grid_resolution, n = n_samples)`.
For the closed-form route, it requires `family` to be non-`NULL`
(erroring otherwise) and forwards to
`fuse_distribution(prior, likelihood, family = family)`.

#### 15. `new_percentile_rasters()` and `fuse_property.percentile_rasters()` - Raster Method of `fuse_property()`

**Purpose**: A plain, unclassed
[`list()`](https://rdrr.io/r/base/list.html) of percentile-value
`SpatRaster`s cannot be told apart from a closed-form parameter list, so
`new_percentile_rasters(x)` tags such a list with class
`c("percentile_rasters", class(x))` (it does `stopifnot(is.list(x))`).
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
on a tagged `prior` calls
[`fuse_property.percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md).

**Parameters**:

``` r

new_percentile_rasters(x)
fuse_property.percentile_rasters(prior, likelihood, prior_probs, lik_probs,
                                 property_config, threshold_cells = 80000, ...)
```

- `prior`, `likelihood` - Tagged lists of percentile-value
  `SpatRaster`s; `prior_probs`, `lik_probs` - the percentile levels for
  each.
- `property_config` - A property configuration list selecting the family
  (`dist`, `bounds`, …); `threshold_cells`, `...` - passed on.

**Returns**: The list returned by the internal
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
(`posterior`, `route`, `route_detail`, `n_fallback_cells`, `dist`,
`dist_source`, `skew_proxy`).

**Algorithm/behavior**: A thin forwarder:
`fuse_property_adaptive(unclass(prior), prior_probs, unclass(likelihood), lik_probs, property_config, threshold_cells = threshold_cells, ...)`.
See `docs/09_multi_source_raster_fusion_pipeline.md` for the raster
pipeline.

## Internal Connections

    fuse_property(prior, likelihood, ...)                      [S3 generic, dispatch on class(prior)]
    │
    ├── fuse_property.default(prior, likelihood, family, bounds, method, n_samples, grid_resolution)
    │   │
    │   ├── shape check: is.atomic(prior) && is.numeric(prior)  (and same for likelihood)
    │   │
    │   ├── [prior/likelihood are raw-sample vectors] -> resolved_method = "general"
    │   │   └── update_prior(prior, likelihood, grid_resolution = grid_resolution, n = n_samples)
    │   │       ├── stats::density() x2 (prior_distribution, likelihood_distribution)
    │   │       ├── stats::approxfun() x2 -> interpolate onto shared value_grid
    │   │       └── sample(value_grid, prob = posterior_prob, replace = TRUE)
    │   │
    │   └── [prior/likelihood are named parameter lists] -> resolved_method = "closed_form"
    │       └── fuse_distribution(prior_params, lik_params, family)
    │           ├── family == "normal" -> fuse_normal_normal(prior_mu, prior_sigma, lik_mu, lik_sigma)
    │           ├── family == "beta"   -> fuse_beta(prior_alpha, prior_beta, lik_alpha, lik_beta)
    │           │                          [infeasible fallback, caller-side: convert_beta_to_moments() ->
    │           │                           fuse_normal_normal() -> convert_moments_to_beta()]
    │           └── family == "gamma"  -> fuse_gamma(prior_shape, prior_rate, lik_shape, lik_rate)
    │                                       [infeasible fallback, caller-side: convert_gamma_to_moments() ->
    │                                        fuse_normal_normal() -> convert_moments_to_gamma()]
    │
    └── fuse_property.percentile_rasters(...)  [class tagged by new_percentile_rasters()]
        └── fuse_property_adaptive(...)        [raster pipeline, docs/09]

    Separately (not reachable through fuse_property()/fuse_distribution()):

    fuse_texture_group_from_triplets(prior_triplets, lik_triplets, z_prior, z_lik, n_mc, n_samples, total)
    ├── core-distributions.R::estimate_ilr_moments_mc()   [once for prior_triplets]
    ├── core-distributions.R::estimate_ilr_moments_mc()   [once for lik_triplets]
    ├── fuse_bivariate_normal(prior_moments$mu, prior_moments$Sigma,
    │                         lik_moments$mu, lik_moments$Sigma)
    └── core-distributions.R::sample_ilr_posterior(fused$mu, fused$Sigma, n_samples, total)

    convert_normal_to_lognormal() / convert_lognormal_to_normal()
      - a caller fuses a strictly-positive, right-skewed (Lognormal) property in log-space by
        wrapping its own fuse_normal_normal() call with these. Used this way by the internal
        fuse_lognormal_adaptive() (raster pipeline) and, for the likelihood side,
        by core-montecarlo.R::fuse_one_property_prior().

Note that the infeasible-cell fallback routes for
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)/[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md)
are not wired into
[`fuse_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fuse_distribution.md)/[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md) -
a scalar caller hitting an infeasible cell (`feasible == FALSE`) must
invoke the `convert_*_to_moments()` -\>
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
-\> `convert_moments_to_*()` chain itself. The raster route
([`fuse_closed_form()`](https://jjmaynard.github.io/soilSIM/reference/fuse_closed_form.md))
and `core-montecarlo.R::fuse_one_property_prior()` (beta) both apply it
automatically.

## Dependencies

### External packages

    soilSIM (scalar section of core-fusion.R)
    ├── stats::density()    - kernel density estimation (bw = "nrd0"), used by update_prior()
    ├── stats::approxfun()  - linear interpolation of KDE output onto the shared value grid
    ├── stats::quantile()   - winsorize_probs clipping in update_prior()
    ├── base::sample()      - posterior resampling in update_prior()
    ├── base::solve()       - covariance <-> precision matrix inversion in fuse_bivariate_normal()
    └── base::switch()/match.arg() - family dispatch in fuse_distribution()

### soilSIM dependencies

    core-fusion.R (scalar section)
    └── core-distributions.R
        ├── estimate_ilr_moments_mc()  - used by fuse_texture_group_from_triplets()
        └── sample_ilr_posterior()     - used by fuse_texture_group_from_triplets()

### Integration status

The scalar functions are pure math with no dependence on any data
source, and are used in three places:

- **Tabular Monte Carlo pipeline** (`core-montecarlo.R`):
  [`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)
  and its helper
  [`fuse_one_property_prior()`](https://jjmaynard.github.io/soilSIM/reference/fuse_one_property_prior.md)
  are the sole bridge. For each horizon they replace the SSURGO-derived
  prior with a fused posterior: raw-sample observed data goes through
  [`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
  (the
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
  route; the posterior is stored as an empirical `linear_cdf`);
  family-native parameter lists use
  [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
  (normal),
  [`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md) +
  [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
  (lognormal, log space), or
  [`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)
  with the
  [`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md)/[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md)
  fallback (beta); the texture group is fused per horizon with
  [`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md).
  `tests/testthat/test-core-fusion.R` pins this boundary: these are the
  only `core-montecarlo.R` functions that call into the scalar
  primitives, and the primitives never call back into
  `core-montecarlo.R`.
- **Raster fusion pipeline** (same file,
  `docs/09_multi_source_raster_fusion_pipeline.md`): applies
  [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
  [`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
  [`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md),
  the `convert_*()` helpers and
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
  cell by cell
  ([`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
  [`fuse_lognormal_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_lognormal_adaptive.md),
  [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)),
  routing between the closed-form and general tiers by AOI cell count.
- **Direct use** by callers with their own prior/likelihood (see Usage
  Example).

## Data Flow In/Out

**In**: A prior belief about a property (expressed either as
distributional parameters - `mu`/`sigma` for Normal, `alpha`/`beta` for
Beta, `shape`/`rate` for Gamma, or a full clay/sand/silt low/rep/high
triplet - or as a raw numeric vector of prior samples), plus
observed/likelihood data in the matching shape (parameters of the same
family, or a raw numeric vector of observed samples).

**Out**: A fused posterior belief in the shape implied by the input
route - a posterior parameter list (`mu`/`sigma`,
`alpha`/`beta`/`feasible`, or `shape`/`rate`/`feasible`) for the
closed-form tiers; a numeric vector of posterior samples (or, with
`posterior_probs`, a list with grid-exact `mean`/`var`/`percentiles`)
for the general grid-KDE tier; or, for texture, an `n_samples x 3`
matrix of posterior clay/sand/silt composition samples (guaranteed
sum-to-100) plus the fused ILR-space `mu`/`Sigma`.

## Known Limitations

- **[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)/[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md)
  feasibility constraints**: the closed-form Beta-Beta and Gamma-Gamma
  fusion is only valid when the fused shape parameters stay positive
  (`prior_alpha + lik_alpha > 1` and `prior_beta + lik_beta > 1` for
  Beta; `prior_shape + lik_shape > 1` for Gamma). Both functions return
  a `feasible` flag rather than erroring, but applying the moment-based
  fallback (`convert_*_to_moments()` -\>
  [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
  -\> `convert_moments_to_*()`) on infeasible cells is left to a scalar
  caller - it is not automatic in
  [`fuse_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fuse_distribution.md)/[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md).
- **[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
  requires raw samples, not parameters**, and is considerably more
  expensive than the closed-form tiers (density estimation plus grid
  evaluation on both sides, for every call) - it is the fully general
  fallback, not the default route. Percentile names from
  `posterior_probs` use `round(p * 100)`, so probabilities that round to
  the same whole percent share a name.
- **Skewed prior + weak likelihood, raw draws vs. percentile
  reconstruction**: reconstructing a skewed distribution from only 5
  percentile knots
  ([`sim_linear_cdf_batch()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf_batch.md))
  is an inherent information-loss approximation; the raster pipeline’s
  raw-draws route can therefore land measurably differently from the
  percentile route in that case. This is not a bandwidth issue in
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md).
- **[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)’s
  two default-method return shapes are not unified**: the general route
  returns a sample vector while the closed-form route returns a
  parameter list - callers must already know (from the shape of what
  they passed in) which shape they’ll get back.
- **[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)’s
  `clay`/`sand`/`silt` keys are positional-role placeholders**, matching
  [`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)’s
  `low_clay`/`low_sand`/`low_silt` parameter-position convention (the
  ILR sequential binary partition), not an identity requirement -
  callers must build the triplets in whatever order their own
  composition-group configuration specifies.
- **Independent per-fraction texture fusion is measurably wrong**:
  fusing clay/sand/silt as three separate, independent
  [`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)
  calls breaks sum-to-100 by up to 10.5 percentage points on realistic
  synthetic data - this is the motivating reason
  [`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)
  fuses jointly in ILR space instead.

## Map of the raster-native functions in `core-fusion.R`

The rest of `R/core-fusion.R` is the raster fusion pipeline, documented
in `docs/09_multi_source_raster_fusion_pipeline.md`. Exported (in the
`raster-fusion` family):
[`fit_gamma_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_gamma_mom_raster.md),
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md),
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
[`resolve_property_dist()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_dist.md),
[`remarginalize_ensemble_to_posterior()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_ensemble_to_posterior.md),
[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md).
Internal (`soilSIM:::`): the orchestrators
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md),
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
(with
[`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md),
[`stage1_fuse_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_prior_likelihood.md),
[`stage1_fuse_texture_group_from_fetched()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_texture_group_from_fetched.md),
[`align_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/align_prior_likelihood.md),
[`resolve_want_raw_draws()`](https://jjmaynard.github.io/soilSIM/reference/resolve_want_raw_draws.md));
the routes
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
[`fuse_closed_form()`](https://jjmaynard.github.io/soilSIM/reference/fuse_closed_form.md),
[`fuse_general_kde()`](https://jjmaynard.github.io/soilSIM/reference/fuse_general_kde.md),
[`fuse_lognormal_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_lognormal_adaptive.md),
[`fuse_metalog_adapter()`](https://jjmaynard.github.io/soilSIM/reference/fuse_metalog_adapter.md),
[`metalog_moments_raster()`](https://jjmaynard.github.io/soilSIM/reference/metalog_moments_raster.md);
the texture group
[`group_members()`](https://jjmaynard.github.io/soilSIM/reference/group_members.md),
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md),
[`fuse_texture_group_batch()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_batch.md)/[`fuse_texture_group_batch_core()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_batch.md),
[`texture_group_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/texture_group_percentiles_raster.md);
the plumbing
[`percentile_index()`](https://jjmaynard.github.io/soilSIM/reference/percentile_index.md),
[`percentile_interior()`](https://jjmaynard.github.io/soilSIM/reference/percentile_interior.md),
[`qnorm_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/qnorm_percentiles_raster.md),
[`closed_form_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/closed_form_percentiles_raster.md),
[`mukey_draws_closed_form_fit_raster()`](https://jjmaynard.github.io/soilSIM/reference/mukey_draws_closed_form_fit_raster.md),
[`mukey_draws_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/mukey_draws_percentiles_raster.md);
the per-pixel bridge helpers
[`posterior_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/posterior_percentile_probs.md),
[`zonal_distribution_from_posterior()`](https://jjmaynard.github.io/soilSIM/reference/zonal_distribution_from_posterior.md),
[`invert_posterior_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/invert_posterior_cdf_raster.md),
[`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md),
`.awc_block()`; and the constants
`FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION` (`0.1`, the grid step the
per-cell KDE route requests instead of
[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)’s
own `0.01`), `FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS`
(`c(0.01, 0.99)`) and `FUSE_POSTERIOR_DEFAULT_PROBS`
(`c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)`, the default
posterior percentile set; layers are named `"P1"`, `"P5"`, …, `"P99"`).

## Usage Example

``` r

library(soilSIM)

# --- Tier 1: exact closed-form Normal-Normal fusion ---
# Prior belief about mean pH from an SSURGO-derived estimate:
prior_ph <- list(mu = 6.2, sigma = 0.4)
# Likelihood: field-measured pH at a set of sample points:
field_ph <- list(mu = 6.5, sigma = 0.2)

posterior_ph <- fuse_normal_normal(
  prior_mu = prior_ph$mu, prior_sigma = prior_ph$sigma,
  lik_mu = field_ph$mu, lik_sigma = field_ph$sigma
)
# posterior_ph$sigma <= min(prior_ph$sigma, field_ph$sigma), by construction
posterior_ph

# --- Tier 3: fully general grid-KDE fusion, given raw samples on both sides ---
set.seed(42)
prior_samples <- rnorm(500, mean = 6.2, sd = 0.4)      # SSURGO-derived prior draws
field_samples <- rnorm(30, mean = 6.5, sd = 0.2)       # observed field measurements

posterior_samples <- update_prior(
  prior_distribution = prior_samples,
  likelihood_distribution = field_samples,
  grid_resolution = 0.01,
  n = 1000
)
mean(posterior_samples)
sd(posterior_samples)

# Same update, but ask for grid-exact moments and percentiles (no resampling noise)
post <- update_prior(prior_samples, field_samples, posterior_probs = c(0.05, 0.5, 0.95))
post$mean; post$var
post$percentiles   # named "P5", "P50", "P95"
```
