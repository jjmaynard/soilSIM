# Distribution Fitting & Correlation Matrices

## Overview

This functional group is soilSIM’s generic, **data-source-agnostic
statistical core**. Nothing in `R/core-distributions.R` or
`R/core-correlations.R` knows or cares whether a low/representative/high
(or arbitrary-count) percentile triplet came from SSURGO, SOLUS, a KSSL
lab table, or a fused/Bayesian-updated posterior - these files take
plain numeric percentile values and physical bounds as input and hand
back fitted-distribution objects, quantile functions, ILR-transformed
compositional coordinates, and repaired positive-definite correlation
matrices. Because of that neutrality, this group is consumed directly by
every downstream simulation/fusion function in the package
(`core-montecarlo.R`, `core-fusion.R`, `core-simulation.R`, `core-gp.R`,
`statistics.R`, `diagnostics-checks.R`, and the SSURGO adapters)
regardless of where the percentile data originated. It is the single
place where the package’s core probability-distribution math and
compositional-data math live, so it is implemented once (its Beta,
metalog, and ILR results agree with the `fitdistrplus`, `rmetalog`, and
`compositions` reference implementations to the tolerances quoted below)
and reused everywhere rather than re-derived per data source.

**Export status.** Exported:
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md),
[`quantile_normal()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md),
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md),
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md),
[`quantile_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf.md),
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md),
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md),
[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md),
[`resolve_property_family()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_family.md),
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md),
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md),
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md),
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md),
[`compare_percentile_methods()`](https://jjmaynard.github.io/soilSIM/reference/compare_percentile_methods.md),
and
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
(17 functions;
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
and
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md)
are exported from `core-montecarlo.R` and covered in the Monte Carlo
doc). Every other function described below is internal
(`@keywords internal`; call it with `soilSIM:::` from outside the
package). A “fit” object throughout is a plain list;
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
returns `list(family=, fit=, valid=)` and the fit shape depends on the
family: `triangular` `min/mode/max`; `uniform` `min/max`; `normal`
`mean/sd`; `lognormal` `mean/sd` on the log scale; `beta`
`shape1/shape2/lower/upper`; `metalog`
`a/term/bounds/boundedness/infeasible/fallback_probs/fallback_values`;
`linear_cdf` `probs/values`.

## Core Functions

### A. Percentile-Triplet Distribution Fitting (`core-distributions.R`, section 1)

#### 1. **`fit_normal_triplet()` / `quantile_normal()`** - Exact closed-form Normal fit

**Purpose**: Fit/evaluate a Normal distribution from a low/median/high
percentile triplet. **Signatures**:

``` r

fit_normal_triplet(p_lo_val, p50_val, p_hi_val, p_lo, p_hi)
quantile_normal(fit, q)
```

**Parameters**: `p_lo_val`/`p50_val`/`p_hi_val` - values at
probabilities `p_lo`/0.5/`p_hi`; `p_lo`/`p_hi` - the probabilities those
low/high values represent (e.g. 0.05/0.95); `fit` - a
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md)
result; `q` - vector of probabilities to evaluate the quantile function
at. **Returns**:
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md)
returns `list(mean=, sd=)`;
[`quantile_normal()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md)
returns a numeric vector. **Algorithm**: `mean` is simply the median
value; `sd` is solved exactly from the two-point spread
`(p_hi_val - p_lo_val) / (qnorm(p_hi) - qnorm(p_lo))` - a direct
algebraic consequence of the Normal’s linear quantile function,
requiring no iteration.

#### 2. **Beta fitting: `fit_beta_mom()` / `fit_beta_mle_newton()` / `fit_beta_mle_newton_vec()` / `quantile_beta()`**

**Purpose**: Fit a Beta(`shape1`, `shape2`) distribution to percentile
values rescaled onto `[0,1]` from physical `bounds`. **Signatures**:

``` r

fit_beta_mom(mean, var)
fit_beta_mle_newton(values, bounds, n_iter = 15, eps = 1e-6)
fit_beta_mle_newton_vec(value_matrix, bounds, n_iter = 15, eps = 1e-6)
quantile_beta(fit, q)
```

**Parameters**: `mean`/`var` - mean and variance on `[0,1]`; `values` -
numeric vector of `k` percentile values in raw units (one horizon);
`value_matrix` - one row per horizon, one column per percentile (e.g. 3
columns for an l/r/h triplet), for the vectorized variant; `bounds` -
`c(lower, upper)` physical bounds used to rescale; `n_iter` - fixed
Newton-Raphson iteration count (no convergence check, always runs
exactly `n_iter` steps); `eps` - clamp distance from the exact 0/1
rescaled boundary (avoids `-Inf` in the log-likelihood score when a
percentile lands exactly on a bound); `fit`/`q` for
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md) -
a fit with `shape1`/`shape2`, and probabilities to evaluate.
**Returns**:
[`fit_beta_mom()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom.md)
and
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md)
return `list(shape1=, shape2=)`;
[`fit_beta_mle_newton_vec()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_vec.md)
returns a data frame with columns `shape1`/`shape2` (one row per
horizon);
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md)
returns a numeric vector via
[`qbeta()`](https://rdrr.io/r/stats/Beta.html). **Export status**:
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md)
and
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md)
are exported;
[`fit_beta_mom()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom.md)
and
[`fit_beta_mle_newton_vec()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_vec.md)
are internal. **Algorithm**:
[`fit_beta_mom()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom.md)
is the closed-form method-of-moments solution, used only as the
Newton-Raphson seed.
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md)
rescales `values` into `(eps, 1-eps)`, seeds shape parameters from
[`fit_beta_mom()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom.md)
(floored at 0.1), then runs a fixed `n_iter`-step vectorized
Newton-Raphson on the Beta MLE score/Hessian (closed-form in
[`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html),
standard Beta MLE theory), floor-clamping each updated shape at 0.01.
[`fit_beta_mle_newton_vec()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_vec.md)
is the identical update applied row-wise across `value_matrix` in one
pass
([`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html)
are already vectorized), a one-call fit for every horizon of a property
(nothing in the package calls it yet; the engine fits per horizon
through
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md),
and the `terra`-native twin lives in `core-distributions-raster.R`).
Both agree with
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
to ~1e-3-1e-5 after 15 iterations. Because the triplet values are
treated as a sample, the fit is a maximum-likelihood approximation: for
l/r/h = 15/25/40 on `[0, 100]` the fitted quantiles at 0.05/0.5/0.95 are
about 11.7/25.8/44.6, not 15/25/40.

#### 3. **`quantile_linear_cdf()`** - Piecewise-linear inverse-CDF

**Signature**: `quantile_linear_cdf(probs, values, q)` **Parameters**:
`probs`/`values` - matching, sorted percentile probabilities/values;
`q` - probabilities to evaluate at. **Returns**: Numeric vector, exact
at the supplied knots. **Algorithm**: Sorts `probs`/`values` together,
then builds and evaluates
`approxfun(..., method = "linear", rule = 2)` - tails are clamped to the
min/max value (`rule = 2`) rather than extrapolated.

#### 4. **`quantile_triangular()` / `tri_dist()`** - Triangular distribution

**Signatures**:

``` r

quantile_triangular(fit, q)
tri_dist(n = 1, a = 0, b = 1, c = (a + b) / 2)
```

**Parameters**: `fit` - `list(min=, mode=, max=)`; `q` - probabilities;
`n` - sample count (or a vector whose length is used); `a`/`b`/`c` -
min/max/mode. **Returns**:
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md) -
numeric vector (falls back to a constant-`mode` vector when `max <= min`
or non-finite);
[`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md) -
numeric vector of length `n`, or all-`NaN` for a degenerate/invalid
triangle. **Algorithm**:
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md)
is the standard closed-form triangular inverse-CDF split at the mode
fraction `fc = (mode-min)/(max-min)`.
[`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md)
is a separately-maintained random-draw implementation kept distinct from
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md)
specifically to preserve its own edge-case contract: it errors on
invalid `n` but returns `NaN` (not an error) when `a > c`, `b < c`, or
any parameter is infinite/`NA`. Used by `R/core-simulation.R`’s
profile-depth simulators and its component-composition simulator. For a
triplet fit `min`/`max` are the 0th/100th percentiles, so
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md)
at 0.05/0.95 does not return the low/high values (15/25/40 gives
18.5/26.3/35.7 at 0.05/0.5/0.95).
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md)
is exported;
[`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md)
is internal.

#### 5. **Metalog fitting: `fit_metalog_linear()` / `quantile_metalog_linear()` / `check_metalog_feasible()` / `quantile_metalog_linear_fallback()`**

**Purpose**: A dependency-free (no `rmetalog`) closed-form metalog
distribution fitter, used when the number of interior percentiles equals
the number of desired metalog terms. **Signatures**:

``` r

fit_metalog_linear(interior_values, interior_probs, bounds = NULL, boundedness = "u")
quantile_metalog_linear(fit, q)
check_metalog_feasible(fit, y_grid = seq(0.02, 0.98, by = 0.02))
quantile_metalog_linear_fallback(fit, infeasible, full_probs, full_values, q)
```

**Parameters**: `interior_values`/`interior_probs` - percentile
values/probabilities strictly interior to (0,1); `bounds` -
`c(lower, upper)`, required unless `boundedness = "u"`; `boundedness` -
one of `"u"` (unbounded), `"sl"` (semi-bounded below), `"su"`
(semi-bounded above), `"b"` (bounded); `fit` - output of
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md);
`q` - probabilities to evaluate; `y_grid` - probability grid used to
probe monotonicity; `infeasible` - a
[`check_metalog_feasible()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasible.md)
result for the same `fit`; `full_probs`/`full_values` - the FULL
percentile set (including p=0/p=1 if available) used for the fallback.
**Returns**:
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)
returns `list(a=, term=, bounds=, boundedness=)`;
[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md)
and
[`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md)
return numeric vectors;
[`check_metalog_feasible()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasible.md)
returns `TRUE` if infeasible (non-monotonic quantile function), else
`FALSE`. **Algorithm**: When the interior-percentile count equals the
metalog term count, the fit is an exactly-determined linear system:
build the metalog basis matrix `Y` (internal
[`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md))
at `interior_probs`, transform `interior_values` to unconstrained
z-space per `boundedness` (internal
[`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md)),
and solve `a <- solve(Y, z)` directly - not an optimization. The
coefficients agree with `rmetalog::metalog()` to ~1e-12, and the fitted
quantile function passes exactly through every supplied percentile.
[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md)
evaluates the basis matrix at `q`, multiplies by the coefficient vector,
and maps back from z-space
([`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md)).
[`check_metalog_feasible()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasible.md)
probes the quantile function across `y_grid` and flags non-monotonicity
(equivalent to the implied density going negative) - a cheap probe, not
a proof.
[`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md)
is the safety net
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)/[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
rely on: if `infeasible` is `TRUE`, it evaluates
[`quantile_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf.md)
on the full percentile set instead of the (invalid) metalog fit.
**Export status**:
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)
and
[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md)
are exported;
[`check_metalog_feasible()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasible.md)
and
[`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md)
are internal. **Internal-only helpers**:
[`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md),
[`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md),
[`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md)
(all `@keywords internal`; also reused by `core-distributions-raster.R`)
implement the basis-function construction and boundedness transforms and
are not meant to be called directly.

#### 6. **`resolve_property_family()`** - Auto family resolution from skew

**Signature**:
`resolve_property_family(l, r, h, bounds = NULL, skew_threshold = 0.15)`
**Parameters**: `l`/`r`/`h` - low/representative/high values; `bounds` -
optional `c(lower, upper)`; when supplied, always resolves to `"beta"`;
`skew_threshold` - absolute skew-proxy threshold below which `"normal"`
is chosen over `"lognormal"`. **Returns**: `list(family=, skew_proxy=)`.
**Algorithm**: Computes a skew proxy `((h-r) - (r-l)) / (h-l)`
(asymmetry of the high-side vs. low-side spread around the
representative value). If `bounds` is supplied, always resolves to
`"beta"`; otherwise `"normal"` if the skew proxy is finite and within
`skew_threshold` of zero, else `"lognormal"`. Deliberately never
resolves to `"metalog"` - that stays an explicit, opted-in config
choice.

#### 7. **`fit_percentile_triplet()`** - MASTER percentile-triplet dispatcher

**Purpose**: The single entry point `core-montecarlo.R`’s
[`extract_property_parameters()`](https://jjmaynard.github.io/soilSIM/reference/extract_property_parameters.md)
calls to turn a SSURGO-style `_l/_r/_h` triplet into a
family-appropriate fit. **Signature**:

``` r

fit_percentile_triplet(l, r, h, family,
                        lh_probs = c(0.05, 0.95),
                        bounds = NULL,
                        boundedness = if (is.null(bounds)) "u" else "b")
```

**Parameters**: `l`/`r`/`h` - low/representative/high values; `family` -
one of `"triangular"`, `"uniform"`, `"normal"`, `"lognormal"`, `"beta"`,
`"metalog"`, `"linear_cdf"`, `"auto"`; `lh_probs` - length-2 vector
giving the probabilities `l`/`h` are assumed to represent (SSURGO
low/high are professional-judgment bounds, not confirmed exact
percentiles - this makes that assumption explicit and overridable);
`bounds` - optional `c(lower, upper)` physical bounds, required for
`"beta"` and for `"metalog"` when `boundedness != "u"`; `boundedness` -
metalog boundedness, defaults to `"u"` when `bounds` is `NULL` else
`"b"`. **Returns**: `list(family=, fit=, valid=)`; `valid = FALSE` when
any of `l`/`r`/`h` is non-finite (fit is `NULL` in that case).
**Algorithm**: First guards two degenerate cases: non-finite inputs
return `valid = FALSE`; a zero-width interval (`h == l`, checked with
[`all.equal()`](https://rdrr.io/r/base/all.equal.html)) always returns a
triangular fit collapsed to `min=mode=max=r` regardless of the requested
family (every parametric family divides by zero on a zero-width
interval, so “always draw `r`” is the only honest representation). If
`family == "auto"`, calls
[`resolve_property_family()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_family.md),
additionally downgrading `"lognormal"` to `"normal"` when any value is
non-positive. Then dispatches via `switch(family, ...)` to the
corresponding fitter: `triangular`/`uniform` build their fit lists
directly from `l`/`r`/`h`; `normal` calls
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md);
`lognormal` calls
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md)
on logged values, falling back to plain `"normal"` if any value is
non-positive; `beta` requires `bounds` (errors otherwise) and calls
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md);
`metalog` calls
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)
and immediately attaches `infeasible` (via
[`check_metalog_feasible()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasible.md))
plus the full `fallback_probs`/`fallback_values` needed by
[`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md);
`linear_cdf` stores the raw `probs`/`values`; any other family string
errors. The result is not “exact at l/r/h” for every family:
`linear_cdf` and `metalog` pass through the triplet, while `normal`
(mean = median, sd from the spread), `beta` (MLE), and `triangular` (l/h
as min/max) generally do not. A degenerate `(0, 0, 0)` rock-fragment
triplet, like any `l == h` triplet, becomes the constant-`r` triangular
fit.

#### 8. **`quantile_from_fit()`** - MASTER quantile dispatcher

**Purpose**: A thin dispatcher from `family` to the matching
`quantile_*()` function. **Signature**:
`quantile_from_fit(u, family, fit)` **Parameters**: `u` - vector of
probabilities (e.g. correlated uniform draws from a Cholesky-copula
step); `family` - one of
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)’s
resolved families; `fit` - the `fit` element of
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)’s
return value. **Returns**: Numeric vector, same length as `u`;
`NA_real_` for every element (not a silent wrong value or an error) when
`fit` is `NULL`/invalid, or when `family` is unrecognized.
**Algorithm**: A `switch(family, ...)` that routes to
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md),
[`qunif()`](https://rdrr.io/r/stats/Uniform.html),
[`quantile_normal()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md),
`exp(quantile_normal(...))` (lognormal),
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md)
rescaled by `bounds`,
[`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md),
or
[`quantile_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf.md)
as appropriate.

#### 9. **`validate_fit_parameters()`** - Fit sanity checks

**Purpose**: Checks that a fitted distribution’s parameters are
structurally complete and in range for its family. **Signature**:
`validate_fit_parameters(family, fit)` **Returns**:
`list(valid=, message=)`. **Algorithm**: `family`-specific
structural/numeric checks: `triangular`/`uniform` require finite
`min <= max` and (if present) `mode` inside `[min, max]`;
`normal`/`lognormal` require finite `mean`/`sd` with `sd >= 0`; `beta`
requires positive finite `shape1`/`shape2` and `lower < upper`;
`metalog` checks only structural completeness (`a`, `term`, `bounds`,
`boundedness`, `infeasible`, `fallback_probs`, `fallback_values` all
present) - deliberately NOT gated on `!fit$infeasible`, since an
infeasible metalog fit still produces correct output via the automatic
`linear_cdf` fallback, so flagging it invalid would cause callers to
discard a usable fit in favor of a cruder guess; `linear_cdf` requires
\>= 2 matching `probs`/`values`.

### B. ILR (Isometric Log-Ratio) Compositional Transforms (`core-distributions.R`, section 2)

These formulas match `compositions::ilr()` exactly and round-trip to
~1e-14. The balance hierarchy (position 1 vs. {2,3}, then 2 vs. 3) is
fixed by these formulas; the `clay`/`sand`/`silt` parameter and output
names are **positional-role placeholders** (position 1/2/3 of the
sequential binary partition), not an identity requirement - callers (via
`core-montecarlo.R`’s `composition_groups$texture$members`) determine
which real property occupies which position.

#### 10. **`ilr_forward()` / `ilr_inverse()`** - Forward/inverse ILR transform

**Signatures**:

``` r

ilr_forward(clay, sand, silt)
ilr_inverse(z1, z2, total = 100)
```

**Parameters**: `clay`/`sand`/`silt` - numeric vectors, same units
(e.g. percent), same length, positions 1/2/3 of the partition;
`z1`/`z2` - numeric vectors of ILR coordinates; `total` - the
composition’s target sum (default 100). **Returns**:
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
returns a 2-column matrix (`z1`, `z2`);
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
returns a 3-column matrix (`clay`, `sand`, `silt`) summing to `total`
for every row. **Export status**:
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
and
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
are exported;
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md),
[`sample_ilr_posterior()`](https://jjmaynard.github.io/soilSIM/reference/sample_ilr_posterior.md),
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md),
and
[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)
are internal. **Algorithm**:
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
computes `z1 = sqrt(2/3) * log(clay / sqrt(sand*silt))` and
`z2 = sqrt(1/2) * log(sand/silt)` - the standard
sequential-binary-partition ILR coordinates.
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
reconstructs the CLR (centered log-ratio) coordinates from `z1`/`z2`,
exponentiates, and closes (renormalizes) to `total`, guaranteeing every
output row sums exactly to `total` and stays within `[0, total]` by
construction (softmax-like normalization can never produce a negative or
out-of-range share).

#### 11. **`estimate_ilr_moments_mc()`** - ILR-space mean/covariance via Monte Carlo

**Signature**:

``` r

estimate_ilr_moments_mc(low_clay, rep_clay, high_clay,
                         low_sand, rep_sand, high_sand,
                         low_silt, rep_silt, high_silt,
                         z, n_mc = 2000)
```

**Parameters**: `low_*`/`rep_*`/`high_*` - low/representative/high
values for each of the three fractions; `z` - standard-normal quantile
matching the low/high interval (e.g. `qnorm(0.95)` for a
5th/95th-percentile low/high); `n_mc` - Monte Carlo sample size.
**Returns**: `list(mu = c(z1, z2), Sigma = 2x2 matrix)`. **Algorithm**:
Derives each fraction’s marginal SD from its low/high spread and `z`,
draws `n_mc` independent Normal samples per fraction (clamped `> 0.01`
to avoid non-positive shares), CLOSES each draw (renormalizes the 3
draws to sum to 100 - the standard compositional-data closure operation,
which is what induces the correct negative cross-fraction correlation,
not an assumption), ILR-transforms the closed draws via
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
and takes the empirical mean/covariance of the resulting `z1`/`z2`
samples. Monte Carlo is used instead of a closed-form delta-method
approximation because the delta method underestimates the true
covariance by 5-10x once per-fraction CV exceeds ~30% (common near
boundary fractions).

#### 12. **`sample_ilr_posterior()`** - Draw compositional samples from a fitted ILR (mu, Sigma)

**Signature**: `sample_ilr_posterior(mu, Sigma, n = 1000, total = 100)`
**Parameters**: `mu` - length-2 mean vector; `Sigma` - 2x2 covariance
matrix; `n` - number of samples; `total` - composition target sum.
**Returns**: An `n x 3` matrix (`clay`, `sand`, `silt`). **Algorithm**:
Cholesky-factors `Sigma`, draws `n` standard bivariate Normal vectors,
transforms them by the Cholesky factor and shifts by `mu`, then maps
every draw back to composition space via
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md) -
guaranteed to sum to `total` and stay in `[0, total]` for every draw by
construction. Both this function and
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)
draw from the global RNG and have no seed argument.
[`sample_ilr_posterior()`](https://jjmaynard.github.io/soilSIM/reference/sample_ilr_posterior.md)
is used by
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)
in `core-fusion.R`, not by the Monte Carlo engine.

#### 13. **Composition-group orchestration: `resolve_composition_groups()` / `restore_composition_properties()`** (`core-distributions.R`, section 4)

**Purpose**: Let `core-montecarlo.R`’s generic Cholesky-copula
simulation engine treat a 3-part composition (e.g. sand/silt/clay) as
two ordinary simulated pseudo-properties (`ilr1`/`ilr2`) instead of
needing bespoke compositional logic in the simulation core.
**Signatures**:

``` r

resolve_composition_groups(properties, config)
restore_composition_properties(simulation_results, sim_properties, properties, groups)
```

**Parameters**: `properties` - character vector of requested property
names; `config` - a Monte Carlo config list, reads
`config$monte_carlo$composition_groups` (named list, each entry
`list(members=, pseudo=)`); `simulation_results` - a
`[horizon, property, realization]` array dimnamed over `sim_properties`;
`sim_properties` - the (possibly ILR-substituted) property vector
`simulation_results` is dimnamed over; `groups` - the `groups` element
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)
returned. **Returns**:
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)
returns `list(sim_properties=, groups=)` (`groups` is a named list of
`list(members=, pseudo=, active=)`);
[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)
returns an array dimnamed over the original `properties`. **Algorithm**:
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)
checks, per configured group, whether ALL of its `members` are present
in `properties`; if so it splices in the group’s `pseudo` names
(`ilr1`/`ilr2`) at the position of the first member and marks the group
`active = TRUE`; if only some members are present, the group is left
inactive and a `log_message("WARN", ...)` is emitted (those properties
then simulate independently).
[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)
reverses this: passthrough (non-group) properties are copied straight
through; for each active group,
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
is applied per horizon (vectorized over realizations) and the resulting
`clay`/`sand`/`silt` columns are written into
`group$members[1]`/`[2]`/`[3]` **by position**, not by name matching -
the `members` declaration is what fixes which real property occupies
each ILR position. The composition `total` is fixed at 100. A horizon
whose texture triplet is not fully finite gets no ILR parameters
upstream, so its ILR draws are `NA` and every member (sand/silt/clay) is
`NA` in all realizations, while that horizon’s other properties simulate
normally.

### C. Correlation-Matrix Estimation & Repair (`core-distributions.R`, section 3)

#### 14. **`ensure_positive_definite_matrix()`** - Eigenvalue-floor PD repair

**Signature**:
`ensure_positive_definite_matrix(matrix, min_eigenvalue = 1e-6)`
**Parameters**: `matrix` - a square numeric matrix; `min_eigenvalue` -
the eigenvalue floor. **Returns**: A positive-definite correlation
matrix, same dimensions (and dimnames) as the input; returns the input
unchanged if it isn’t a square matrix. **Algorithm**: Eigendecomposes
`matrix`, floors any eigenvalue below `min_eigenvalue` up to that floor,
reconstructs `eigenvecs %*% diag(eigenvals) %*% t(eigenvecs)`, then
rescales the result back to a unit-diagonal correlation matrix by
dividing by the outer product of its diagonal’s square roots. Explicitly
restores the original `dimnames` after reconstruction (since
`eigen()$vectors` carries none of its own) - without this, callers
indexing the result by property name (`result["propA","propB"]`) would
fail even though the underlying values were correct.

#### 15. **`validate_correlation_matrix()`** - Shape/PD validation

**Signature**: `validate_correlation_matrix(corr_matrix, properties)`
**Parameters**: `corr_matrix` - a candidate correlation matrix;
`properties` - character vector the matrix’s dimensions should match.
**Returns**: `list(valid=, message=)`. **Algorithm**: Sequentially
checks: is it a matrix; is it square; do its dimensions match
`length(properties)`; is the diagonal all 1 (within `1e-10`); is it
positive definite (smallest eigenvalue `> 0`). Returns the first failing
check’s message, or `valid = TRUE`.

#### 16. **`estimate_correlation_matrix_robust()`** - MASTER robust correlation estimator

**Purpose**: Estimate a correlation matrix from real data with grouped
and global fallbacks. **Signature**:

``` r

estimate_correlation_matrix_robust(data, group_var = NULL, min_group_n = 5,
                                    global_fallback = NULL,
                                    group_fallback_matrices = NULL,
                                    global_fallback_method = "global_fallback")
```

**Parameters**: `data` - data frame of numeric property columns (one row
per horizon), optionally with a grouping column named by `group_var`;
`group_var` - optional column name to stratify by (e.g. `"genhz"`);
`min_group_n` - minimum complete-observation count required to trust a
group’s (or the pooled data’s) empirical correlation over the fallback;
`global_fallback` - optional fallback correlation matrix, defaults to
the identity matrix over `data`’s numeric columns;
`group_fallback_matrices` - optional named list of correlation matrices
keyed by `group_var` value, substituted in for a group that fails
`min_group_n` instead of dropping it outright (contributes to the
weighted combination with nominal weight `n_obs = min_group_n`);
`global_fallback_method` - label for the final-tier `method` string when
neither any group nor the pooled fit succeeds (defaults to
`"global_fallback"`; callers supplying a non-identity `global_fallback`,
e.g. a KSSL-derived prior, should override this so `method` honestly
distinguishes “genuinely uninformative” from “a real borrowed prior”).
**Returns**: `list(matrix=, method=, n_obs=)`. `method` is one of
`"empirical_grouped"`, `"kssl_fallback_grouped"`,
`"empirical_grouped_kssl_blended"`, `"empirical_pooled"`, or
`global_fallback_method`’s value. `n_obs` is the per-group weight vector
for the grouped methods, the number of complete rows for
`"empirical_pooled"`, and `0` for the global fallback. Internal
function; its only in-package caller is
[`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md)
in `core-montecarlo.R`, which fixes `min_group_n = 5` (a fit needs
strictly more than 5 complete rows). **Algorithm**: An internal
`repair_and_symmetrize()` closure forces symmetry (`(m + t(m))/2`) and,
if [`chol()`](https://rdrr.io/r/base/chol.html) fails (not PD), repairs
via `Matrix::nearPD(m, corr = TRUE)$mat`. An internal `compute_one()`
closure computes `Hmisc::rcorr(..., type = "pearson")$r` on
complete-observation rows if there are more than `min_group_n` of them,
discarding the result on any `NA`/non-finite value or `rcorr()` failure.
If `group_var` is supplied: for each group, tries `compute_one()`; on
failure, falls back to the matching entry in `group_fallback_matrices`
(repaired/reordered to the data’s columns) if present; groups with
neither are dropped. All surviving groups (empirical and/or substituted)
are combined into one matrix via an `n_obs`-weighted average, repaired
again, and `method` is set to `"empirical_grouped"` (all empirical),
`"kssl_fallback_grouped"` (all substituted), or
`"empirical_grouped_kssl_blended"` (mixed). If no groups qualify (or
`group_var` wasn’t supplied), falls back to `compute_one()` on the
pooled data (`method = "empirical_pooled"`). If that also fails, returns
`global_fallback` with `method = global_fallback_method`.

### D. Arbitrary-Percentile-Count Sampling (`core-distributions.R`)

This part of `core-distributions.R` (documented under the
`percentile_sampling` topic) offers several “simulate a distribution
from summary percentiles” approaches behind one dispatcher, generalizing
the fixed 3-point
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
machinery to an arbitrary number of known percentiles
(e.g. P0/P5/P50/P95/P100, or any other set). `method = "metalog"` is not
offered (it would require the `rmetalog` package, which soilSIM does not
depend on); the dependency-free
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)
covers that need for the fixed-triplet case. Only
[`compare_percentile_methods()`](https://jjmaynard.github.io/soilSIM/reference/compare_percentile_methods.md)
is exported; the rest is internal. All samplers draw from the global
RNG.

#### 17. **`simulate_from_percentiles()`** - MASTER percentile-reconstruction dispatcher

**Signature**:

``` r

simulate_from_percentiles(quantile_df,
                           method = c("linear_cdf", "spline", "kde", "beta", "normal"),
                           percentile_cols = c("P0", "P5", "P50", "P95", "P100"),
                           n = 1000,
                           bounds = NULL,
                           ...)
```

**Parameters**: `quantile_df` - a data frame with at least one row and
percentile-named columns (e.g. `"P0"`, `"P5"`, `"P50"`); `method` - one
of `"linear_cdf"` (default), `"spline"`, `"kde"`, `"beta"`, `"normal"`;
`percentile_cols` - candidate percentile column names to look for; `n` -
number of samples to draw; `bounds` - optional `c(lower, upper)`,
required for `"beta"`, used as padding bounds for `"spline"` if given;
`...` - method-specific extra arguments (e.g. `sample_size` for
`"kde"`), filtered per-method against each target function’s formal
argument names so unrelated extras don’t cause an error. **Returns**: A
numeric vector of `n` simulated values. **Algorithm/methods** (each
implemented by an internal, non-exported helper of the same shape): -
**[`extract_percentile_pairs()`](https://jjmaynard.github.io/soilSIM/reference/extract_percentile_pairs.md)**
(internal): shared front end - parses columns named `"P<num>"`, drops
any that are `NA` or the sentinel `-1`, requires \>= 2 valid columns,
and returns sorted `probs`/`values`. - **`linear_cdf`**
([`sim_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf.md),
internal): piecewise-linear inverse-CDF via `approxfun(..., rule = 2)`,
exact at knots, tails clamped.
`sim_linear_cdf_batch(probs, values_mat, n)` (internal) is the batched
form for many rows that share one `probs` vector: it returns a
`nrow(values_mat) x n` matrix using
[`findInterval()`](https://rdrr.io/r/base/findInterval.html) and one
block of uniform draws, matching
[`sim_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf.md)
statistically (not stream-for-stream);
[`fuse_general_kde()`](https://jjmaynard.github.io/soilSIM/reference/fuse_general_kde.md)
in `core-fusion.R` calls it per raster chunk. - **`spline`**
([`sim_spline()`](https://jjmaynard.github.io/soilSIM/reference/sim_spline.md),
internal): monotonic-spline inverse-CDF
(`splinefun(..., method = "monoH.FC")`) for a smoother reconstruction
that is still exact at the knots; pads the 0/1 endpoints with `bounds`
(or +/-5% of the observed range if `bounds` is `NULL`) only where a
`P0`/`P100` column wasn’t already supplied. - **`kde`**
([`sim_kde()`](https://jjmaynard.github.io/soilSIM/reference/sim_kde.md),
internal; requires `truncnorm`): seeds truncated-normal draws around
each percentile (bandwidth from neighbor spacing) to build a large
pseudo-sample, then estimates its kernel density and resamples from that
density - a smoothed nonparametric reconstruction. - **`beta`**
([`sim_beta()`](https://jjmaynard.github.io/soilSIM/reference/sim_beta.md),
internal; requires `fitdistrplus`; needs `bounds` and \>= 3
percentiles): rescales values into `[0,1]` via `bounds`, fits a Beta via
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html),
draws [`rbeta()`](https://rdrr.io/r/stats/Beta.html) samples, and
rescales back. - **`normal`**
([`sim_normal()`](https://jjmaynard.github.io/soilSIM/reference/sim_normal.md),
internal; needs \>= 3 percentiles including P50): uses P50 as the mean
and estimates SD from the widest available non-0/1 percentile pair
(generalizing a hardcoded P5/P95 assumption to whatever percentiles are
actually present).

#### 18. **`generate_inverse_cdf_distribution()`** - linear_cdf wrapper

**Signature**:
`generate_inverse_cdf_distribution(quantile_df, percentile_cols = c("P0","P5","P50","P95","P100"), n = 1000)`
**Returns**: Numeric vector; a thin call-through to
`simulate_from_percentiles(..., method = "linear_cdf")` (internal; no
callers inside the package).
[`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md)
itself is internal and is called by
[`compare_percentile_methods()`](https://jjmaynard.github.io/soilSIM/reference/compare_percentile_methods.md),
[`validate_percentile_methods_synthetic()`](https://jjmaynard.github.io/soilSIM/reference/validate_percentile_methods_synthetic.md),
and `core-fusion.R`.

#### 19. **`compare_percentile_methods()`** - Side-by-side method comparison

**Signature**:
`compare_percentile_methods(quantile_df, methods = c("linear_cdf", "spline", "kde"), percentile_cols = c("P0", "P5", "P50", "P95", "P100"), n = 1000, bounds = NULL, ...)`
**Returns** (exported): `list(samples=, summary=)` - `samples` a named
list of numeric vectors (one per method, `NA_real_` with a warning if a
method errors), `summary` a data frame of summary statistics (via
[`compute_summary_statistics()`](https://jjmaynard.github.io/soilSIM/reference/compute_summary_statistics.md))
with one row per method. **Algorithm**: Runs
[`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md)
once per requested method on the same `quantile_df`, catching per-method
errors so one failing method doesn’t abort the comparison, then
tabulates statistics for eyeballing or KS-testing method pairs against
each other.

#### 20. **`compute_summary_statistics()`** - Generic summary-statistics table

**Signature**:
`compute_summary_statistics(data, percentile_probs = seq(0.1, 0.9, by = 0.1))`
**Parameters**: `data` - a numeric vector; `percentile_probs` -
probabilities (0-1) to compute as dynamically-named percentile columns.
**Returns** (internal): A one-row data frame: `Num` (counts NAs),
`Mean`, `STD`, `CV`, `Median`, `MAD`, `Min`, `Max`, `Var`, `Quart1`,
`Quart3`, `SE`, plus one column per requested percentile (e.g. `P10`,
`P20`, …); mean/sd are not computed with `na.rm`.

#### 21. **`validate_percentile_methods_synthetic()`** - Ground-truth reconstruction benchmark

**Signature**:
`validate_percentile_methods_synthetic(true_rng, percentile_probs = c(0, 0.05, 0.5, 0.95, 1), methods = c("linear_cdf", "spline", "kde"), n_true = 5000, n_sim = 1000, n_reps = 20, bounds = NULL)`
**Parameters**: `true_rng` - a `function(n)` drawing from a ground-truth
distribution; `percentile_probs` - probabilities revealed as “known”
percentiles; `n_true`/`n_sim`/`n_reps` - ground-truth draws per
replicate, reconstructed samples per method per replicate, and number of
replicates to average over; `bounds` - passed through to methods that
use them. **Returns**: A data frame, one row per method, with mean
Kolmogorov-Smirnov statistic and mean absolute relative mean/SD error
across replicates. **Algorithm**: Per replicate, draws `n_true`
ground-truth samples, computes the “known” percentiles from them,
reconstructs `n_sim` samples per method via
[`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
and scores each reconstruction against the true draws
([`stats::ks.test()`](https://rdrr.io/r/stats/ks.test.html), relative
mean/SD error); scores are averaged across `n_reps` replicates and
sorted by KS statistic. Used to empirically justify which method to
prefer for a given data shape.

### E. KSSL Reference Correlations (`core-correlations.R`)

Static, pre-computed, genetic-horizon-keyed (O/A/E/B/C/Cr, plus R for
the texture matrix) correlation matrices fit from KSSL lab data
(`data-raw/build_kssl_reference_correlations.R`), stored internally as
package sysdata (`R/sysdata.rda`). They also supply the per-genhz
matrices used by
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md).
These let `core-montecarlo.R`’s correlation-structure estimation
optionally fall back to real lab-derived correlations
(`config$monte_carlo$correlation_fallback = "kssl_global"`) instead of a
plain identity matrix when there isn’t enough SSURGO data to estimate
correlations empirically.

#### 22. **`classify_genhz()`** - Horizon name to master-horizon classifier

**Signature**: `classify_genhz(hzname)` (exported; also used by
`core-simulation.R` and the SSURGO adapters) **Parameters**: `hzname` -
character vector of raw SSURGO horizon-designation text (e.g. `"Bt2"`,
`"2Bw"`, `"Cr"`, `"R"`); `NA` preserved as `NA`. **Returns**: Character
vector, same length, of `O`/`A`/`E`/`B`/`C`/`Cr`/`R`, or `NA_character_`
for unrecognized text. **Algorithm**: Uppercases and trims, strips a
leading lithologic-discontinuity digit prefix (e.g. `"2Bt2"` -\>
`"Bt2"`), then matches against ordered regex prefixes - `Cr` is checked
before `C` specifically so `"Cr"`/`"Crt"` aren’t misclassified as `"C"`.

#### 23. **`build_kssl_fallback_matrix()`** - MASTER KSSL fallback-matrix builder (internal)

**Signature**: `build_kssl_fallback_matrix(properties, genhz = NULL)`
**Parameters**: `properties` - character vector of property names to
build a matrix for, in the order the returned matrix should be dimnamed;
`genhz` - optional single genhz value (`O`/`A`/`E`/`B`/`C`/`Cr`; `R` has
no property-matrix entry); `NULL` (default) pools an unweighted average
across every available genhz key. **Returns**: A
`length(properties) x length(properties)` correlation matrix dimnamed by
`properties`, or `NULL` if fewer than 2 of `properties` have a KSSL
mapping, or if `genhz` is supplied but not among the available keys.
**Algorithm**: Selects the requested genhz’s property matrix, or (if
`genhz` is `NULL`) averages all genhz matrices (valid since
positive-definite matrices form a convex cone - their average stays
positive-definite). Maps `properties` to KSSL column names via the
internal
[`.kssl_property_name_map()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_name_map.md)
lookup (see below), keeping only mappable, present names. If fewer than
2 properties map, returns `NULL`. Otherwise starts from an identity
matrix dimnamed by `properties` and overlays the matched KSSL principal
submatrix at the mapped positions - properties without a mapping stay at
identity values (a deliberate partial degrade, not an all-or-nothing
failure). The result is positive-definite by construction (principal
submatrices of a PD matrix are PD; a block-diagonal combination of PD
blocks with zero cross-terms is PD), but is still passed through
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
defensively. **Supporting internals** (not exported):
[`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)
/
[`.kssl_texture_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_texture_matrices.md)
are internal accessors for the bundled sysdata (9x9 per-genhz property
matrices; 3x3 texture-only matrices, not used by
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
because the 9x9 property matrix’s bundled `ilr1`/`ilr2` columns already
have solid eigenvalues, unlike the standalone texture matrix which is
exactly singular for `E`/`Cr`/`R`;
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
passes them to
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md),
which repairs them with
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)).
`.kssl_property_name_map` is the fixed lookup vector mapping soilSIM
property names (`dbovendry`, `wthirdbar`, `wfifteenbar`, `ph1to1h2o`,
`cec7`, `om`, `rfv`, `ilr1`, `ilr2`) to KSSL matrix column names (`db`,
`wr_3b`, `wr_15b`, `ph`, `cec`, `soc`, `rfv`, `ilr1`, `ilr2`); the
`ilr1`/`ilr2` mapping is valid for the default texture `members` order
(sand, silt, clay). Notably, `om -> soc` is a caveat: the KSSL matrix’s
`soc` column is actually populated from `om_r` (organic matter %), not
true lab-measured soil organic carbon, so it should be treated as an
organic-matter proxy.

**5 chemistry properties, no KSSL data**: `.kssl_property_name_map` also
maps `caco3`/`ec`/`ecec`/`gypsum`/`sar` to themselves, but none of them
has a matching column in
[`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)’s
actual 9x9 data -
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)’s
own `mapped_kssl_names %in% rownames(kssl_source)` filter drops them the
same way it drops any other unmapped name, so they land on the identity
default (uncorrelated with everything, including each other).
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
calls
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
per genhz key with the full 14-name `param_order` vocabulary so these 5
are present (as identity) rather than missing. Upgrade path: re-fit
`kssl_property_matrices` (via
`data-raw/build_kssl_reference_correlations.R`) from raw KSSL lab data
that includes these 5 properties, using the same column names -
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
picks the real correlations up automatically, no code changes needed
anywhere that calls it.

## Internal Connections

    core-distributions.R
    ├── fit_percentile_triplet() [MASTER FITTER]
    │   ├── resolve_property_family()               (family = "auto")
    │   ├── fit_normal_triplet()                    (normal / lognormal)
    │   ├── fit_beta_mle_newton()                   (beta)
    │   │   └── fit_beta_mom()                      (Newton-Raphson seed)
    │   ├── fit_metalog_linear()                    (metalog)
    │   │   ├── metalog_basis_matrix()   [internal]
    │   │   └── metalog_to_z()           [internal]
    │   └── check_metalog_feasible()                (metalog; attaches `infeasible`)
    │       └── quantile_metalog_linear()
    │           ├── metalog_basis_matrix()  [internal]
    │           └── metalog_from_z()        [internal]
    │
    ├── quantile_from_fit() [MASTER QUANTILE DISPATCH]
    │   ├── quantile_triangular()
    │   ├── quantile_normal()                       (normal / lognormal, via exp())
    │   ├── quantile_beta()
    │   ├── quantile_metalog_linear_fallback()
    │   │   ├── quantile_metalog_linear()           (feasible fit)
    │   │   └── quantile_linear_cdf()               (infeasible fit -> fallback)
    │   └── quantile_linear_cdf()                   (linear_cdf family)
    │
    ├── fit_beta_mle_newton_vec()   [standalone vectorized twin - re-derives its
    │                                 own MoM seed inline, does NOT call
    │                                 fit_beta_mom()/fit_beta_mle_newton();
    │                                 no in-package caller]
    ├── validate_fit_parameters()   [standalone - inspects fit lists only]
    ├── tri_dist()                  [standalone random-draw sampler]
    │
    ├── ilr_forward() / ilr_inverse()  [pure math, no internal calls]
    │   ├── estimate_ilr_moments_mc()  --> calls ilr_forward()
    │   └── sample_ilr_posterior()     --> calls ilr_inverse()
    │
    ├── resolve_composition_groups()      --> log_message() [external: logging.R]
    ├── restore_composition_properties()  --> ilr_inverse()
    │
    ├── ensure_positive_definite_matrix()  [standalone eigen-repair]
    ├── validate_correlation_matrix()      [standalone]
    └── estimate_correlation_matrix_robust()
        ├── (local) repair_and_symmetrize() --> chol(), Matrix::nearPD()
        ├── (local) compute_one()          --> Hmisc::rcorr()
        └── does NOT call ensure_positive_definite_matrix() - it uses its own
            chol()/nearPD()-based repair path instead

    core-distributions.R (percentile-sampling part)
    ├── simulate_from_percentiles() [MASTER DISPATCH]
    │   ├── extract_percentile_pairs()  [internal, shared front end]
    │   ├── sim_linear_cdf()   [internal]   (sim_linear_cdf_batch() is called directly by core-fusion.R)
    │   ├── sim_spline()       [internal]
    │   ├── sim_kde()          [internal] --> requires truncnorm
    │   ├── sim_beta()         [internal] --> requires fitdistrplus
    │   └── sim_normal()       [internal]
    ├── generate_inverse_cdf_distribution() --> simulate_from_percentiles(method="linear_cdf")
    ├── compare_percentile_methods()
    │   ├── simulate_from_percentiles()   (once per method)
    │   └── compute_summary_statistics()
    ├── compute_summary_statistics()  [standalone]
    └── validate_percentile_methods_synthetic() --> simulate_from_percentiles() (per method, per replicate)

    core-correlations.R
    ├── classify_genhz()  [standalone]
    └── build_kssl_fallback_matrix() [MASTER]
        ├── .kssl_property_matrices()      [internal accessor, this file]
        ├── .kssl_property_name_map        [internal lookup vector, this file]
        └── ensure_positive_definite_matrix()  [CROSS-FILE call into core-distributions.R]

## Pipeline (representative call path through this functional group)

    Raw percentile input
    (SSURGO/SOLUS l/r/h triplet, KSSL lab percentiles, or an arbitrary percentile set)
            |
            v
    +-------------------------------+       +--------------------------------------+
    | fit_percentile_triplet()      |  OR   | simulate_from_percentiles()          |
    | (fixed 3-point: l/r/h)        |       | (arbitrary percentile count)         |
    | core-distributions.R          |       | core-distributions.R (sampling part) |
    +-------------------------------+       +--------------------------------------+
            |                                          |
            v                                          v
      family-specific fit object              method-specific sampler
      (normal/beta/metalog/...)                (linear_cdf/spline/kde/beta/normal)
            |                                          |
            v                                          v
      quantile_from_fit(u, family, fit)         numeric sample vector
            |
            v
      simulated property value(s)
            |
            v
    (if property is part of a texture-like composition group)
            |
            v
      estimate_ilr_moments_mc() (uses ilr_forward())  -->  normal fits for ilr1/ilr2,
      drawn through the correlated (Cholesky) copula like any other property
            |
            v
      restore_composition_properties() --> ilr_inverse()  -->  valid composition (sums to 100, in-bounds)
      (sample_ilr_posterior() is the analogous draw step used by
       fuse_texture_group_from_triplets() in core-fusion.R)

    Meanwhile, in parallel: correlation structure needed by the Cholesky-copula step
            |
            v
      estimate_correlation_matrix_robust(data, group_var = "genhz", ...)
            |
            +-- empirical success --> "empirical_grouped" / "empirical_pooled"
            |
            +-- insufficient data --> group_fallback_matrices via
            |                          build_kssl_fallback_matrix() (KSSL reference)
            |                          --> "kssl_fallback_grouped" / blended
            |
            +-- total fallback --> global_fallback (identity, unless overridden)
            |
            v
      ensure_positive_definite_matrix() / validate_correlation_matrix()
            |
            v
      Repaired, PD correlation matrix --> feeds the Cholesky-copula correlated
      uniform draws that quantile_from_fit()'s `u` argument consumes

## Key Integration Points

### 1. Percentile-triplet fitting feeding Monte Carlo simulation

``` r

# core-montecarlo.R's extract_property_parameters() calls the master fitter,
# then quantile_from_fit() turns correlated uniform draws into simulated values
triplet_fit <- fit_percentile_triplet(l, r, h, family = "auto", bounds = bounds)
simulated_values <- quantile_from_fit(correlated_uniforms, triplet_fit$family, triplet_fit$fit)
```

### 2. Compositional (texture) simulation via ILR round-trip

``` r

# Internal functions (soilSIM::: prefix). Forward: observed l/r/h triplets for the three
# fractions (role order clay/sand/silt = positions 1/2/3) -> ILR-space (mu, Sigma)
ilr_moments <- soilSIM:::estimate_ilr_moments_mc(low_clay, rep_clay, high_clay,
                                        low_sand, rep_sand, high_sand,
                                        low_silt, rep_silt, high_silt, z = qnorm(0.95))
# Inverse: correlated ILR draws -> a valid, bounded, sum-to-100 composition
composition <- soilSIM:::sample_ilr_posterior(ilr_moments$mu, ilr_moments$Sigma, n = 1000)
```

### 3. Correlation-matrix estimation with a KSSL lab-data fallback

``` r

# core-montecarlo.R's estimate_property_correlations() (config correlation_fallback =
# "kssl_global") builds group_fallback_matrices for every genhz present, plus a
# KSSL-pooled global fallback, before calling the robust estimator, so sparse SSURGO
# groups borrow real lab correlations instead of an uninformative identity matrix
genhz_present <- unique(data$genhz[!is.na(data$genhz)])
kssl_fallbacks <- setNames(
  lapply(genhz_present, function(g) build_kssl_fallback_matrix(properties, genhz = g)),
  genhz_present
)
corr_result <- estimate_correlation_matrix_robust(
  data, group_var = "genhz",
  global_fallback = build_kssl_fallback_matrix(properties),
  group_fallback_matrices = kssl_fallbacks,
  global_fallback_method = "kssl_global_fallback"
)
```

### 4. Positive-definite repair as a shared final guard

``` r

# estimate_correlation_matrix_robust() repairs with its own chol()/nearPD() path.
# build_kssl_fallback_matrix() and the Monte Carlo engine
# (configure_correlation_structure(), simulate_correlated_properties()) apply the
# eigenvalue-floor repair to the matrix that reaches the Cholesky-copula step
final_matrix <- ensure_positive_definite_matrix(candidate_matrix, min_eigenvalue = 1e-6)
```

## Dependencies

### External package dependencies

- **`stats`** - [`qnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`qbeta()`](https://rdrr.io/r/stats/Beta.html),
  [`qunif()`](https://rdrr.io/r/stats/Uniform.html),
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`runif()`](https://rdrr.io/r/stats/Uniform.html),
  [`cov()`](https://rdrr.io/r/stats/cor.html),
  [`approxfun()`](https://rdrr.io/r/stats/approxfun.html),
  [`splinefun()`](https://rdrr.io/r/stats/splinefun.html),
  [`density()`](https://rdrr.io/r/stats/density.html),
  [`ks.test()`](https://rdrr.io/r/stats/ks.test.html),
  [`quantile()`](https://rdrr.io/r/stats/quantile.html),
  [`sd()`](https://rdrr.io/r/stats/sd.html),
  [`mad()`](https://rdrr.io/r/stats/mad.html),
  [`var()`](https://rdrr.io/r/stats/cor.html),
  [`aggregate()`](https://rdrr.io/r/stats/aggregate.html) - the base
  probability/statistics machinery nearly every function in this group
  is built on.
- **`fitdistrplus`** - `fitdist()`, used by `core-distributions.R`’s
  [`sim_beta()`](https://jjmaynard.github.io/soilSIM/reference/sim_beta.md)
  for a general MLE Beta fit (loaded lazily via
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html); not used
  by the closed-form Beta fitter
  [`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md),
  which needs no external package).
- **`Matrix`** - `nearPD()`, used inside
  [`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md)’s
  repair closure as the fallback when
  [`chol()`](https://rdrr.io/r/base/chol.html) reports a candidate
  correlation matrix is not positive definite.
- **`Hmisc`** - `rcorr()`, used inside
  [`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md)
  to compute empirical Pearson correlations per group/pooled dataset.
- **`truncnorm`** - `rtruncnorm()`, used by `core-distributions.R`’s
  [`sim_kde()`](https://jjmaynard.github.io/soilSIM/reference/sim_kde.md)
  (loaded lazily via
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)) to seed
  the KDE reconstruction.

### Consumers within soilSIM (this group is upstream of essentially everything)

- **`core-montecarlo.R`** - the primary consumer:
  [`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)/[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
  drive its Cholesky-copula property simulation;
  [`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)/[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)/[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
  handle texture composition groups;
  [`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md)/[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
  supply its correlation structure.
- **`statistics.R`** - uses
  [`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
  and
  [`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md).
- **`core-fusion.R`** - uses the ILR pieces
  ([`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
  [`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md),
  [`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md),
  [`sample_ilr_posterior()`](https://jjmaynard.github.io/soilSIM/reference/sample_ilr_posterior.md))
  for texture posterior updates, and
  [`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
  [`sim_linear_cdf_batch()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf_batch.md),
  [`extract_percentile_pairs()`](https://jjmaynard.github.io/soilSIM/reference/extract_percentile_pairs.md)
  for percentile resampling in the general KDE fusion route.
- **`core-gp.R`** - calls
  [`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
  and drives
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
  per cokey.
- **`core-simulation.R`** - uses
  [`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md)
  (depth and component-composition draws),
  [`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)/[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md),
  [`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
  and
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md).
- **`diagnostics-checks.R`** - uses
  [`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
  to build reference samples.
- **SSURGO adapters** (`adapter-ssurgo-simulate.R`,
  `adapter-ssurgo-acquire.R`) - use
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md),
  [`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md),
  and the KSSL matrix accessors.
- **`core-distributions-raster.R`** - the
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)-native
  sibling implementation of the closed-form fitters; it reuses
  [`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md),
  [`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md),
  [`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md),
  and
  [`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md)
  from this file.

## Data Flow In/Out

**In**: - Low/representative/high percentile triplets (`l`, `r`, `h`)
plus an assumed probability pair (`lh_probs`, default 5th/95th) and, for
bounded families, physical `bounds`. - Arbitrary-length percentile sets
as a one-row data frame with `"P<num>"`-named columns (any subset of
percentiles, not just a fixed triplet). - Raw compositional data
(clay/sand/silt percentages) for ILR transforms, or
already-ILR-transformed coordinates for the inverse direction. - Raw
numeric property data frames (optionally with a grouping column) for
empirical correlation estimation; candidate/near-correlation matrices
needing PD repair or validation; a target `properties` vector and
optional `genhz` for the KSSL fallback lookup.

**Out**: - Fitted-distribution objects (`list(family=, fit=)`) that are
family-specific but uniformly consumable via
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md). -
Quantile functions / simulated numeric vectors (deterministic
inverse-CDF evaluations at supplied probabilities, or random draws). -
ILR-space coordinates (`z1`, `z2`) and their inverse: valid, bounded,
sum-constrained compositions (`clay`, `sand`, `silt`). - Repaired,
positive-definite correlation matrices, dimnamed and ready for a
Cholesky decomposition step downstream, along with a `method` label
documenting how each matrix was derived (pure empirical, KSSL-blended,
or a final identity/prior fallback).

## Usage Example

``` r

library(soilSIM)

# --- Percentile-triplet fitting -------------------------------------------
# SSURGO-style clay% low/rep/high triplet for one horizon, auto-resolved family
fit <- fit_percentile_triplet(l = 18, r = 24, h = 32, family = "auto",
                               bounds = c(0, 100))
# fit$family will resolve to "beta" here since bounds was supplied

correlated_u <- runif(500)              # e.g. from a Cholesky-copula step
clay_draws <- quantile_from_fit(correlated_u, fit$family, fit$fit)
summary(clay_draws)

# --- ILR compositional transform round-trip --------------------------------
z <- ilr_forward(clay = 24, sand = 40, silt = 36)
back <- ilr_inverse(z[, "z1"], z[, "z2"], total = 100)
stopifnot(isTRUE(all.equal(sum(back), 100)))
```

Distribution fitting and the ILR compositional machinery in this
functional group give the rest of soilSIM a single, validated place to
turn summary percentiles into simulate-able distributions and to keep
multi-part soil-texture compositions physically valid, regardless of
which upstream data source or downstream simulation module is using
them.
