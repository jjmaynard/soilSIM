# Multi-Source Raster Fusion Pipeline

## Overview

This pipeline is soilSIM’s core-vs-adapter architecture made concrete. A
generic **fusion core** (`R/core-distributions-raster.R`,
`R/core-fusion.R`, `R/cache.R`) implements distribution fitting,
Bayesian prior/likelihood fusion, and disk caching purely in terms of
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
percentile-value inputs — it has no knowledge of SSURGO, SOLUS, or any
other specific data source, and will fuse *any* prior/likelihood
`SpatRaster` pair sharing a common probability grid. Two **adapters**
currently plug into that core over a shared area of interest (AOI):
`R/adapter-ssurgo-simulate.R` supplies the **prior** side (SSURGO map
units, Monte Carlo-simulated to per-cell percentiles), and
`R/adapter-solus.R` supplies the **likelihood** side (SOLUS100’s own
published low/prediction/high percentiles, fetched directly). Neither
adapter is special-cased by the core: both simply produce a
`list(values = <named list of percentile-value SpatRasters>, probs = <matching probabilities>)`
structure, which is all
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
requires from either side. This is deliberate: a future data source
(e.g. HWSD, SoilGrids) could plug in as a new adapter supplying either
the prior or the likelihood side — or both, fusing two entirely new
sources — without any change to the fitting/fusion/caching core itself.

**Exported versus internal.** The building blocks are exported: the
adapters’ fetchers
([`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md),
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
[`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md),
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md),
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
[`closest_solus_depth_slice()`](https://jjmaynard.github.io/soilSIM/reference/closest_solus_depth_slice.md)),
the cache
([`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md),
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md),
[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md),
`CACHE_TTL_SECONDS`,
[`unwrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)),
the raster fitting functions,
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md),
[`resolve_property_dist()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_dist.md),
[`fit_gamma_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_gamma_mom_raster.md),
and the per-pixel bridge
([`remarginalize_ensemble_to_posterior()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_ensemble_to_posterior.md),
[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md)).
The orchestrators —
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md),
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
— and
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md),
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md),
[`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md)
and the other helpers below are `@keywords internal`: call them as
`soilSIM:::run_fusion()` etc. Headings below mark each entry as exported
or internal.

## Core Functions

### Generic core (core-distributions-raster.R, core-fusion.R, cache.R)

#### 1. `fit_normal_raster()` / `quantile_normal_raster()`

**Purpose**: Fit a Normal distribution’s `mu`/`sigma` rasters from three
percentile-value rasters (low/median/high), then evaluate the fitted
distribution at any target quantile — pure raster arithmetic, EXACT
relative to the closed-form Normal quantile formula.

**Parameters**:

``` r

fit_normal_raster(p_lo_r, p50_r, p_hi_r, p_lo, p_hi)
# p_lo_r, p50_r, p_hi_r - SpatRasters for the low/median/high percentile values
# p_lo, p_hi            - the probabilities p_lo_r/p_hi_r represent (e.g. 0.025/0.975)

quantile_normal_raster(fit, q)
# fit - output of fit_normal_raster()
# q   - target quantile probability
```

**Returns**:
[`fit_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md)
returns `list(mu = SpatRaster, sigma = SpatRaster)`;
[`quantile_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md)
returns a single `SpatRaster` of quantile values.

**Behavior**: `mu` is simply the median raster; `sigma` is
`(p_hi_r - p_lo_r) / (qnorm(p_hi) - qnorm(p_lo))`, i.e. the
value-per-z-unit spacing implied by the two tail percentiles. Evaluation
is `mu + sigma * qnorm(q)`. Both are single arithmetic expressions
across the whole raster, so cost is independent of `q` or of how many
times a fitted `fit` is re-queried.

#### 2. `quantile_linear_cdf_raster()` (internal)

**Purpose**: Evaluate a piecewise-linear inverse-CDF at a fixed quantile
`q`, interpolating between whichever two percentile-value rasters
bracket `q`. Serves as the nonparametric fallback target for every other
fit routine in this file.

**Parameters**:

``` r

quantile_linear_cdf_raster(value_rasters, probs, q)
# value_rasters - list of SpatRasters, sorted the same way as probs
# probs         - numeric probabilities matching value_rasters' order
# q             - target quantile probability (must satisfy min(probs) <= q <= max(probs))
```

**Returns**: A single `SpatRaster` of interpolated values.

**Behavior**: Because the percentile breakpoints (`probs`) are identical
at every cell, the bracketing pair of indices and the scalar
interpolation weight are resolved once in plain R (no per-cell
branching), then only
`value_rasters[[i]] + weight * (value_rasters[[i+1]] - value_rasters[[i]])`
runs as raster arithmetic.

#### 3. `fit_beta_mom_raster()` / `quantile_beta_mom_raster()`

**Purpose**: Method-of-moments Beta fit — APPROXIMATE relative to MLE,
used only as the Newton-Raphson seed in
[`fit_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md)
below (not intended as a standalone fit).

**Parameters**:

``` r

fit_beta_mom_raster(mean_r, var_r)
# mean_r, var_r - SpatRasters of the rescaled-to-unit-interval mean/variance

quantile_beta_mom_raster(fit, q)
# fit - output of fit_beta_mom_raster()
# q   - target quantile probability
```

**Returns**:
[`fit_beta_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom_raster.md)
returns `list(alpha = SpatRaster, beta = SpatRaster)`;
[`quantile_beta_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom_raster.md)
returns a `SpatRaster` (via
[`terra::lapp()`](https://rspatial.github.io/terra/reference/lapp.html)
calling [`stats::qbeta()`](https://rdrr.io/r/stats/Beta.html) per cell,
since [`qbeta()`](https://rdrr.io/r/stats/Beta.html) itself has no
raster-native form).

**Behavior**: `common <- mean*(1-mean)/var - 1`; `alpha = mean*common`,
`beta = (1-mean)*common` — the standard closed-form Beta
method-of-moments identity, applied elementwise.

#### 4. `fit_beta_mle_newton_raster()` / `quantile_beta_mle_newton_raster()`

**Purpose**: Fit a Beta distribution’s `(alpha, beta)` via vectorized
Newton-Raphson MLE across an entire raster at once —
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)‘s
generic [`optim()`](https://rdrr.io/r/stats/optim.html)-based MLE has no
vectorized form, so this exploits the Beta log-likelihood’s known
closed-form score/Hessian in terms of
[`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html)
(both vectorized base-R functions) to update all cells’ estimates
simultaneously per iteration. Validated upstream against
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
to ~1e-3–1e-5.

**Parameters**:

``` r

fit_beta_mle_newton_raster(value_rasters, bounds, n_iter = 15, eps = 1e-6)
# value_rasters - list of percentile-value SpatRasters (any count >= 3)
# bounds        - c(lower, upper) physical bounds
# n_iter        - fixed Newton-Raphson iteration count (validated sufficient at 15)
# eps           - clamp epsilon away from the exact 0/1 rescaled boundary

quantile_beta_mle_newton_raster(fit, q)
# fit - output of fit_beta_mle_newton_raster()
# q   - target quantile probability
```

**Returns**: `list(alpha = SpatRaster, beta = SpatRaster)`; the quantile
function returns a `SpatRaster` (again via
[`terra::lapp()`](https://rspatial.github.io/terra/reference/lapp.html) +
[`qbeta()`](https://rdrr.io/r/stats/Beta.html)).

**Behavior**: Values are rescaled to `[eps, 1-eps]` within `bounds`
(clamping cells that land exactly on 0/1, where `log(x)`/`log(1-x)`
would be `-Inf`). The Beta method-of-moments fit seeds `(alpha, beta)`,
clamped to a `0.1` floor. Each of `n_iter` iterations computes
digamma/trigamma rasters for `alpha`, `beta`, and `alpha+beta`, forms
the 2x2 score vector (`S1`, `S2`) and Hessian (`H11`, `H12`, `H21`,
`H22`), solves the 2x2 linear system in closed form (`det`, `d_alpha`,
`d_beta`), and updates `alpha_r`/`beta_r` with a `0.01` floor. Two
internal (non-exported) helpers,
[`raster_digamma()`](https://jjmaynard.github.io/soilSIM/reference/raster_digamma.md)/[`raster_trigamma()`](https://jjmaynard.github.io/soilSIM/reference/raster_digamma.md),
wrap
[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
around base R’s `digamma`/`trigamma`.

#### 5. `fit_metalog_linear_raster()` / `quantile_metalog_linear_raster()`

**Purpose**: Fit a metalog distribution via an exactly-determined linear
solve, vectorized as raster arithmetic — the raster counterpart of
`R/core-distributions.R`’s
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md).
EXACT when feasible (implied density non-negative everywhere); matches
`rmetalog::metalog()` to ~1e-12, but reproduces none of `rmetalog`’s
LP-based feasibility-correction fallback for when it isn’t feasible —
see
[`check_metalog_feasibility_raster()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasibility_raster.md)
below.

**Parameters**:

``` r

fit_metalog_linear_raster(value_rasters, probs, bounds, boundedness)
# value_rasters - list of INTERIOR percentile-value rasters (excluding p=0/p=1 if present)
# probs         - matching interior probabilities
# bounds        - c(lower, upper); required unless boundedness = "u"
# boundedness   - one of "u"/"sl"/"su"/"b" (see core-distributions.R's metalog_to_z())

quantile_metalog_linear_raster(fit, q, bounds, boundedness)
# fit                  - output of fit_metalog_linear_raster()
# q                    - target quantile probability
# bounds, boundedness  - same as fit_metalog_linear_raster()'s arguments
```

**Returns**:
`list(a = <list of coefficient SpatRasters>, term = <number of metalog terms>)`;
the quantile function returns a single `SpatRaster`.

**Behavior**: The number of interior percentiles must equal the number
of metalog terms, making the fit an exactly-determined linear system
rather than an optimization. The fixed, non-spatial probability-grid
basis matrix `Y` (from `R/core-distributions.R`’s existing, reused
[`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md))
and its inverse `Y_inv` are computed once in plain R; each percentile
value raster is transformed to z-space via the existing, reused
[`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md);
each coefficient raster `a[[j]]` is then
`Reduce(+, Y_inv[j,i] * z_rasters[[i]])` across `i`. Quantile evaluation
builds the basis row at `q`, recombines it with the coefficient rasters,
and inverts back via the existing, reused
[`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md).

#### 6. `check_metalog_feasibility_raster()`

**Purpose**: Vectorized per-cell feasibility probe for a metalog fit — a
valid metalog quantile function must be monotonically increasing
(equivalent to non-negative density everywhere); this flags cells where
it isn’t.

**Parameters**:

``` r

check_metalog_feasibility_raster(fit, bounds, boundedness, y_grid = seq(0.02, 0.98, by = 0.02))
# fit                 - output of fit_metalog_linear_raster()
# bounds, boundedness - same as fit_metalog_linear_raster()'s arguments for this fit
# y_grid              - probability grid to probe
```

**Returns**: A boolean `SpatRaster`, `TRUE` where infeasible.

**Behavior**: Probes
[`quantile_metalog_linear_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear_raster.md)
at each successive `y_grid` value and flags cells where the probe value
*decreases* from the previous probe — a probe, not a proof, but fully
vectorized. Streams one probe raster at a time (rather than
materializing the whole grid at once), set to avoid an allocation
failure at large cell counts.

#### 7. `quantile_metalog_linear_with_fallback_raster()`

**Purpose**: Metalog quantile evaluation with automatic per-cell
fallback to
[`quantile_linear_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf_raster.md)
on infeasible cells — verified to have zero effect on feasible cells and
an exact `linear_cdf` match on infeasible ones.

**Parameters**:

``` r

quantile_metalog_linear_with_fallback_raster(fit, infeasible_r, full_value_rasters, full_probs,
                                       q, bounds, boundedness)
# fit                              - output of fit_metalog_linear_raster() (fit on INTERIOR percentiles)
# infeasible_r                     - output of check_metalog_feasibility_raster() for this same fit
# full_value_rasters, full_probs   - the FULL percentile set (including p=0/p=1 if available)
# q                                - target quantile probability
# bounds, boundedness              - same as fit_metalog_linear_raster()'s arguments
```

**Returns**:
`list(value = <blended quantile SpatRaster>, used_fallback = infeasible_r verbatim)`.

**Behavior**: Feasibility (`infeasible_r`) is computed once per fit and
passed in, since it depends only on the fitted coefficients, not on
which `q` is evaluated.
[`terra::ifel()`](https://rspatial.github.io/terra/reference/ifelse.html)
picks the metalog quantile where feasible and the linear-CDF fallback
(computed against the *full* percentile set, not just the interior ones
used to fit the metalog) where infeasible. The package’s own metalog
route
([`fuse_metalog_adapter()`](https://jjmaynard.github.io/soilSIM/reference/fuse_metalog_adapter.md))
does not call this function; it is a building block for callers.

#### 8. `fit_gamma_mom_raster()`

**Purpose**: Method-of-moments Gamma fit from a list of percentile-value
rasters — a thin raster wrapper around `R/core-fusion.R`’s existing
scalar
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md)
(exported; defined in `core-fusion.R` rather than
`core-distributions-raster.R`).

**Parameters**:

``` r

fit_gamma_mom_raster(value_rasters)
# value_rasters - list of percentile-value SpatRasters
```

**Returns**: `list(shape = SpatRaster, rate = SpatRaster)`.

**Behavior**: Computes `mean_r`/`var_r` across the list via
`Reduce(+, ...)` (the only genuinely raster-specific part), then
delegates to
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md),
which is pure elementwise arithmetic and therefore already works
unchanged on `SpatRaster` inputs.

#### 9. `align_percentile_probs()`

**Purpose**: Re-express one side’s percentile-value rasters onto the
other side’s probability grid when the prior and likelihood sources
report different percentiles (e.g. one source’s 5th/95th vs. another’s
2.5th/97.5th) — every downstream fusion route fits both sides using one
shared `probs` vector, so mismatched probabilities passed through
unchanged would silently mis-fit whichever side’s actual percentiles
don’t match the assumed labels.

**Parameters**:

``` r

align_percentile_probs(prior_value_rasters, prior_probs, lik_value_rasters, lik_probs)
# prior_value_rasters, lik_value_rasters - lists of percentile-value SpatRasters
# prior_probs, lik_probs                 - matching probability vectors
```

**Returns**: `list(prior_value_rasters =, lik_value_rasters =, probs =)`
— both sides re-expressed onto a single shared `probs` vector.

**Behavior**: If `prior_probs`/`lik_probs` are already identical,
returns the inputs unchanged. If not, the *narrower*-ranging side’s
probabilities become the shared target (`diff(range(...))` comparison),
and the wider-ranging side is reinterpolated onto that target via
[`quantile_linear_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf_raster.md)
— the narrower side is always safely interpolatable from the wider one,
never the reverse, since
[`quantile_linear_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf_raster.md)
requires the target probability to fall within the source’s own range.
Reinterpolating outside that range
[`stop()`](https://rdrr.io/r/base/stop.html)s.

#### 10. `fuse_adaptive()` (exported)

**Purpose**: Fuse a prior and likelihood belief distribution
(normal/beta/gamma families only), choosing the fusion *route* by AOI
cell count rather than requiring the caller to pick — the size-adaptive
engine underneath
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md).

**Parameters**:

``` r

fuse_adaptive(prior_value_rasters, lik_value_rasters, percentile_probs,
              family = c("normal", "beta", "gamma"), bounds = NULL,
              threshold_cells = 80000, n_samples = 500,
              grid_resolution = NULL, verbose = TRUE,
              mukey_raster = NULL, mukey_draws = NULL, posterior_probs = NULL)
# prior_value_rasters, lik_value_rasters - named lists of percentile-value SpatRasters
#                                           (e.g. list(P05=, P25=, P50=, P75=, P95=)), same
#                                           layer count/order on both sides
# percentile_probs  - numeric probabilities matching the value-raster list order
# family            - "normal" | "beta" | "gamma" - fit family for the closed-form route, and
#                      the family the general route's output is moment-matched back into
# bounds            - required for family = "beta" (c(lower, upper))
# threshold_cells   - AOI cell count at or below which the general update_prior() route
#                      is used; above it, the closed-form route
# n_samples         - samples drawn per side for the general route's KDE fusion
# grid_resolution   - passed to update_prior() for the general route; NULL resolves to
#                      FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION (0.1), not update_prior()'s own 0.01
# verbose           - if TRUE (default), print the chosen route and why
# mukey_raster, mukey_draws - optional; opt into raw-draws prior fusion on whichever route runs
#                      (see "Raw-draws fusion" below)
# posterior_probs   - probabilities of the reported posterior percentiles; NULL resolves to
#                      FUSE_POSTERIOR_DEFAULT_PROBS = c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
```

**Returns**:
`list(posterior =, route =, route_detail =, n_fallback_cells =, diagnostics =)`.
`posterior` is always a family-native parameter list (`mu`/`sigma` for
“normal”, `alpha`/`beta` for “beta”, `shape`/`rate` for “gamma”)
regardless of which route ran, plus `percentiles` — a named list of
`SpatRaster`s (`"P1"`, `"P5"`, `"P10"`, `"P25"`, `"P50"`, `"P75"`,
`"P90"`, `"P95"`, `"P99"` by default, named
`paste0("P", round(prob * 100))`) on both routes. `route` is one of
`"bayesian_update_general"`, `"closed_form_normal"`,
`"closed_form_beta"`, `"closed_form_gamma"`. `route_detail` is a
`SpatRaster` of 1 (native same-family fusion)/0 (per-cell fallback) for
`family %in% c("beta","gamma")` on the closed-form route, `NULL`
otherwise. `diagnostics` is
`list(ncell=, threshold_cells=, family=, elapsed_sec=)`.

**Behavior**: `use_general <- ncell <= threshold_cells`. Below/at
threshold, delegates to the internal
[`fuse_general_kde()`](https://jjmaynard.github.io/soilSIM/reference/fuse_general_kde.md):
per cell (via
[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
over a combined prior+likelihood percentile stack), draws `n_samples`
samples from each side via a batched linear-CDF sampler
([`sim_linear_cdf_batch()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf_batch.md),
or `simulate_from_percentiles(method = "linear_cdf")` for cells the
batch path cannot take), fuses via `update_prior(posterior_probs = )`,
and takes the posterior mean/variance and percentiles from
[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)’s
exact discretized posterior (no resampling noise; accurate to the grid
resolution). The mean/variance are moment-matched back into the
requested family
([`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md)/[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md),
or `mu`/`sigma` for normal). The whole per-cell body is wrapped in
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) so a cell with
too many `NA` percentile values (e.g. at raster edges after
[`terra::resample()`](https://rspatial.github.io/terra/reference/resample.html)/[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md)
alignment) degrades to `NA` output instead of aborting the whole raster
operation. Above threshold, delegates to the internal
[`fuse_closed_form()`](https://jjmaynard.github.io/soilSIM/reference/fuse_closed_form.md):
fits both sides in the requested family
([`fit_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md)
for normal,
[`fit_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md)
for beta,
[`fit_gamma_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_gamma_mom_raster.md)
for gamma) and fuses via
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)/[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)/[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md);
for beta/gamma, cells where the native same-family fusion is infeasible
fall back per-cell to Normal-moment fusion
([`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
on each side’s moment-derived mean/sd), re-expressed back into the
requested family via
[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md)/[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md),
with `n_fallback_cells` counting how many cells needed it. Closed-form
percentiles are analytic
([`qnorm_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/qnorm_percentiles_raster.md),
or
[`closed_form_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/closed_form_percentiles_raster.md)
with `qbeta`/`qgamma`; beta percentiles are rescaled back from the
`bounds`-scaled space), exact however extreme the requested probability.
`verbose` prints the chosen route (and, if any cells fell back, how
many).

**Raw-draws fusion** (`mukey_raster` + `mukey_draws` both supplied;
`mukey_draws` is a
[`lookup_mukey_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_draws.md)
result, `mukey_raster` a categorical mukey raster on the same grid as
the percentile rasters): only the PRIOR side changes; the SOLUS
likelihood has no raw-draws equivalent. On the general route, each
mukey’s real draws are resampled once per unique mukey (`n_samples`
values), each cell uses its mukey’s resample instead of a percentile
reconstruction, and each side is winsorized to its own P01–P99 range
(`FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS`) before the KDE. On the
closed-form route,
[`mukey_draws_closed_form_fit_raster()`](https://jjmaynard.github.io/soilSIM/reference/mukey_draws_closed_form_fit_raster.md)
fits the family parameters once per unique mukey (Normal: mean/sd;
Gamma: method of moments; Beta:
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
on the `bounds`-scaled draws; Lognormal: mean/sd of
[`log()`](https://rdrr.io/r/base/Log.html) of the positive draws) and
broadcasts them with `terra::subst(..., others = NA_real_)`; cells whose
mukey has no draws entry keep the percentile-based fit (the merge is
cell-by-cell via `terra::ifel(is.na(raw), percentile_fit, raw)`).

#### 11. `resolve_property_dist()` (exported)

**Purpose**: Resolve a property’s distribution family, refining a
`dist = "auto"` config value from the AOI’s own percentile skew rather
than trusting a fixed per-property label — never overrides an explicit
(non-`"auto"`) `dist`.

**Parameters**:

``` r

resolve_property_dist(property_config, prior_value_rasters, prior_probs,
                       aggregate_fun = stats::median)
# property_config       - list with dist and optionally bounds/auto_skew_threshold
# prior_value_rasters   - prior percentile-value rasters
# prior_probs           - prior percentile probabilities
# aggregate_fun         - function to aggregate the AOI-wide skew proxy (default stats::median)
```

**Returns**:
`list(dist =, dist_source = one of "config"/"auto", skew_proxy = NA_real_ unless dist_source == "auto")`.

**Behavior**: If `property_config$dist` isn’t literally `"auto"`,
returns it unchanged with `dist_source = "config"`. Otherwise computes a
skewness proxy from the prior’s low/median/high percentile rasters,
`((high-median)-(median-low))/(high-low)`, aggregated once across the
whole AOI via `aggregate_fun` (default `median`) — deliberately *not*
per-cell, which would create map discontinuity artifacts at
family-boundary cells. Resolves to `"beta"` if `property_config$bounds`
is set, else `"normal"` if `abs(skew_proxy) < threshold` (default
`0.15`, overridable via `property_config$auto_skew_threshold`), else
`"lognormal"`. Deliberately narrow: never resolves to `"metalog"` or
`"gamma"`, since distinguishing those from a 3-point proxy isn’t
considered reliable.

#### 12. `fuse_property_adaptive()` — main fusion entry point (internal)

**Purpose**: Fuse one property’s prior and likelihood percentile
rasters, dispatching automatically to the right distribution family and
fusion route from a `property_config` list. This is the raster-native
counterpart of the scalar
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
generic (whose `percentile_rasters` method, reached via
[`new_percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/new_percentile_rasters.md),
forwards to it), the toolkit’s entry point for non-compositional
properties (see
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md)
for the compositional case), and the function every adapter pair (SSURGO
prior + SOLUS likelihood, or any future pair) is ultimately built to
feed. It is `@keywords internal`: call it as
`soilSIM:::fuse_property_adaptive()` or through
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
on a
[`new_percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/new_percentile_rasters.md)-tagged
list.

**Parameters**:

``` r

fuse_property_adaptive(prior_value_rasters, prior_probs,
                        lik_value_rasters, lik_probs,
                        property_config, threshold_cells = 80000, ...)
# prior_value_rasters, lik_value_rasters - named lists of percentile-value SpatRasters
# prior_probs, lik_probs   - matching probability vectors (reconciled via
#                            align_percentile_probs() if they differ)
# property_config          - list with dist (one of "normal"/"beta"/"gamma"/"lognormal"/
#                            "metalog"/"auto"), and optionally bounds/boundedness/
#                            auto_skew_threshold
# threshold_cells          - AOI cell count at or below which fuse_adaptive() uses its
#                            general route
# ...                      - passed to the chosen route: n_samples, grid_resolution, verbose,
#                            posterior_probs, and mukey_raster/mukey_draws (raw-draws prior fusion).
#                            fuse_metalog_adapter() absorbs and ignores the arguments it does not use.
```

**Returns**:
`list(posterior =, route =, route_detail =, n_fallback_cells =, dist =, dist_source =, skew_proxy =)`.
`posterior` always carries `percentiles`.

**Behavior**: First calls
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md)
so both sides share one probability grid, then
[`resolve_property_dist()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_dist.md)
to pick the working `dist`. Routing then branches on `dist`: `"normal"`/
`"beta"`/`"gamma"` go straight to `fuse_adaptive(family = dist)`
(Function 10 above, itself size-adaptive); `"lognormal"` goes to the
internal
[`fuse_lognormal_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_lognormal_adaptive.md),
which — at or below `threshold_cells` — forces
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)
into its general route directly on raw (non-log) values (since
[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)’s
general route makes no distributional assumption and needs no log-space
detour), or — above threshold — fits both sides Normal, transforms to
lognormal parameter space via
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md),
fuses via
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
in log space (with the prior replaced per mukey by a log-space fit of
the real draws when raw draws are supplied), computes the percentiles
with [`qlnorm()`](https://rdrr.io/r/stats/Lognormal.html) on the
log-space fused parameters, and transforms the parameters back via
[`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md);
`"metalog"` goes to the internal
[`fuse_metalog_adapter()`](https://jjmaynard.github.io/soilSIM/reference/fuse_metalog_adapter.md),
which fits both sides via
[`fit_metalog_linear_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear_raster.md)
on interior percentiles (always, regardless of AOI size; with per-mukey
empirical percentiles from
[`mukey_draws_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/mukey_draws_percentiles_raster.md)
merged over the prior side if raw draws are supplied), checks
feasibility via
[`check_metalog_feasibility_raster()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasibility_raster.md),
computes each side’s mean/sd via
[`metalog_moments_raster()`](https://jjmaynard.github.io/soilSIM/reference/metalog_moments_raster.md)
(quadrature over the raw metalog quantile function, with a Normal-moment
fallback for infeasible cells), fuses those moments via
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
and reports `qnorm`-based percentiles. Any other `dist` value
[`stop()`](https://rdrr.io/r/base/stop.html)s. The returned list always
carries `dist`/`dist_source`/`skew_proxy` from
[`resolve_property_dist()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_dist.md)
alongside whichever route’s
posterior/route/route_detail/n_fallback_cells.

#### 13. `group_members()` (internal)

**Purpose**: Look up a compositional group’s member property ids, in
configured order, reusing soilSIM’s own
`config$monte_carlo$composition_groups` convention (see
`R/core-distributions.R`’s
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md))
rather than a separate config schema.

**Parameters**:

``` r

group_members(group, composition_groups)
# group               - composition group name (e.g. "texture")
# composition_groups  - a config$monte_carlo$composition_groups-shaped list, e.g.
#                        list(texture = list(members = c("claytotal", "sandtotal", "silttotal")))
```

**Returns**: A character vector of member property ids, in configured
order.

**Behavior**: Looks up `composition_groups[[group]]`,
[`stop()`](https://rdrr.io/r/base/stop.html)s if not found or if it has
fewer than 2 members; otherwise returns `group_def$members` verbatim
(order trusted from config, not hardcoded to literal clay/sand/silt
names).

#### 14. `fuse_texture_group()` (internal)

**Purpose**: Fuse a compositional group’s members (e.g. clay/sand/silt)
JOINTLY via ILR (isometric log-ratio) fusion, rather than independently
fusing each member with
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)
— independent fusion measurably breaks sum-to-100 (up to about 10
percentage points on realistic synthetic data). The raster counterpart
of the scalar
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)
(`core-fusion.R`, internal).

**Parameters**:

``` r

fuse_texture_group(fetched, mukey_raster = NULL, mukey_texture_draws = NULL,
                   posterior_probs = NULL, posterior_n_mc = 2000)
# fetched              - a list (one entry per group member, in group_members() order) of
#                        list(id=, prior=<named list of ALIGNED percentile-value rasters>, prior_probs=,
#                             lik=<value rasters>, lik_probs=)
# mukey_raster, mukey_texture_draws - optional; opt into raw-draws prior fusion (see below).
#                        mukey_texture_draws is a lookup_mukey_texture_draws() result
# posterior_probs      - probabilities for each fraction's posterior percentiles
#                        (NULL -> FUSE_POSTERIOR_DEFAULT_PROBS)
# posterior_n_mc       - Monte Carlo draws per cell for the percentile sampler (default 2000)
```

**Returns**: A named list keyed by each member’s `id`:
`list(posterior = list(value = <inverse-ILR point-estimate raster for that fraction>, ilr_mu = <2-layer raster, shared across the group>, ilr_Sigma = <3-layer raster (S11,S12,S22), shared>, percentiles = <named list of percentile SpatRasters for THIS member's own fraction>), dist = "texture_ilr", route = "closed_form_ilr_group", route_detail = NULL, n_fallback_cells = 0)`.

**Behavior**: Requires exactly 3 members
(`stopifnot(length(fetched) == 3)` — clay/sand/silt). Builds one
combined
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
stack of every member’s prior/likelihood low/median/high-percentile
layers and runs
[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
over it, calling the vectorized
[`fuse_texture_group_batch()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_batch.md)
on each chunk of cells. For every cell it draws `n_mc = 2000` samples
per side and per fraction (independent normals built from each side’s
median and `(high - low) / (2 z)`, floored at 0.01), computes the prior
and likelihood ILR mean and 2x2 covariance, and fuses them with the
closed-form 2x2 form of
[`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md)
(precision matrices add), giving the fused `mu1`/`mu2`/`S11`/`S12`/`S22`
per cell.
[`fuse_texture_group_batch()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_batch.md)
sub-chunks the cells (`max_cells_per_subchunk = 2000`, each cell needs
`6 * n_mc` doubles of intermediate storage) and
[`fuse_texture_group_batch_core()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_batch.md)
is the per-chunk vectorization (its RNG draws are ordered exactly as a
per-cell loop would consume them, so the default percentile path
reproduces the per-cell algorithm bit-for-bit). Afterward,
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
converts the fused `mu1`/`mu2` raster values back to a 3-column point
estimate (one column per fraction), which sums to 100 by construction.
[`texture_group_percentiles_raster()`](https://jjmaynard.github.io/soilSIM/reference/texture_group_percentiles_raster.md)
then draws `posterior_n_mc` bivariate-Normal ILR samples per cell (each
cell’s own 2x2 Cholesky factor), inverse-ILRs them and takes
per-fraction quantiles (`NA` cells give `NA` percentiles). Sum-to-100
caveat: `value` sums to 100, but per-fraction *percentiles* do **not**
generally sum to 100 (percentiles of correlated marginals do not add
linearly) — expected, not a defect. To draw posterior samples for a
specific fraction/cell directly, extract that cell’s
`ilr_mu`/`ilr_Sigma` and pass them to
[`sample_ilr_posterior()`](https://jjmaynard.github.io/soilSIM/reference/sample_ilr_posterior.md).

*Raw-draws texture path*: when `mukey_raster` and `mukey_texture_draws`
are supplied, the PRIOR side of every cell is drawn from its mukey’s
real JOINT (clay, sand, silt) simulated triples (rows resampled once per
unique mukey to `n_mc` rows, preserving the real cross-fraction
correlation that independent percentile-derived normals discard); cells
whose mukey has no entry fall back to the percentile reconstruction for
that cell only. The likelihood side is always percentile-reconstructed.

#### Depth datum convention

Every `top_depth`/`bottom_depth` window in this pipeline (here and in
[Profile, Component & Depth
Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-profile-component-depth-simulation.md))
is measured from the **true ground surface** (depth 0), including any
organic (O) horizon material present there - not from the top of the
mineral soil. A profile with e.g. a 30 cm-thick O horizon over mineral
soil has that O horizon at `[0, 30]` and its mineral horizon starting at
`hzdept_r = 30`; a `[0, 5]` query returns the organic horizon’s own
properties, not the underlying mineral horizon’s. Organic horizons are
represented at their true depth with organic-appropriate property
estimates rather than being stripped or shifted - see
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
(exported) /
[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
(`R/utils.R`) and
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)’s
organic branches (`R/adapter-ssurgo-infill.R`).
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
never calls
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md);
that (exported) utility remains available only for a caller who
explicitly wants the mineral-surface-datum convention.

#### 15. `run_fusion()` — top-level AOI orchestrator (non-compositional; internal)

**Purpose**: Run the complete prior-fetch → likelihood-fetch → align →
fuse pipeline for one property/depth window over an AOI, with disk
caching at every fetch step.
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
is `@keywords internal`; call it as `soilSIM:::run_fusion()`. The
exported route to the same result is
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md) +
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md) +
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)
(see the usage example).

**Parameters**:

``` r

run_fusion(aoi_vect, property_config, top_depth, bottom_depth,
           composition_groups = NULL, property_configs = NULL,
           parallel = FALSE, n_cores = NULL, seed = NULL,
           resampling = c("down", "up"))
# aoi_vect            - a terra::SpatVector AOI (projected, e.g. EPSG:5070)
# property_config     - list with id (cache-key id), solus_variable (a
#                        soilDB::fetchSOLUS()-recognized variable name; also the SSURGO property
#                        id when set - property_to_sim_column() must recognize it),
#                        and dist/bounds/boundedness/auto_skew_threshold/prior_fusion_method/
#                        composition_group as needed by fuse_property_adaptive()
# top_depth, bottom_depth - numeric depth bounds in cm
# composition_groups, property_configs - only needed when property_config$composition_group
#                        is set; passed through to run_fusion_group()
# parallel, n_cores   - passed to simulate_ssurgo_mapunit_draws() (depth-trend GP step)
# seed                - optional integer; set.seed(seed) up front and forwarded to
#                        simulate_ssurgo_mapunit_draws() (NULL = stochastic)
# resampling          - "down" (default) or "up"; see align_prior_likelihood() below
```

**Returns**: A `soilSIM_fusion`-classed list
([`new_soilSIM_fusion()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_fusion.md);
has a [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
method that draws prior median / likelihood median / posterior panels)
`list(prior=, likelihood=, posterior=, dist=, dist_source=, skew_proxy=, route=, route_detail=, n_fallback_cells=)`,
or `NULL` if the SSURGO or SOLUS side failed. `prior`/`likelihood` are
`list(values=, probs=)` percentile lists on the aligned grid.
`posterior`’s shape depends on `dist` — see
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
— and always carries a `percentiles` field (`"P1"`..`"P99"`).
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
does not expose `posterior_probs`, `n_samples` or `grid_resolution`, so
each route’s own defaults apply.

**Behavior**: If `property_config$composition_group` is set, delegates
entirely to
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
and slices out this property’s own result. Otherwise: sets
`ssurgo_property_id <- solus_variable` (falling back to `id`) and
`want_raw_draws <- resolve_want_raw_draws(prior_fusion_method, dist)`;
builds `build_cache_key(..., "ssurgo")` and reads it with
[`cache_get_valid_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/cache_get_valid_percentiles.md).
When the SSURGO percentiles are not cached, or raw-draws fusion is
wanted, it fetches the mukey raster
([`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md))
and runs
`simulate_ssurgo_mapunit_draws(requested_properties = ssurgo_property_id, ...)`
exactly once, in memory. A cache miss then turns those draws into a
percentile list with
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md)
and caches it
([`wrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)
first) under kind `"ssurgo"`. The SOLUS likelihood is read from /
written to the `"solus"` cache kind, fetching with
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
on a miss. The shared tail
[`stage1_fuse_from_prior_solus()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_from_prior_solus.md)
then aligns the grids, attaches the per-mukey draws for raw-draws
fusion, calls
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
and assembles the return list.

The SSURGO simulation is restricted to *just this call’s own property*
(plus the full sand/silt/clay draw for a texture member) via
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)‘s
`requested_properties` argument — the per-cokey depth-trend GP fit is
the pipeline’s dominant cost and scales with the property count. Two
consequences: the prior is *statistically equivalent* to, not
bit-identical to, a full-property simulation’s matching column (even
with `seed`, a subset consumes the RNG stream differently), and a map
unit whose components carry no data for *this one* property does not
benefit from those components’ other properties being present, so a
single-property prior can be `NA` for a few cells a full-property run
would have covered. The restriction is honoured only under the default
`vertical_correlation_method = "joint_copula"`;
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
never forwards a `config`, so it always gets that method. With
`seed = NULL` (default) the call is stochastic; with a `seed` it is
reproducible given identical upstream SSURGO/SOLUS data.

**Fusion fidelity — `prior_fusion_method`**:
`property_config$prior_fusion_method` is `NULL` (unset), `"raw_draws"`
or `"percentile"`. Explicit values always win. Unset resolves per `dist`
([`resolve_want_raw_draws()`](https://jjmaynard.github.io/soilSIM/reference/resolve_want_raw_draws.md)):
raw draws for `"auto"`, `"normal"`, `"beta"`, `"gamma"`, `"lognormal"`;
percentile reconstruction for `"metalog"`. Raw-draws fusion fuses
against each mukey’s real simulated distribution instead of a
reconstruction from five percentiles. Because the draws are only held in
memory for the duration of one call (never disk-cached), raw-draws
fusion forces a fresh simulation even when the `"ssurgo"` percentile
cache is warm; the simulation still runs at most once per call.

**Grid alignment — `resampling`**: `"down"` (default) bilinear-resamples
the SSURGO prior (native ~30 m) onto SOLUS100’s 100 m grid; the fused
output sits at 100 m and SSURGO’s map-unit boundaries are averaged.
`"up"` nearest-neighbour-resamples SOLUS100 onto SSURGO’s native grid
(block replication, no invented intermediate values): the output keeps
SSURGO’s boundary detail at roughly `(100 / native_res)^2` more cells,
with no gain in SOLUS100’s own information content.

#### 15b. Shared fusion helpers (internal)

- **`resolve_want_raw_draws(prior_fusion_method, dist)`**: the rule
  above; `TRUE`/`FALSE`.
- **`align_prior_likelihood(prior_values, lik_values, resampling = c("down", "up"))`**:
  the one source-agnostic decision point for grid alignment. `"down"`:
  `terra::resample(prior, lik[[1]], "bilinear")`; `"up"`:
  `terra::resample(lik, prior[[1]], "near")`. Returns
  `list(prior_values=, lik_values=, reference_grid=)`; the mukey raster
  is later aligned onto `reference_grid` by nearest-neighbour (never
  bilinear, which would fabricate mukey codes).
- **`stage1_fuse_from_prior_solus(property_config, prior, solus, draws = NULL, mukey_raster_native = NULL, verbose = TRUE, resampling = c("down", "up"))`**:
  the non-compositional fusion tail shared by
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  and
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md):
  align, optionally attach
  `lookup_mukey_draws(draws, ssurgo_property_id)` and the aligned mukey
  raster (only if raw draws are wanted and both are available),
  [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
  assemble the
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  return list.
- **`stage1_fuse_texture_group_from_fetched(fetched, want_raw_draws = FALSE, shared_draws = NULL, shared_mukey_raster = NULL, reference_grid = fetched[[1]]$lik[[1]])`**:
  the group counterpart used by
  [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
  and
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md):
  optionally builds
  [`lookup_mukey_texture_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_texture_draws.md)
  and aligns the mukey raster onto `reference_grid`, then calls
  [`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md).

#### 16. `run_fusion_group()` — top-level AOI orchestrator (compositional; internal)

**Purpose**: Run the same fetch → align → fuse pipeline as
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
but for a whole compositional group (currently only `"texture"`:
clay/sand/silt) jointly, since independent fusion per member measurably
breaks sum-to-100.

**Parameters**:

``` r

run_fusion_group(aoi_vect, group, composition_groups, property_configs,
                 top_depth, bottom_depth, parallel = FALSE, n_cores = NULL,
                 seed = NULL, resampling = c("down", "up"))
# aoi_vect                 - a terra::SpatVector AOI
# group                    - a composition group name (e.g. "texture")
# composition_groups       - a config$monte_carlo$composition_groups-shaped list (see
#                             group_members()) giving this group's member ids in order
# property_configs         - a named list, keyed by each member id composition_groups lists,
#                             of per-member config lists (each needs at least id/solus_variable)
# top_depth, bottom_depth  - numeric depth bounds in cm
# parallel, n_cores, seed, resampling - as in run_fusion()
```

**Returns**: A named list keyed by member id, each element
`list(posterior = list(value=, ilr_mu=, ilr_Sigma=, percentiles=), dist = "texture_ilr", route = "closed_form_ilr_group", route_detail = NULL, n_fallback_cells = 0)`
— NOT the uniform `(mu,sigma)`/`(alpha,beta)` contract non-compositional
properties get — or `NULL` if any member’s SSURGO/SOLUS fetch failed.
`percentiles` holds that member’s own fraction’s percentiles, which do
not generally sum to 100 across members.

**Behavior**: Resolves member ids via
[`group_members()`](https://jjmaynard.github.io/soilSIM/reference/group_members.md).
`want_raw_draws` is `TRUE` when ANY member’s `prior_fusion_method` is
`"raw_draws"` (unlike
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
the texture group does not default to raw draws). The cache kinds encode
that choice — `"texture_group"`/`"posterior"` versus
`"texture_group_raw_draws"`/`"posterior_raw_draws"` — so a cached fused
result from one method is never served to a caller asking for the other.
It reads the group-level cache with
[`cache_get_valid_group_result()`](https://jjmaynard.github.io/soilSIM/reference/cache_get_valid_group_result.md);
on a miss it checks every member’s own `"ssurgo"` percentile cache and,
if any is missing (or raw draws are wanted), fetches the mukey raster
and runs ONE shared
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
restricted to the group’s members (for `"texture"` that normalizes to
“just the sand/silt/clay draw”), instead of one simulation per member.
Each member’s percentile list is built from the shared draws with
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md)
(and cached), its SOLUS percentiles are cached or fetched, and
[`align_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/align_prior_likelihood.md)
puts both onto one grid. If every member succeeded,
[`stage1_fuse_texture_group_from_fetched()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_texture_group_from_fetched.md)
fuses the group once. The joint result is cached under the group key
([`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)),
and each member’s own posterior is *also* seeded into a per-property
`"posterior"`/`"posterior_raw_draws"` cache kind, so three sequential
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
calls for clay, then sand, then silt trigger the joint fetch+fusion
exactly once.

#### 16b. `run_fusion_multiproperty()` — many properties, one simulation (internal)

**Purpose**: Fuse many properties (and many depth windows) over an AOI
from a **single** SSURGO Monte Carlo simulation, instead of one
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
call per property/window — each of which re-runs the full
(dominant-cost) simulation only to keep one of its ~9 jointly-simulated
columns.

**Parameters**:

``` r

run_fusion_multiproperty(aoi_vect, property_configs, depth_windows,
                         composition_groups = NULL, n_mc = 1000,
                         parallel = FALSE, n_cores = NULL, seed = NULL,
                         verbose = FALSE, simplify = FALSE,
                         resampling = c("down", "up"))
# property_configs  - a NAMED list, keyed by each config's own id (each entry's $id must equal its
#                     name), of the same property_config lists run_fusion() takes; a config carrying
#                     composition_group is fused jointly per run_fusion_group(), and every member of a
#                     referenced group must have its own entry
# depth_windows     - a non-empty list of c(top, bottom) numeric pairs, bottom > top
# n_mc, parallel, n_cores, seed - passed to simulate_ssurgo_mapunit_draws() (seed also set.seed()s up front)
# verbose           - passed to fuse_property_adaptive() (default FALSE)
# simplify          - TRUE reduces each leaf to list(percentiles = <named SpatRasters>)
# resampling        - as in run_fusion()
```

**Returns**: a nested named list
`result[[config_id]][["<top>-<bottom>"]]`, each leaf a
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)-shaped
plain list (the `soilSIM_fusion` class is not applied; the `texture_ilr`
shape for group members), `NULL` on that leaf’s own failure; the whole
call returns `NULL` only if the mukey raster or the shared simulation
fails.

**Behavior**: Validates the configs, partitions them into standalone vs
compositional-group, and always fetches the mukey raster once. It runs
`simulate_ssurgo_mapunit_draws(span, depth_windows =, requested_properties = <union of every config's property>)`
**once** — skipped entirely when no config wants raw draws and every
needed `"ssurgo"` percentile cache is already warm. SOLUS is fetched via
one batched
[`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md)
call **per window** (covering every variable any standalone config or
group member needs at once), falling back to the per-variable scalar
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
only if the batched result lacks a variable; results are memoized. Per
window then per property it calls the same fusion tail
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
uses
([`stage1_fuse_from_prior_solus()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_from_prior_solus.md)),
and for texture groups the same one
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
uses
([`stage1_fuse_texture_group_from_fetched()`](https://jjmaynard.github.io/soilSIM/reference/stage1_fuse_texture_group_from_fetched.md)),
**seeding the same per-property `"ssurgo"`/`"solus"`/`"posterior"` disk
caches** — so a later single-property
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
for the same AOI/property/window is a cache hit. Every leaf therefore
shares one draw set, so (unlike independent
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
calls) the properties’ `NA` masks are mutually consistent. The
per-window draws are released as each window finishes.

#### 17. `build_cache_key()` / `CACHE_TTL_SECONDS` (exported)

**Purpose**: Build a deterministic, filename-safe cache key for one
AOI/property/depth-window/kind combination, and the default cache
max-age (30 days) used throughout the pipeline.

**Parameters**:

``` r

build_cache_key(aoi_vect, id, top_depth, bottom_depth, kind)
# aoi_vect               - a terra::SpatVector (single-feature AOI)
# id                     - a property id or composition-group name (e.g. "ph", "texture")
# top_depth, bottom_depth - numeric depth bounds in cm
# kind                   - a short string distinguishing what's cached for this key:
#                          "ssurgo", "solus", "texture_group", "texture_group_raw_draws",
#                          "posterior", "posterior_raw_draws", "mukey_grid", "ssurgo_tabular"

CACHE_TTL_SECONDS  # = 30 * 24 * 3600 (30 days)
```

**Returns**: A character string, safe for use as a filename.

**Behavior**: Extracts the AOI’s WKT geometry
(`terra::geom(aoi_vect, wkt = TRUE)[1]` — the first geometry only),
hashes it via
[`digest::digest()`](https://eddelbuettel.github.io/digest/man/digest.html),
and concatenates a `"raster_"` prefix, the internal
`CACHE_SCHEMA_VERSION` (bumped when code changes alter cached results),
the first 12 hash characters, `id`, `top_depth`, `bottom_depth`, and
`kind`, then sanitizes any character outside `[A-Za-z0-9_-]` to an
underscore. The CRS and options such as `resampling` are not part of the
key. Two internal wrappers give depth-independent keys (fixed sentinel
depths `0`, `0`):
[`mukey_grid_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/mukey_grid_cache_key.md)
(id `"mukey"`, kind `"mukey_grid"`) and
[`ssurgo_tabular_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/ssurgo_tabular_cache_key.md)
(id and kind `"ssurgo_tabular"`).

#### 18. `cache_get()` / `cache_set()` (exported) and the cache helpers (internal)

**Purpose**: Retrieve/store a cached value by key, under
`tools::R_user_dir("soilSIM", "cache")` (the standard R \>= 4.0
per-package cache location, `raster_cache_dir()`) — the general
disk-cache mechanism every adapter and orchestrator above uses (also
[`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md)
in `R/core-simulation.R`).

**Parameters**:

``` r

cache_get(key, ttl_seconds = CACHE_TTL_SECONDS)
# key         - a cache key from build_cache_key()
# ttl_seconds - maximum cache age in seconds before a hit is treated as stale

cache_set(key, kind, value)
# key   - a cache key from build_cache_key()
# kind  - unused; documents intent at call sites. The value is stored keyed only by key, since
#         build_cache_key() already encodes kind
# value - the R object to cache (anything saveRDS() can serialize)
```

**Returns**:
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)
returns the cached value, or `NULL` on a cache miss/stale entry/read
failure.
[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
returns `TRUE` on success, `FALSE` on a write failure.

**Behavior**:
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)
checks file existence, computes age from
[`file.mtime()`](https://rdrr.io/r/base/file.info.html), returns `NULL`
if stale or missing, otherwise
[`readRDS()`](https://rspatial.github.io/terra/reference/serialize.html)s
(wrapped in `tryCatch`).
[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
creates the cache directory if needed and
[`saveRDS()`](https://rspatial.github.io/terra/reference/serialize.html)s
the value (wrapped in `tryCatch`) — see Known Limitations for the
`SpatRaster` wrap/unwrap caveat that both functions’ callers must
handle. Expiry is TTL-only; there is no purge function (delete the files
to force a refresh). Neither function checks the shape of the value.

Internal helpers make cache hits safe to use: -
[`wrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)
/
[`unwrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md):
[`terra::wrap()`](https://rspatial.github.io/terra/reference/wrap.html)/[`terra::unwrap()`](https://rspatial.github.io/terra/reference/wrap.html)
every raster in a `list(values=, probs=)` percentile list. -
[`is_valid_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/is_valid_percentile_list.md)
/ `cache_get_valid_percentiles(key, ttl_seconds)`: read + unwrap +
validate (non-empty `values` of `SpatRaster`s; finite `probs` in \[0,
1\] of the same length). A malformed or unreadable hit returns `NULL`
and is treated as a plain cache miss — otherwise a corrupt entry would
surface far away as an obscure error inside
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md)/[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md). -
[`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)
/
[`unwrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)
(the latter exported): recursively wrap/unwrap every `SpatRaster` in an
arbitrarily nested list — used for whole fusion results (group results,
posteriors). -
[`is_valid_group_result()`](https://jjmaynard.github.io/soilSIM/reference/is_valid_group_result.md)
/ `cache_get_valid_group_result(key, member_ids, ttl_seconds)`: the
group counterpart (a list containing every member id, each with
non-`NULL` `posterior` and `dist`).

### SSURGO adapter (adapter-ssurgo-simulate.R)

Exported:
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md),
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
`SSURGO_SIM_PROPERTY_COLUMNS`,
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md).
Everything else in this file is internal.

#### 19. `fetch_ssurgo_mukey_raster()`

**Purpose**: Fetch a categorical (factor) raster of SSURGO map unit keys
covering an AOI — the first step of the SSURGO prior pipeline.

**Parameters**:

``` r

fetch_ssurgo_mukey_raster(aoi_vect)
# aoi_vect - a terra::SpatVector (projected, e.g. EPSG:5070) - the AOI footprint itself, not
#            widened to its bounding box
```

**Returns**: A single-layer, categorical
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
named `"mukey"`, or `NULL` if the grid fetch returns nothing.

**Behavior**: Checks the disk cache first
([`mukey_grid_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/mukey_grid_cache_key.md),
kind `"mukey_grid"`, unwrapped with
[`terra::unwrap()`](https://rspatial.github.io/terra/reference/wrap.html));
on a miss it issues exactly one network call,
`soilDB::mukey.wcs(aoi = aoi_vect, db = "gssurgo")`, whose cell values
already are the mukey codes (no separate polygon fetch or rasterize step
exists). The layer is named `"mukey"`, cast to a factor with
[`terra::as.factor()`](https://rspatial.github.io/terra/reference/is.bool.html),
wrapped and cached, and returned. Repeated calls for the same AOI,
across separate top-level calls, therefore make no network request.

#### 20. `infill_ssurgo_data()` (internal)

**Purpose**: Infill missing values across the standard SSURGO property
set for one horizon data frame.

**Parameters**:

``` r

infill_ssurgo_data(df, water_retention_method = c("saxton_rawls", "generic"))
# df                    - a horizon data frame, as returned by download_ssurgo_tabular()
# water_retention_method - how to fill wthirdbar/wfifteenbar gaps (see Behavior)
```

**Returns**: `df` with missing values infilled where possible.

**Behavior**: A thin wrapper around
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)
(the single infilling orchestrator - see
`docs/01_data_acquisition_processing.md`), restricting it to whichever
of the standard SSURGO property set
(`sandtotal`/`claytotal`/`silttotal`/`dbovendry`/
`om`/`rfv`/`wthirdbar`/`wfifteenbar`/`ph1to1h2o`/`cec7`/`caco3`/`ec`/`ecec`/`gypsum`/`sar`)
has a `<name>_r` column in `df`, and passing `water_retention_method`
through. That orchestrator runs three phases - foundation
(texture/BD/OM/RFV), water retention (Saxton-Rawls pedotransfer where
texture + BD allow, `overwrite = FALSE`; generic hierarchy for the rest
or under `water_retention_method = "generic"`), then the remaining
chemical properties - each property going through
[`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md)’s
six-strategy hierarchy. Organic horizons are infilled with
organic-appropriate estimates (see the depth datum section).

#### 21. `maybe_adjust_soil_data_depth_trend()` / `adjust_one_cokey_depth_trend()` (internal)

**Purpose**: Apply depth-trend GP (Gaussian process) /
vertical-correlation adjustment per cokey, guarded by whether the
`GPfit` package is installed. This is the dominant cost of the
simulation.

**Parameters**:

``` r

maybe_adjust_soil_data_depth_trend(sim_long, properties, min_depths = 2,
                                   parallel = FALSE, n_cores = NULL, config = NULL, seed = NULL)
# sim_long   - long-format simulated data with cokey, hzdept_r, and property columns
# properties - character vector of property column names to adjust
# min_depths - minimum distinct depths required to attempt GP fitting (default 2)
# parallel, n_cores - process cokeys across future::multisession workers (default sequential)
# config     - optional Monte Carlo config; config$monte_carlo$vertical_correlation_method
#              ("joint_copula" default | "gp_quantile_retrofit") is read downstream
# seed       - optional integer used as future.seed on the parallel path
adjust_one_cokey_depth_trend(cokey_data, properties, min_depths, config = NULL)
```

**Returns**: `sim_long`, depth-trend-adjusted where possible.

**Behavior**: Warns and returns `sim_long` unchanged if `GPfit` isn’t
installed. Otherwise, per cokey with at least `min_depths` distinct
non-`NA` depths,
[`adjust_one_cokey_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/adjust_one_cokey_depth_trend.md)
applies `R/core-gp.R`’s
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
(which fits its own local GP per property from that cokey’s own
within-simulation depth trend — no pre-supplied GP models needed);
cokeys below the threshold pass through unadjusted. Sequential mode uses
`dplyr::group_by(cokey) |> group_modify()`; parallel mode uses
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
(`R/parallel.R`) with parallel-safe RNG streams (`future_seed = TRUE`,
or `seed`) and falls back to a sequential `lapply` if the parallel setup
errors.

#### 22. `aggregate_depth_window_by_replicate()` (internal)

**Purpose**: Collapse long-format simulated property data down to one
thickness-weighted mean row per replicate, over a requested depth
window.

**Parameters**:

``` r

aggregate_depth_window_by_replicate(sim_long, top_depth, bottom_depth, property_cols,
                                     replicate_cols = c("mukey", "cokey", "simulation_number"))
# sim_long                - long-format simulated data with hzdept_r/hzdepb_r and replicate_cols
# top_depth, bottom_depth - numeric depth window bounds in cm (from the true ground surface)
# property_cols           - character vector of property columns to aggregate
# replicate_cols          - columns identifying one replicate
```

**Returns**: One row per replicate that overlaps the window, with
`top`/`bottom` set to the requested window and each property column
replaced by its overlap-weighted mean (replicates with no overlap yield
no row).

**Behavior**: Computes each horizon’s overlap with
`[top_depth, bottom_depth]` as
`pmax(0, pmin(hzdepb_r, bottom_depth) - pmax(hzdept_r, top_depth))`,
drops zero-overlap horizons, and for each `replicate_cols` group takes
`stats::weighted.mean(na.rm = TRUE)` of every property column weighted
by that overlap.

#### 23. `property_to_sim_column()` and `normalize_requested_properties()`

**Purpose**: Map a caller-facing property id to
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)’s
output column name
([`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
exported), and normalize a mixed-vocabulary property vector to the
simulator’s parameter names
([`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md),
internal).

**Parameters**:

``` r

property_to_sim_column(property_id)
# property_id - one of "ph"/"ph1to1h2o", "bulk_density"/"dbovendry", "soc"/"om", "cec"/"cec7",
#               "clay"/"claytotal"/"clay_total", "sand"/"sandtotal"/"sand_total",
#               "silt"/"silttotal"/"silt_total", "rock_fragments"/"rfv"/"fragvol",
#               "wthirdbar"/"water_retention_third_bar"/"wr_3b", "wfifteenbar"/"water_retention_15_bar"/"wr_15b",
#               "caco3", "ec", "ecec", "gypsum", "sar"

normalize_requested_properties(requested_properties)
# NULL, or a character vector in any of those vocabularies (or simulate_cokey_generalized()'s param names)
```

**Returns**:
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md):
the column name (e.g. `"clay"` -\> `"clay_total"`, `"om"` -\> `"soc"`);
[`stop()`](https://rdrr.io/r/base/stop.html)s on an unrecognized id.
[`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md):
`NULL` (`NULL` in = “simulate everything”), or a de-duplicated subset of
`c("db","wr_3b","wr_15b","ilr1","ilr2","rfv","ph","cec","soc", "caco3","ec","ecec","gypsum","sar")`
in that order; total and idempotent.

**Behavior**:
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md)
is a fixed lookup table (`ph`, `bulk_density -> db`, `soc`, `cec`,
`clay -> clay_total`, `sand -> sand_total`, `silt -> silt_total`,
`rock_fragments -> rfv`, `wthirdbar -> wr_3b`, `wfifteenbar -> wr_15b`,
and `caco3`/`ec`/`ecec`/`gypsum`/`sar` mapping to themselves — for those
5 the SOLUS variable name, the SSURGO chorizon column stem, and the id
are all identical spellings). Water-retention ids map even though
SOLUS100 publishes no water-retention variable (they can be simulated
and read from draws but not fused).
[`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md)
treats texture as an all-or-nothing unit: any of sand/silt/clay (any
spelling) or `ilr1`/`ilr2` pulls in BOTH ILR axes, because
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
derives them jointly from one sand+silt+clay draw.

#### 24. `simulate_ssurgo_mapunit_draws()` (exported)

**Purpose**: Orchestrate the full SSURGO Monte Carlo pipeline for one
AOI/depth window — fetch tabular SSURGO data, infill, simulate, adjust,
and aggregate — producing the replicate-level draws that
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md)/[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md)
summarize into percentile rasters.

**Parameters**:

``` r

simulate_ssurgo_mapunit_draws(aoi_vect, top_depth, bottom_depth, n_mc = 1000,
                              parallel = FALSE, n_cores = NULL, config = NULL,
                              mukey_raster = NULL, depth_windows = NULL,
                              requested_properties = NULL, seed = NULL)
# aoi_vect                 - a terra::SpatVector AOI
# top_depth, bottom_depth  - numeric depth window bounds in cm (ignored when depth_windows is given)
# n_mc                     - number of triangular draws simulate_component_composition() uses per
#                            component (default 1000)
# parallel, n_cores        - parallel depth-trend GP fitting (see #21)
# config                   - optional Monte Carlo config; config$monte_carlo$vertical_correlation_method
#                            ("joint_copula" default, or "gp_quantile_retrofit")
# mukey_raster             - optional already-fetched mukey raster for this AOI, reused by the tabular
#                            fetch instead of a second soilDB::mukey.wcs() call (only used on a
#                            "ssurgo_tabular" cache miss)
# depth_windows            - optional list of c(top, bottom) pairs; simulate once, aggregate per
#                            window, return a named list of data frames (top_depth/bottom_depth
#                            then just give the overall span)
# requested_properties     - NULL simulates every property; otherwise a vector (any
#                            vocabulary normalize_requested_properties() accepts) restricting the
#                            simulation - the per-cokey depth-trend GP fit then runs once per kept
#                            property. Ignored (with a warning) under
#                            vertical_correlation_method = "gp_quantile_retrofit", which is not
#                            subset-invariant
# seed                     - optional integer for opt-in determinism (NULL = stochastic);
#                            set.seed(seed) once up front + future.seed on the parallel
#                            depth-trend path. Conditional on unchanged upstream SSURGO data, and
#                            does not make a requested_properties subset bit-identical to a full run
```

**Returns**: A data frame, one row per
`mukey`/`cokey`/`simulation_number` replicate, with simulated property
columns aggregated over the depth window plus `top`/`bottom` — or a
named list (names `"<top>-<bottom>"`) of such data frames when
`depth_windows` is supplied — or `NULL` if the tabular fetch or the
simulation yields nothing.

**Behavior**: Reprojects `aoi_vect` to EPSG:4326 first
([`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)’s
`aoi_wkt` argument is hardcoded to assume lon/lat, regardless of
`aoi_vect`’s actual CRS — extracting WKT directly from an
already-projected AOI, e.g. EPSG:5070, would silently mislabel meter
coordinates as degrees). Checks a `"ssurgo_tabular"`-kind disk cache
first, keyed by **AOI alone** via
[`ssurgo_tabular_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/ssurgo_tabular_cache_key.md)
([`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
takes no depth-window argument and fetches every horizon for every AOI
mukey, so one AOI’s tabular download is shared across every depth
window/call requested for it); on a miss, calls
`R/adapter-ssurgo-acquire.R`’s
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
and unwraps its `$ssurgo_data`, caching that data frame directly (no
[`wrap()`](https://rspatial.github.io/terra/reference/wrap.html) needed
— it’s tabular, not a raster). Then:
[`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md);
a warning if any `hzdept_r` is negative; **organic (O) horizons are kept
at their true depth** (there is no
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
step — see the depth datum section); `genhz` via
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md);
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
(OSD-derived `bound_sd` so the vertical-correlation depth kernel can
gate at real horizon discontinuities; `NA` = no gating if the OSD lookup
fails); component composition via
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
with `sim_comppct` left-joined back onto the horizons by `cokey`;
per-genhz correlation matrices built once via
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
over the full 14-name `param_order` vocabulary from the KSSL reference
matrices
([`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)/[`.kssl_texture_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_texture_matrices.md),
built into `R/sysdata.rda`, not re-read at runtime; the 5 chemistry
properties have no KSSL entry and are added as identity,
i.e. uncorrelated); per unique `cokey`,
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
(wrapped in `tryCatch`, skipping and messaging on a per-cokey failure,
passing `requested_properties` through so each call only draws the kept
subset) and
[`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html)
of all results (a cokey lacking texture columns cannot drop the rest);
then
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md)
over whichever of `SSURGO_SIM_PROPERTY_COLUMNS` came back; and finally
aggregation to the requested depth window(s) via
[`aggregate_depth_window_by_replicate()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_depth_window_by_replicate.md).
The simulated output itself is never disk-cached: every call
re-simulates.

#### 25. `SSURGO_SIM_PROPERTY_COLUMNS` (exported)

**Purpose**: The fixed set of simulated property column names this
pipeline aggregates/adjusts.

**Value**:
`c("db", "wr_3b", "wr_15b", "rfv", "ph", "cec", "soc", "sand_total", "silt_total", "clay_total", "caco3", "ec", "ecec", "gypsum", "sar")`
(15 names); the default `properties` of
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md).

**Note on `soc`**: SSURGO’s `chorizon` table reports organic matter
(`om_l/_r/_h`), not organic carbon.
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
converts it to an estimated SOC value (`om * OM_TO_SOC_FACTOR`, the Van
Bemmelen factor, `1/1.724`) before it enters the correlated draw, so
this `soc` column - and everything fused against SOLUS100’s real `soc`
variable via `solus_variable = "soc"` - is SOC-scale, not raw OM. The
KSSL reference correlation matrix’s `soc` correlations were fit on OM
data (correlation is invariant under a linear rescale of one variable) -
treat those *correlations* as an OM-based approximation, but the
simulated *values* as genuine SOC estimates.

**Note on `rfv`**: rock-fragment volume is fetched by the default SSURGO
query and, for horizons with zero `chfrags` rows (genuinely 0%
fragments), is recorded as 0 rather than infilled to a fabricated
non-zero value, so `fetch_ssurgo_percentiles(aoi, "rfv", ...)` and this
pipeline return real rock-fragment data.

**Note on the 5 chemistry properties
(`caco3`/`ec`/`ecec`/`gypsum`/`sar`)**: SSURGO chorizon column names
confirmed against a real gSSURGO query. They have **no** entry in the
static KSSL reference matrices
([`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)) -
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
builds its per-genhz correlation matrices via
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
(sized to the full `param_order` vocabulary) so these 5 simulate as
*uncorrelated* with everything else (and each other) rather than
erroring; real correlations follow automatically from a future KSSL-data
re-fit (see
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)’s
own docs). SSURGO coverage for these 5 is real but noticeably sparser in
spot-checks (e.g. `ecec` was populated in only ~25% of sampled horizons
for one AOI) - expect more `NA` in their fused output - a SSURGO
data-completeness gap, not a pipeline defect.

#### 26. `rasterize_mukey_percentiles()` (internal)

**Purpose**: Merge a per-mukey percentile-value table onto a mukey
raster, producing one `SpatRaster` per percentile column.

**Parameters**:

``` r

rasterize_mukey_percentiles(mukey_raster, percentile_by_mukey)
# mukey_raster        - a categorical (factor) mukey terra::SpatRaster from
#                       fetch_ssurgo_mukey_raster()
# percentile_by_mukey - a data frame with a mukey column and one column per percentile
#                       (e.g. P05, P25, P50, P75, P95)
```

**Returns**: A named list of single-layer
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s,
one per percentile column.

**Behavior**: Reads the raster’s factor category table
([`terra::cats()`](https://rspatial.github.io/terra/reference/factors.html)),
whose first column is the internal numeric factor ID (must stay first,
since `levels<-` requires it) and whose second column holds the mukey
codes as character. Left-joins
([`dplyr::left_join()`](https://dplyr.tidyverse.org/reference/mutate-joins.html),
deliberately not base
[`merge()`](https://rspatial.github.io/terra/reference/merge.html),
which reorders the join column to the front and would break the “ID must
stay first” requirement) the percentile columns onto that category table
by the mukey column, reassigns `levels(mukey_raster) <- merged`, then
calls
[`terra::catalyze()`](https://rspatial.github.io/terra/reference/catalyze.html)
to expand the categorical raster into one continuous layer per joined
percentile column, returned as a named list.

#### 27. `fetch_ssurgo_percentiles()` — SSURGO prior entry point (exported)

**Purpose**: The top-level SSURGO “prior” entry point: rasterizes map
units, Monte Carlo-simulates the requested property, and returns
per-cell percentile-value rasters in the `list(values=, probs=)` shape
the fusion core expects.

**Parameters**:

``` r

fetch_ssurgo_percentiles(aoi_vect, property_id, top_depth, bottom_depth,
                          probs = c(0.05, 0.25, 0.5, 0.75, 0.95), n_mc = 1000,
                          parallel = FALSE, n_cores = NULL,
                          requested_properties = NULL, seed = NULL)
# aoi_vect                 - a terra::SpatVector AOI
# property_id              - one of property_to_sim_column()'s recognized ids
# top_depth, bottom_depth  - numeric depth window bounds in cm
# probs                    - percentile probabilities to compute
# n_mc                     - number of triangular draws per component (default 1000)
# parallel, n_cores, seed  - passed to simulate_ssurgo_mapunit_draws()
# requested_properties     - NULL means "just property_id" (this function only reads one column
#                            back out), so a bare call simulates only what it needs; pass a vector
#                            to keep extra properties in the shared draws
```

**Returns**:
`list(values = <named list of percentile-value SpatRasters, P05/P25/P50/P75/P95>, probs = probs)`,
or `NULL` if the mukey raster or the Monte Carlo draws are unavailable
for this AOI.

**Behavior**: Calls
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)
(returning `NULL` early if it fails), then
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
for the replicate-level Monte Carlo draws — restricted to
`requested_properties` (defaulting to just `property_id`) — then
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md).
It has no cache of its own; `run_fusion*()` cache its result (kind
`"ssurgo"`).

#### 27b. `percentiles_from_draws()`, `lookup_mukey_draws()`, `lookup_mukey_texture_draws()` (internal)

- **`percentiles_from_draws(mukey_raster, draws, property_id, probs = c(0.05, 0.25, 0.5, 0.75, 0.95))`**:
  the quantile/rasterize half of
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md):
  per mukey [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)
  of the property’s simulated column
  ([`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md)),
  then
  [`rasterize_mukey_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/rasterize_mukey_percentiles.md).
  Returns the same percentile list, or `NULL` if the column is absent
  from `draws`. It lets one shared simulation feed many properties
  ([`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md),
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)).
- **`lookup_mukey_draws(draws, property_id)`**: the raw-draws analogue:
  a named list keyed by mukey (character), each a numeric vector of that
  mukey’s finite simulated values across every cokey/replicate; `NULL`
  if the column is absent. Feeds raw-draws prior fusion.
- **`lookup_mukey_texture_draws(draws)`**: per mukey an `n x 3` matrix
  (`clay_total`, `sand_total`, `silt_total`) of row-aligned triples with
  complete rows only, preserving the joint cross-fraction correlation;
  `NULL` if any texture column is missing.

### SOLUS100 adapter (adapter-solus.R)

Exported:
[`closest_solus_depth_slice()`](https://jjmaynard.github.io/soilSIM/reference/closest_solus_depth_slice.md),
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md),
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
[`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md).
Internal:
[`fetch_solus_low_pred_high_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high_multiproperty.md),
[`fetch_solus_site_level()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_site_level.md),
[`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md),
`SOLUS_RESTRICTION_CENSOR_CM`.

#### 28. `closest_solus_depth_slice()`

**Purpose**: Snap a `[top_depth, bottom_depth]` depth window to the
nearest native SOLUS depth slice, since
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)’s
`depth_slices` are single depth points, not ranges - the simplest
representative-point choice for an otherwise point-based data source.

**Parameters**:

``` r

closest_solus_depth_slice(top_depth, bottom_depth, available_slices = c(0, 5, 15, 30, 60, 100, 150))
# top_depth, bottom_depth - numeric depth window bounds in cm
# available_slices        - native SOLUS depth points to snap to
```

**Returns**: A single numeric value from `available_slices`.

**Behavior**: Computes the window midpoint
`(top_depth + bottom_depth) / 2` and returns whichever
`available_slices` value minimizes `abs(available_slices - midpoint)`.

**Relationship to the fusion pipeline**:
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
uses
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md)
for a trapezoidal depth-average across native slices, so the SOLUS
likelihood and SSURGO prior both represent a window mean. This function
is public API for callers that want a single nearest slice; nothing in
the package calls it.

#### 28b. `solus_depth_window_weights()`

Trapezoidal depth-average weights over the native SOLUS slices spanning
a window: `f(d)` piecewise-linear between slices (`rule = 2` clamp
outside `[0, 150]`), trapezoidal integration over window ends + interior
slices, normalized by window thickness. Returns a named numeric vector
(names = slice depths) summing to 1. Exact for a linear profile (==
midpoint value); reduces SOLUS point predictions to the same estimand
the SSURGO prior side computes via
[`aggregate_depth_window_by_replicate()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_depth_window_by_replicate.md).
A window entirely outside `[0, 150]` falls back to the single nearest
slice; non-finite bounds or `bottom_depth <= top_depth`
[`stop()`](https://rdrr.io/r/base/stop.html).

#### 29. `fetch_solus_low_pred_high()`

**Purpose**: Fetch SOLUS100’s low/prediction/high rasters for one
variable and depth window — the raw three-way fetch underlying
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md).

**Parameters**:

``` r

fetch_solus_low_pred_high(aoi_vect, solus_variable, top_depth, bottom_depth)
# aoi_vect                 - a terra::SpatVector AOI
# solus_variable           - a soilDB::fetchSOLUS()-recognized variable name (e.g. "claytotal",
#                            "dbovendry", "ph1to1h2o"); "awc" is not a fetchSOLUS variable
# top_depth, bottom_depth  - numeric depth window bounds in cm
```

**Returns**: `list(pred=, low=, high=)`, each a single-layer
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
or `NULL` if that output type wasn’t returned for every required slice.

**Behavior**: Computes
`solus_depth_window_weights(top_depth, bottom_depth)`, then calls
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
once per `output_type` (`"prediction"`, `"95% low prediction interval"`,
`"95% high prediction interval"`, each wrapped in `tryCatch` with a
warning on failure) requesting every contributing native slice, then
reduces the returned layers
(`paste0(solus_variable, "_", <slice>, "_cm_", suffix)`, suffixes
`p`/`l`/`h`) to one raster per output type via
`terra::app(stack * weights, "sum", na.rm = FALSE)` — the trapezoidal
depth-average (an `NA` at any contributing slice propagates). `NULL` for
an output type if any required slice layer is missing. The same weights
are applied to the interval bounds, which treats the prediction interval
as perfectly depth-correlated (comonotone) — a mildly conservative,
wider choice for a likelihood.

#### 30. `fetch_solus_percentiles()` — SOLUS likelihood entry point

**Purpose**: The top-level SOLUS “likelihood” entry point.

**Parameters**:

``` r

fetch_solus_percentiles(aoi_vect, solus_variable, top_depth, bottom_depth)
# aoi_vect                 - a terra::SpatVector AOI
# solus_variable           - a soilDB::fetchSOLUS()-recognized variable name
# top_depth, bottom_depth  - numeric depth window bounds in cm
```

**Returns**:
`list(values = list(P025 = <low raster>, P50 = <pred raster>, P975 = <high raster>), probs = c(0.025, 0.5, 0.975))`,
or `NULL` if any of low/pred/high is unavailable.

**Behavior**: Calls
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
and returns `NULL` if any of `pred`/`low`/`high` is missing; otherwise
packages the three rasters directly as the `P025`/`P50`/`P975`
percentile triplet (SOLUS100’s published 95% prediction interval bounds
plus its point prediction), matching the `list(values=, probs=)` shape
every fusion route expects. (When fused against the SSURGO 5-point
prior,
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md)
reinterpolates the SOLUS side onto SSURGO’s 0.05–0.95 probabilities,
since that range is the narrower.)

#### 29b/30b. `fetch_solus_low_pred_high_multiproperty()` (internal) / `fetch_solus_percentiles_multiproperty()` (exported) — batched multi-variable SOLUS fetch

**Purpose**: Batched siblings of \#29/#30 used by
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md).
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
accepts `variables`, `depth_slices`, and `output_type` all as vectors
simultaneously, so every needed variable’s low/prediction/high rasters
for one window can be fetched in **one** `fetchSOLUS()` call instead of
`3 * length(solus_variables)` separate ones.

**Parameters**:

``` r

fetch_solus_low_pred_high_multiproperty(aoi_vect, solus_variables, top_depth, bottom_depth)
fetch_solus_percentiles_multiproperty(aoi_vect, solus_variables, top_depth, bottom_depth)
# solus_variables          - character vector of soilDB::fetchSOLUS()-recognized variable names
# (aoi_vect, top_depth, bottom_depth same as #29/#30)
```

**Returns**: A named list, one entry per `solus_variables` element, in
the same per-variable shape
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
/
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
return (`list(pred=,low=,high=)`, or `list(values=,probs=)` / `NULL`).

**Behavior**: Computes the depth-window weights once (shared across
every variable and output type, since the needed native slices don’t
depend on either), issues **one**
`soilDB::fetchSOLUS(aoi_vect, depth_slices=, variables = solus_variables, output_type = <all three>, grid = TRUE)`
call, then reduces per `(variable, output_type)` exactly as \#29 does. A
single `fetchSOLUS()` error fails the whole batch (every variable’s
entry becomes `list(pred=NULL,low=NULL,high=NULL)`, with a
[`warning()`](https://rdrr.io/r/base/warning.html) — callers fall back
to the scalar path, as
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)’s
per-variable SOLUS memo does); a missing layer for just one
`(variable, output_type)` combo within an otherwise-successful response
only nulls that one piece, with its own
[`warning()`](https://rdrr.io/r/base/warning.html) naming it. The scalar
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
/
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
(#29/#30) remain what single-property
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
uses.

### Per-pixel ensemble bridge (core-fusion.R, adapter-ssurgo-simulate.R)

Wires the fused posterior back into the modelling framework as a
**per-pixel** product, without touching either existing pipeline.
Exported:
[`remarginalize_ensemble_to_posterior()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_ensemble_to_posterior.md),
[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md).
Internal:
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md),
[`zonal_distribution_from_posterior()`](https://jjmaynard.github.io/soilSIM/reference/zonal_distribution_from_posterior.md),
[`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md),
[`invert_posterior_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/invert_posterior_cdf_raster.md),
[`posterior_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/posterior_percentile_probs.md),
`.awc_block()`.

#### 31. `extract_mukey_joint_ensemble()` *(adapter-ssurgo-simulate.R, internal)*

``` r

extract_mukey_joint_ensemble(aoi_vect, depth_windows, n_mc = 1000, parallel = FALSE, n_cores = NULL,
                             config = NULL, mukey_raster = NULL, draws_by_window = NULL,
                             properties = SSURGO_SIM_PROPERTY_COLUMNS,
                             requested_properties = NULL, seed = NULL)
```

Runs `simulate_ssurgo_mapunit_draws(depth_windows=)` once and returns,
per mukey, the retained bag of **joint** multivariate realizations as
`[n_replicate x n_property]` matrices, one per depth window, row-aligned
on `(cokey, simulation_number)` so cross-property and cross-window rank
structure is preserved (a replicate with no overlap in some window is
dropped from that mukey). The multi-property / multi-window analogue of
[`lookup_mukey_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_draws.md).
Takes `properties` (which columns to keep) and, separately,
`requested_properties` (which properties the simulation itself draws —
defaulting to `properties`, so a call restricted to the Saxton-Rawls
inputs does not pay for the properties it will discard).
`draws_by_window` supplies a pre-computed simulation (then `aoi_vect`,
`n_mc`, `parallel`, `n_cores`, `config` are unused). `depth_windows`
must be a non-empty list of `c(top, bottom)` pairs with `bottom > top`.
Returns
`list(by_mukey = <named list keyed by mukey code, each list(windows = <named list of matrices>, replicate_key = data.frame(cokey, simulation_number))>, properties =, depth_windows =, window_names =, mukey_raster =)`,
or `NULL` if the simulation fails or no mukey has a replicate spanning
every window.

#### 32. `remarginalize_ensemble_to_posterior()` (exported)

``` r

remarginalize_ensemble_to_posterior(mukey_ensemble, posterior_by_property_window, n_out = 250,
                                    summarize = TRUE, probs = c(0.05, 0.25, 0.5, 0.75, 0.95))
```

Rank-preserving marginal transform: for each property x window (present
in both inputs), `v_new = F_post^-1(F_prior(v_r))` where `F_prior` is
the mukey ensemble’s empirical CDF (average ranks, `(rank - 0.5) / n`,
`NA` kept as `NA`) and `F_post` the pixel’s fused posterior
(piecewise-linear on its percentile knots, `rule = 2`; by default 9
knots). One
[`terra::subst()`](https://rspatial.github.io/terra/reference/subst.html)
builds the `n_kept`-layer per-cell `u` stack; one
[`invert_posterior_cdf_raster()`](https://jjmaynard.github.io/soilSIM/reference/invert_posterior_cdf_raster.md)
call inverts it in a fixed `~4*(k-1)` terra ops regardless of `n_out`.
`n_kept = min(n_out, smallest replicate count across all mukeys and windows)`,
one count for everything, so realization `r` is the same source draw
everywhere. Each realization keeps its rank in every property and
window, so the ensemble’s empirical copula carries over; only the
marginals become the posterior. `posterior_by_property_window` is
`[[property]][[window]]` of
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)-style
posteriors (each `list(percentiles = , ...)`,
e.g. `run_fusion_multiproperty(simplify = TRUE)` output). Returns, with
`summarize = TRUE` (default),
`list(percentiles = [[property]][[window]] = <named list of P.. SpatRasters>)`,
else
`list(ensemble = [[property]][[window]] = <n_kept-layer SpatRaster>)`,
plus `properties`, `window_names`, `n_out`, `n_kept`.

**Approximations**: copula stays mukey-level; within-window vertical
shape from the source realization; comppct weighting stays mukey-level.

#### 33. `zonal_distribution_from_posterior()` *(internal)*

`zonal_distribution_from_posterior(posterior, mukey_raster, probs = c(0.05, 0.5, 0.95))`:
percentile-only
[`terra::zonal()`](https://rspatial.github.io/terra/reference/zonal.html)
(mean) reduction of a posterior to per-mukey `c(low =, rep =, high =)`
(the shape `fuse_observed_data_into_priors(observed_data_by_mukey=)`
accepts); every `probs` value must be an exact posterior percentile. No
point-estimate path. It is the mukey-collapsed comparison arm for the
per-pixel path. A benchmark of per-pixel versus zonal within-map-unit
spread found the ratio is property-dependent (clay about 0.01, pH 0.04,
SOC 0.13, bulk density 0.42), so the per-pixel path is the primary
product and this function stays internal.

#### 34. `remarginalize_awc()` (exported)

``` r

remarginalize_awc(mukey_ensemble, posterior_by_property_window,
                  method = c("saxton_rawls", "direct"), n_out = 250,
                  probs = c(0.05, 0.25, 0.5, 0.75, 0.95), rock_fragment = TRUE,
                  soc_to_om = 1.724, tile_rows = NULL, restriction_depth = NULL)
```

Per-pixel available water capacity from the re-marginalized stacks, per
realization, then per-pixel percentiles, clamped at 0. Does **not** use
[`compute_aws()`](https://jjmaynard.github.io/soilSIM/reference/compute_aws.md)
(ROSETTA network POST + own MC - can’t run per pixel). Returns
`list(awc_cm = <named list of P.. SpatRasters>, n_kept =, windows_used =, n_tiles =)`.

- `method = "saxton_rawls"` (**default**): `fetchSOLUS()` publishes no
  water-retention variable, so `wr_3b`/`wr_15b` are not fusable. Instead
  the fusable `sand_total`/`silt_total`/`clay_total`/`db` (+ optional
  `soc`, `rfv`) are re-marginalized, then
  [`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md)
  (a `terra`-native vectorized version of
  [`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md))
  derives field capacity / wilting point per (pixel, realization).
  `AWC = sum_windows (fc - wp)/100 * thickness`. `soc` is converted to
  organic matter with `soc_to_om` (default 1.724); a missing `soc`/`rfv`
  posterior defaults to 2% OM / 0% rock fragments;
  `rock_fragment = FALSE` ignores `rfv`.
- `method = "direct"`:
  `(wr_3b - wr_15b)/100 * thickness * (1 - rfv/100)`, for a caller with
  a non-SOLUS water-retention likelihood (`wr_3b`/`wr_15b` posteriors
  required).

`tile_rows =` processes the AOI in row-strips for bounded memory,
numerically identical to the whole-grid run.

**`restriction_depth =`** — optional bedrock/restriction-depth
truncation. `NULL` (default): each window uses its full nominal
`thickness = bottom - top` regardless of bedrock, which is physically
wrong for shallow soils (SOLUS predicts every property at every depth
even where bedrock is shallower). When supplied (a single-layer
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of restriction depth in cm - typically
`fetch_solus_restriction_depth(aoi_vect)`), it is resampled once
(bilinear) onto the working grid, `NA` cells are recoded to `Inf` (no
evidence -\> don’t truncate), and each window’s thickness becomes the
per-pixel **effective** thickness
`pmax(0, pmin(bottom, restriction_depth) - top)` — via
`terra::clamp(restriction_depth, upper = bottom)` then
`terra::clamp(... - top, lower = 0)`. A window entirely above the
restriction keeps full thickness; one straddling it gets partial credit;
one entirely below contributes exactly **0**, not `NA` (`NA` would
incorrectly blank the whole pixel’s AWC, including valid shallower
windows, rather than just that one window’s contribution). The
single-layer effective-thickness raster is recycled across the
multi-layer `fc`/`wp` realization stack by `terra`’s own arithmetic
recycling.

#### 34b. `fetch_solus_site_level()` / `fetch_solus_restriction_depth()` *(adapter-solus.R, internal)*

**Purpose**: Fetch a SOLUS100 **site-level** (depth-independent)
variable - `anylithicdpt` (depth to bedrock) / `resdept` (depth to
restriction) are the two relevant ones - requested via `fetchSOLUS()`’s
special `depth_slices = "all"`, and turn it into the censoring-guarded
`restriction_depth` raster
[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md)
consumes.

**`fetch_solus_site_level(aoi_vect, variable, output_types = c("prediction", "95% low prediction interval", "95% high prediction interval"))`**:
one `fetchSOLUS(depth_slices = "all", ...)` call, parses the
`<variable>_all_cm_<p|l|h>` layer-naming convention. Returns
`list(pred=, low=, high=)` (deliberately not built on
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
which only applies to numeric depth slices).

**`SOLUS_RESTRICTION_CENSOR_CM <- 201`**: both `anylithicdpt` and
`resdept` are right-censored at 201 cm in SOLUS100’s own training data
(per gSSURGO convention, SOLUS100 methodology section 2.1.3) - a
predicted value at/above this point means “no restriction detected
within the training range,” not a literal depth.

**`fetch_solus_restriction_depth(aoi_vect, variable = "anylithicdpt")`**:
calls
[`fetch_solus_site_level()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_site_level.md)
for the prediction only, then recodes every cell
`>= SOLUS_RESTRICTION_CENSOR_CM` to `Inf` (never truncates). Default
`"anylithicdpt"` - trained (per SOLUS100’s own methodology) only on
`reskind %in% c("Lithic bedrock", "Paralithic bedrock")` records, so
it’s hard-bedrock-specific **by construction** - no separate SSURGO-side
hard/soft classifier is needed, since SOLUS already encodes that split
across its two site-level variables. `"resdept"` is trained on *every*
restriction record regardless of kind (fragipans, duripans, petrocalcic,
etc. included) - offered as a broader, more conservative (more
truncation-prone) non-default alternative. Returns `NULL` if the
prediction fetch fails.

#### 35. `saxton_rawls_raster()` *(internal)*

The vectorized `terra`-native counterpart of
[`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md)
(`R/adapter-ssurgo-infill.R`) - identical equations and clamps (both
call the shared `.saxton_rawls_gravimetric()` coefficient core; the
texture is renormalized to 100 when `|sand+silt+clay-100| > 5`, and
`wp >= fc` is replaced by `0.6 * fc`), but every operation is a `terra`
`Arith`/`Math`/`clamp`/`ifel`, so it runs on a whole multi-layer
realization stack in one pass. Signature
`saxton_rawls_raster(sand, clay, silt, db, rfv, om)`; returns
`list(fc =, wp =)` volumetric % rasters.

#### 36. Remaining internal helpers of the fusion core

- `percentile_index(probs)` / `percentile_interior(probs)`: locate the
  low/median/high indices (tails = smallest and largest interior
  probability other than 0.5) and the interior (0 \< p \< 1) percentile
  subset used by the metalog fit.
- `qnorm_percentiles_raster(mu, sigma, posterior_probs)` /
  `closed_form_percentiles_raster(param1, param2, qfun, posterior_probs)`:
  analytic percentile rasters (raster arithmetic for Normal; one
  [`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
  pass with a vectorized `qbeta`/`qgamma`/`qlnorm` call for the others).
- `mukey_draws_closed_form_fit_raster(mukey_raster, mukey_draws, family, bounds)`
  / `mukey_draws_percentiles_raster(mukey_raster, mukey_draws, probs)`:
  per-unique-mukey family fit / empirical percentiles from the real
  draws, broadcast with `terra::subst(others = NA_real_)`. The cost
  scales with mukey count, not cell count; `others = NA_real_` is
  essential (otherwise an uncovered cell keeps its raw mukey code as if
  it were a fitted parameter).
- `metalog_moments_raster(fit, infeasible_r, full_value_rasters, full_probs, bounds, boundedness, p_grid)`:
  mean/sd of a metalog by quadrature over its quantile function;
  infeasible cells use the Normal fit of the percentile triplet. Less
  validated than the rest (see Known Limitations).
- `FUSE_GENERAL_KDE_DEFAULT_GRID_RESOLUTION` (0.1: coarser than
  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)’s
  0.01, ~2.4x faster with negligible accuracy loss),
  `FUSE_GENERAL_KDE_RAW_DRAWS_WINSORIZE_PROBS` (`c(0.01, 0.99)`),
  `FUSE_POSTERIOR_DEFAULT_PROBS`
  (`c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)`; richer
  than the 5-point SSURGO/SOLUS input convention because tail resolution
  is what risk analyses need).
- `posterior_percentile_probs(posterior)`: parses `"P<pct>"` layer names
  into ascending probabilities;
  `invert_posterior_cdf_raster(pct, post_probs, u_ras)`:
  piecewise-linear inverse of the posterior CDF for a (multi-layer)
  probability raster, `NA` where `u` is `NA`; `.awc_block()`: the
  one-block (whole-grid) AWC core that
  [`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md)
  calls directly or once per row strip.

### Statistical structure of the per-pixel bridge — and how to read the uncertainty

The bridge is a **rank-preserving re-marginalization** of a single joint
Monte Carlo ensemble, not an independent per-property resample.
Understanding that is what makes the per-pixel AWC (or per-pixel
property percentiles) interpretable as a genuine probability
distribution.

**1. One joint source ensemble.**
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md)
runs the SSURGO Monte Carlo **once**.
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
draws every property jointly under the KSSL correlation matrices; the
joint-copula vertical-correlation step runs down each simulated profile;
the result is aggregated to the requested depth windows
**row-aligned** - realization `r` in window `0-5` and realization `r` in
window `5-15` are the *same* simulated profile. So the source ensemble
carries (a) cross-property correlation within each window and (b)
vertical correlation of each property across windows.

**2. A single realization index threads through the transform.**
[`remarginalize_ensemble_to_posterior()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_ensemble_to_posterior.md)
computes, for realization `r`, property `p`, window `w`:
`u = (rank of r in the source ensemble for (p, w) - 0.5) / n`, then
`v_new = F_posterior^-1(u)` at each pixel. The **same index `r`** is
used for every property and every window (`n_kept` is one count across
all mukeys and windows). Realization `r` therefore keeps its rank
position everywhere, so the transformed ensemble preserves the source’s
**Spearman** cross-property correlation *within* a window and vertical
correlation *across* windows. Only the marginals change - each becomes
that pixel’s SSURGO x SOLUS fused posterior. (Pinned by a unit test:
transformed-ensemble Spearman `cor` between two properties equals the
source’s to `1e-6`.)

**3. Derived quantities are computed per realization, then combined.**
`remarginalize_awc(method = "saxton_rawls")` takes, for realization `r`
/ pixel `c` / window `w`, the jointly-consistent
`(sand_r, clay_r, silt_r, db_r, om_r, rfv_r)` -\>
[`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md)
-\> `(fc_r, wp_r)`, then
`AWC_r = sum_windows (fc_r - wp_r)/100 * thickness_w` (summed over
windows for the **same** realization, so shallow and deep contributions
are vertically consistent). The result is an `n_kept`-layer AWC raster;
[`terra::quantile()`](https://rspatial.github.io/terra/reference/quantile.html)
per pixel gives the AWC probability distribution (P5..P95) -\> the
per-pixel uncertainty band.

**What the uncertainty band does and does not include:**

| Aspect | Treatment |
|----|----|
| Cross-property & cross-depth **dependence** | The SSURGO tabular copula (KSSL + joint-copula vertical correlation), **held fixed**. SOLUS carries no joint information - only independent per-property, per-depth point predictions - so there is no fused joint structure to use. |
| Correlation type preserved | **Rank (Spearman)**, not linear (Pearson). “Wet stays wet”, “high-clay stays high-clay” is exact; Pearson structure is approximate if a marginal shifts substantially under fusion. |
| **Marginal** uncertainty of each input property | The full SSURGO x SOLUS fused posterior spread, per pixel, propagated through Saxton-Rawls. |
| Pedotransfer-function error | **Not propagated.** Saxton-Rawls is applied deterministically per realization; the +/-15% `_l`/`_h` band [`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md) returns is not used. |
| Sub-mukey variation in the **dependence** structure | None - every pixel in a mukey shares the source ensemble (same copula, same rank ordering); only the fused marginals vary pixel-to-pixel. |
| Texture compositional closure | Independent re-marginalization can leave `sand + silt + clay != 100`; [`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md) renormalizes to 100 when off by more than 5 (the equations use only the sand and clay fractions). |

In short: the per-pixel AWC distribution reflects **SOLUS-fused marginal
uncertainty threaded through the SSURGO tabular copula**, not a fully
re-estimated joint posterior and not pedotransfer-model error.

## Internal Connections

                                       AOI (terra::SpatVector, e.g. EPSG:5070)
                                                      |
                        +-----------------------------+-----------------------------+
                        |                                                           |
                        v                                                           v
       SSURGO adapter (adapter-ssurgo-simulate.R)                        SOLUS100 adapter (adapter-solus.R)
       fetch_ssurgo_mukey_raster()   [cache kind "mukey_grid"]      fetch_solus_percentiles()
         -> soilDB::mukey.wcs()                                        -> fetch_solus_low_pred_high()
       simulate_ssurgo_mapunit_draws()                                     -> solus_depth_window_weights()
         -> download_ssurgo_tabular() [R/adapter-ssurgo-acquire.R,         -> soilDB::fetchSOLUS() x3
            cached, kind "ssurgo_tabular", keyed by AOI alone]                (low / pred / high)
         -> infill_ssurgo_data() -> classify_genhz()                     -> list(values=list(P025,P50,P975),
         -> attach_osd_boundary_distinctness()                                 probs=c(.025,.5,.975))
         -> simulate_component_composition() [R/core-simulation.R]    (fetch_solus_percentiles_multiproperty():
         -> simulate_cokey_generalized() [R/core-simulation.R]         one fetchSOLUS() call per window,
         -> maybe_adjust_soil_data_depth_trend()                       used by run_fusion_multiproperty())
         -> aggregate_depth_window_by_replicate()
       fetch_ssurgo_percentiles() / percentiles_from_draws()
         -> rasterize_mukey_percentiles()
         -> list(values=<percentile SpatRasters>, probs=)
       [raw-draws: lookup_mukey_draws() / lookup_mukey_texture_draws()]
                        |                                                           |
                        v                                                           v
            prior percentile-value rasters                         likelihood percentile-value rasters
                 (SSURGO grid, ~30 m)                                       (SOLUS grid, 100 m)
                        |                                                           |
                        +---------------- align_prior_likelihood() ----------------+
                              resampling = "down" (default): prior bilinear -> SOLUS grid
                              resampling = "up": SOLUS nearest-neighbour -> SSURGO grid
                                                      |
                                                      v
                                 fuse_property_adaptive()  [core-fusion.R - GENERIC CORE, internal]
                                 ├── align_percentile_probs()
                                 ├── resolve_property_dist()
                                 └── dispatch on dist:
                                       ├── normal/beta/gamma -> fuse_adaptive()
                                       │      ├── fuse_closed_form()  (large AOI)
                                       │      │     uses core-distributions-raster.R's
                                       │      │     fit_normal_raster()/fit_beta_mle_newton_raster()/
                                       │      │     fit_gamma_mom_raster(), and core-fusion.R's
                                       │      │     fuse_normal_normal()/fuse_beta()/fuse_gamma()
                                       │      └── fuse_general_kde()   (small AOI)
                                       │            uses sim_linear_cdf_batch()/update_prior()
                                       ├── lognormal -> fuse_lognormal_adaptive()
                                       └── metalog   -> fuse_metalog_adapter()
                                              uses fit_metalog_linear_raster()/
                                              check_metalog_feasibility_raster()/
                                              metalog_moments_raster()
                                                      |
                                                      v
                                      fused posterior SpatRaster(s) + posterior$percentiles
                                (mu/sigma, alpha/beta, or shape/rate, per resolved `dist`)

      Orchestrators (all internal; R/core-fusion.R):
        run_fusion()                 -> stage1_fuse_from_prior_solus()          (one property, one window)
        run_fusion_group()           -> stage1_fuse_texture_group_from_fetched() -> fuse_texture_group()
                                        (clay/sand/silt jointly via ILR: fuse_bivariate_normal()/ilr_inverse();
                                         one shared simulation for the three members)
        run_fusion_multiproperty()   -> both tails above, ONE simulation for every property x window

      cache.R (build_cache_key() / cache_get() / cache_set() / cache_get_valid_percentiles() /
      cache_get_valid_group_result() / wrap_* / unwrap_*) sits ALONGSIDE both adapters and the
      orchestrators, disk-caching the SSURGO mukey grid, SSURGO tabular data, SSURGO/SOLUS percentile
      rasters, and texture-group/per-property posterior results under
      tools::R_user_dir("soilSIM", "cache"), keyed by AOI + id + depth window + kind.


      PER-PIXEL ENSEMBLE BRIDGE (core-fusion.R) - optional, purely additive layer on top:

      extract_mukey_joint_ensemble(aoi, depth_windows)          run_fusion_multiproperty(aoi, configs,
        -> simulate_ssurgo_mapunit_draws(depth_windows=)          depth_windows)  -- ONE simulation for
             (ONE joint Monte Carlo; KSSL + joint-copula           every property x window, seeding the
              vertical correlation; row-aligned across windows)     same per-property caches
        -> per mukey: list(windows = [n_replicate x n_property]                     |
                           matrices, replicate_key)                                v
                                                                  posterior$percentiles rasters
                                                                   (marginal, per property x window)
                        \                                           /
                         \                                         /
                          v                                       v
                  remarginalize_ensemble_to_posterior(ensemble, posterior_by_property_window)
                    - u[r] = rank(r in source ensemble)/n         (ONE realization index r for
                    - v_new[cell, r] = F_post^-1(u[r])             every property AND window)
                    - terra::subst() -> n_kept-layer u stack; invert_posterior_cdf_raster()
                    => transformed ensemble: fused marginals, SOURCE Spearman copula preserved
                                                      |
                        +-----------------------------+------------------------------+
                        v                                                            v
            summarize = TRUE:                                        remarginalize_awc(method=)
            per-pixel percentile rasters                               "saxton_rawls" (default):
            [[property]][[window]]                                       re-marg sand/silt/clay/db
                                                                         -> saxton_rawls_raster()
            zonal_distribution_from_posterior()  (internal)              -> fc/wp per (pixel, realization)
            cheap mukey-collapsed comparison arm ->                     "direct": wr_3b/wr_15b path
            fuse_observed_data_into_priors(observed_data_by_mukey=)      => AWC_r = sum_w (fc-wp)/100*thk
                                                                         => terra::quantile() per pixel
                                                                            = per-pixel AWC distribution
                                                                         optional restriction_depth (from
                                                                         fetch_solus_restriction_depth())
                                                                         truncates each window's thickness

## Dependencies

**External packages**: - `terra` — used throughout every file in this
pipeline (`SpatRaster`/`SpatVector` arithmetic,
[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)/[`terra::lapp()`](https://rspatial.github.io/terra/reference/lapp.html)/[`terra::ifel()`](https://rspatial.github.io/terra/reference/ifelse.html)/[`terra::subst()`](https://rspatial.github.io/terra/reference/subst.html)/[`terra::resample()`](https://rspatial.github.io/terra/reference/resample.html)/
[`terra::catalyze()`](https://rspatial.github.io/terra/reference/catalyze.html)/[`terra::wrap()`](https://rspatial.github.io/terra/reference/wrap.html)/[`terra::unwrap()`](https://rspatial.github.io/terra/reference/wrap.html)/[`terra::quantile()`](https://rspatial.github.io/terra/reference/quantile.html)). -
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
— the live network API `adapter-solus.R` calls for SOLUS100
low/prediction/high rasters (per-variable, batched, and site-level
fetches). -
[`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
— the live network API
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)
calls for the SSURGO map unit grid. - `digest` — `cache.R`’s
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md)
hashes the AOI’s WKT via
[`digest::digest()`](https://eddelbuettel.github.io/digest/man/digest.html). -
`dplyr` — used throughout the SSURGO adapter for
grouping/joining/summarizing
([`dplyr::group_by()`](https://dplyr.tidyverse.org/reference/group_by.html)/`left_join()`/`summarise()`/`group_modify()`/`bind_rows()`). -
`fitdistrplus` — per-mukey Beta fit of the real draws on the raw-draws
closed-form route
([`mukey_draws_closed_form_fit_raster()`](https://jjmaynard.github.io/soilSIM/reference/mukey_draws_closed_form_fit_raster.md)). -
`GPfit` (optional) — guarded by
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) in
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md);
skipped with a warning if unavailable. - `future`/`future.apply`
(optional, via
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md))
— the `parallel = TRUE` depth-trend path. - `tools` (base) —
[`tools::R_user_dir()`](https://rdrr.io/r/tools/userdir.html) locates
the cache directory.

**soilSIM dependencies**: - `R/core-distributions.R` —
`core-distributions-raster.R` directly reuses
[`metalog_basis_matrix()`](https://jjmaynard.github.io/soilSIM/reference/metalog_basis_matrix.md)/[`metalog_to_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_to_z.md)/[`metalog_from_z()`](https://jjmaynard.github.io/soilSIM/reference/metalog_from_z.md)
unchanged, since they’re pure elementwise arithmetic that already works
on `SpatRaster` inputs; `core-fusion.R`’s
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md)
similarly reuses
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)/[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
(and the scalar route
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)/[`sample_ilr_posterior()`](https://jjmaynard.github.io/soilSIM/reference/sample_ilr_posterior.md)),
[`fuse_general_kde()`](https://jjmaynard.github.io/soilSIM/reference/fuse_general_kde.md)
uses
[`sim_linear_cdf_batch()`](https://jjmaynard.github.io/soilSIM/reference/sim_linear_cdf_batch.md)/[`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md),
and
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)’s
composition-group config convention is reused rather than duplicated. -
`R/core-fusion.R` (scalar toolkit half) — the raster routes reuse
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md),
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md)/[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md)/[`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md)/[`convert_gamma_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_gamma_to_moments.md),
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md)/[`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md),
[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md),
and
[`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md)
directly, unmodified — the closed-form ones are pure elementwise
arithmetic, so they already work unchanged on `SpatRaster` inputs
exactly as they do on plain numerics. - `R/core-simulation.R` — feeds
the SSURGO adapter’s Monte Carlo step:
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md),
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
and
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
are called directly from
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md);
[`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md)
in that file also uses
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md). -
`R/adapter-ssurgo-acquire.R` —
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
is called by
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
for the underlying tabular SSURGO fetch (cached separately from the
raster-fusion cache’s own `"ssurgo"`/`"solus"` kinds, under a
`"ssurgo_tabular"` kind, keyed by AOI alone - see
[`ssurgo_tabular_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/ssurgo_tabular_cache_key.md),
`R/cache.R`); it accepts the mukey raster from
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)
to avoid a second `mukey.wcs()` call. - `R/adapter-ssurgo-infill.R` —
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)
is called by
[`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md);
the per-pixel bridge’s
[`saxton_rawls_raster()`](https://jjmaynard.github.io/soilSIM/reference/saxton_rawls_raster.md)
is a `terra`-native version of this file’s
[`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md)
and shares its `.saxton_rawls_gravimetric()` coefficient core (the
scalar function’s
[`max()`](https://rdrr.io/r/base/Extremes.html)/[`min()`](https://rdrr.io/r/base/Extremes.html)/`if`
do not vectorize over a raster stack). - `R/core-correlations.R` —
[`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)/[`.kssl_texture_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_texture_matrices.md)
(already built into `R/sysdata.rda`),
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
and
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
are called by
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md). -
`R/core-gp.R` —
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
is called by
[`adjust_one_cokey_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/adjust_one_cokey_depth_trend.md). -
`R/parallel.R` —
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
runs the parallel depth-trend path. - `R/core-montecarlo.R` — the
per-pixel bridge’s
[`zonal_distribution_from_posterior()`](https://jjmaynard.github.io/soilSIM/reference/zonal_distribution_from_posterior.md)
feeds
[`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)’s
`observed_data_by_mukey=` parameter. - `R/classes.R` —
[`new_soilSIM_fusion()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_fusion.md)
classes
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)’s
return value
([`plot()`](https://rspatial.github.io/terra/reference/plot.html) method
included).

[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)/[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
(`R/core-fusion.R`) are the top-level AOI orchestrators tying all of the
above together, hiding the fetch/cache/align/fuse sequence behind one
call per property (or per compositional group, or per property x window
batch). They are **internal**: reach them with `soilSIM:::`, or use the
exported building blocks
([`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
`remarginalize_*()`) directly.

## Data Flow In/Out

**In**: - An AOI, as a
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
(projected, e.g. EPSG:5070). - A property config (`property_config`):
`id`, `solus_variable`, `dist` (`"normal"`/`"beta"`/
`"gamma"`/`"lognormal"`/`"metalog"`/`"auto"`), and optionally
`bounds`/`boundedness`/
`auto_skew_threshold`/`composition_group`/`prior_fusion_method`
(`"raw_draws"`/`"percentile"`). - Depth window bounds
(`top_depth`/`bottom_depth`, cm; or a list of `c(top, bottom)`
windows). - Call-level options: `resampling` (`"down"`/`"up"`), `seed`,
`parallel`/`n_cores`. - For compositional properties: a
composition-group config (`composition_groups`, in
`config$monte_carlo$composition_groups` shape) and a per-member
`property_configs` list.

**Out**: - For a single, non-compositional property: a `soilSIM_fusion`
list with a fused posterior `SpatRaster` set (family-native parameter
rasters — `mu`/`sigma`, `alpha`/`beta`, or `shape`/`rate` — per the
resolved `dist`, plus `posterior$percentiles`), the aligned
prior/likelihood percentile rasters, routing diagnostics (`route`,
`route_detail`, `n_fallback_cells`), and distribution-resolution
diagnostics (`dist`, `dist_source`, `skew_proxy`) — from
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md). -
For a compositional group: each member’s fused texture posterior
(`value` point-estimate raster, `percentiles`, plus shared
`ilr_mu`/`ilr_Sigma` rasters for posterior sampling) — from
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md). -
For a batch: `result[[config_id]][["<top>-<bottom>"]]` leaves — from
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md). -
For the per-pixel bridge: per-pixel percentile (or realization-stack)
rasters per property x window, and per-pixel AWC percentile rasters
(`awc_cm`). - Intermediate cached artifacts on disk (under
`tools::R_user_dir("soilSIM", "cache")`): the SSURGO mukey grid, raw
SSURGO tabular data, SSURGO/SOLUS percentile rasters
([`terra::wrap()`](https://rspatial.github.io/terra/reference/wrap.html)ped),
texture-group fusion results, and per-property posterior results, each
keyed by AOI + id + depth window + kind via
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md).
Simulated draws are never cached.

## Known Limitations

1.  **[`metalog_moments_raster()`](https://jjmaynard.github.io/soilSIM/reference/metalog_moments_raster.md)
    is less-validated glue code** (`R/core-fusion.R`). Unlike the rest
    of this pipeline’s math — validated against
    `fitdistrplus`/closed-form references — the
    mean/variance-via-quadrature computation in
    [`metalog_moments_raster()`](https://jjmaynard.github.io/soilSIM/reference/metalog_moments_raster.md)
    is less validated and should be spot-checked against real data
    before being trusted in production. `dist = "metalog"` also uses
    percentile reconstruction by default (raw-draws fusion must be
    requested explicitly).

2.  **`SpatRaster`/`SpatVector` objects do not survive a plain
    [`saveRDS()`](https://rspatial.github.io/terra/reference/serialize.html)/[`readRDS()`](https://rspatial.github.io/terra/reference/serialize.html)
    round-trip** (`R/cache.R`). These objects hold an external pointer
    to in-memory/on-disk GDAL state.
    [`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
    themselves do not wrap/unwrap automatically, since not every cached
    value is a raster (e.g. Monte Carlo draw data frames aren’t).
    Callers caching raster values must call
    [`terra::wrap()`](https://rspatial.github.io/terra/reference/wrap.html)
    before
    [`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
    and
    [`terra::unwrap()`](https://rspatial.github.io/terra/reference/wrap.html)
    after
    [`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)
    — which is what
    [`wrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)/[`unwrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)
    do for the `list(values=<SpatRasters>, probs=)` percentile shape and
    [`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)/
    [`unwrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)
    do for whole results, as used by
    [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)/
    [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md).
    Cache expiry is TTL-only (30 days);
    [`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md)
    hashes only the first geometry of the AOI and does not encode the
    CRS.

3.  **Per-pixel bridge — dependence structure is not re-estimated from
    SOLUS.** The bridge fuses only the *marginals*; the cross-property
    and cross-depth dependence carried into the per-pixel product is the
    SSURGO tabular copula (KSSL + joint-copula vertical correlation),
    held fixed. SOLUS provides independent per-property, per-depth point
    predictions with no joint information, so there is nothing fused to
    use. See “Statistical structure of the per-pixel bridge” above.

4.  **Per-pixel bridge — Saxton-Rawls pedotransfer error is not
    propagated.** In `remarginalize_awc(method = "saxton_rawls")` the
    pedotransfer is applied deterministically per realization; the
    +/-15% band
    [`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md)
    returns is unused. The per-pixel AWC distribution reflects
    fused-posterior *input* uncertainty only.

5.  **[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md)
    cannot fuse water retention directly.** `fetchSOLUS()` publishes no
    water-retention variable, so `wr_3b`/`wr_15b` have no SOLUS
    likelihood. `method = "saxton_rawls"` (default) derives them from
    the fusable sand/silt/clay/`dbovendry`/`soc`/`fragvol`;
    `method = "direct"` is only usable with a non-SOLUS water-retention
    likelihood.

6.  **Single-property runs simulate only their own property.**
    [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
    restricts the SSURGO simulation to the requested property, so its
    prior is law-equivalent (not bit-identical) to a full simulation’s
    matching column and can be `NA` for map units whose components carry
    no data for that one property.
    [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
    shares one draw set, so its `NA` masks are mutually consistent.
    Seeded runs (`seed`) are reproducible only given identical upstream
    SSURGO/SOLUS data.

7.  **Raw draws are never disk-cached.** Raw-draws fusion (the default
    for `auto`/`normal`/`beta`/ `gamma`/`lognormal`) therefore re-runs
    the SSURGO simulation on every
    [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
    call even when the percentile caches are warm.

8.  **SOLUS depth averaging treats the prediction interval as
    comonotone.**
    [`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
    applies the same trapezoidal weights to the low/prediction/high
    rasters, i.e. the interval bounds are assumed perfectly
    depth-correlated (a mildly conservative, wider likelihood).

9.  **Texture groups need exactly three members, and their percentiles
    do not sum to 100.**
    [`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md)
    `stopifnot`s three members; `value` sums to 100 by construction, but
    per-fraction percentiles of the correlated ILR posterior do not.

10. **Chemistry properties (`caco3`/`ec`/`ecec`/`gypsum`/`sar`) simulate
    uncorrelated** with everything else (identity fallback correlation)
    and have sparser SSURGO coverage.

## Usage Example

[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md)
and
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
are internal, so the example reaches them with `soilSIM:::`. The
exported route
([`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md) +
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md) +
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md))
is shown second.

``` r

library(soilSIM)
library(terra)

# AOI, already projected (e.g. EPSG:5070)
aoi_vect <- vect("aoi_polygon.gpkg")

# --- Using the top-level orchestrator (internal; fetches + caches both sides internally) ---
result <- soilSIM:::run_fusion(
  aoi_vect = aoi_vect,
  property_config = list(id = "clay", solus_variable = "claytotal", dist = "auto"),
  top_depth = 0, bottom_depth = 30
)
if (!is.null(result)) {
  posterior_mu <- result$posterior$mu   # or $alpha/$beta, or $shape/$rate, per result$dist
  plot(result$posterior$percentiles$P50)
  writeRaster(posterior_mu, "clay_posterior_mean_0_30cm.tif", overwrite = TRUE)
}

# --- The exported route: fetch both sides, align, fuse ---
ssurgo_prior <- fetch_ssurgo_percentiles(aoi_vect, "clay", top_depth = 0, bottom_depth = 30)
solus_lik    <- fetch_solus_percentiles(aoi_vect, "claytotal", top_depth = 0, bottom_depth = 30)

# Align the SSURGO (~30m) prior onto the SOLUS (100m) grid before fusing.
prior_aligned <- lapply(ssurgo_prior$values, resample, y = solus_lik$values[[1]], method = "bilinear")

# The two sides report different percentiles (5-95% vs 2.5-97.5%): put them on one grid first.
aligned <- align_percentile_probs(prior_aligned, ssurgo_prior$probs, solus_lik$values, solus_lik$probs)

fused <- fuse_adaptive(
  prior_value_rasters = aligned$prior_value_rasters,
  lik_value_rasters   = aligned$lik_value_rasters,
  percentile_probs    = aligned$probs,
  family = "beta", bounds = c(0, 100)
)

cat("route:", fused$route, "\n")
plot(fused$posterior$percentiles$P50)

# --- Per-pixel joint ensemble + per-pixel AWC ---
windows <- list(c(0, 5), c(5, 15), c(15, 30))

# 1. one joint SSURGO Monte Carlo, retained per mukey, aligned across windows (internal)
ens <- soilSIM:::extract_mukey_joint_ensemble(aoi_vect, windows)

# 2. a SOLUS-fused posterior for each Saxton-Rawls input, per property x window - one simulation
#    for all 5 x 3 leaves, not 15 (internal)
sr_solus <- c(sand_total = "sandtotal", silt_total = "silttotal",
              clay_total = "claytotal", db = "dbovendry", soc = "soc")
configs <- setNames(
  lapply(names(sr_solus), function(nm) list(id = nm, solus_variable = sr_solus[[nm]], dist = "auto")),
  names(sr_solus)
)
pbpw <- soilSIM:::run_fusion_multiproperty(aoi_vect, configs, windows, simplify = TRUE)

# 3. per-pixel AWC probability distribution (P5..P95 rasters), clamped at 0 (exported)
awc <- remarginalize_awc(ens, pbpw, n_out = 250)         # method = "saxton_rawls" by default
plot(awc$awc_cm$P50)                                       # median AWC (cm) over 0-30 cm
plot(awc$awc_cm$P95 - awc$awc_cm$P5)                       # 90% credible-interval width = uncertainty

# 4. optional: truncate at bedrock (internal fetch of SOLUS anylithicdpt, right-censoring-guarded)
rd <- soilSIM:::fetch_solus_restriction_depth(aoi_vect)
awc_bedrock <- remarginalize_awc(ens, pbpw, n_out = 250, restriction_depth = rd)
```
