# Run Stage 1 Fusion for One Property/Depth over an AOI

Gets the SSURGO prior and SOLUS likelihood percentile lists for one
property and depth window, aligns them onto one grid
([`align_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/align_prior_likelihood.md)),
then fuses via
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md).
Each side is disk-cached (`R/cache.R`; kinds `"ssurgo"` and `"solus"`).
The SSURGO prior is built from
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md) +
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md) +
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md)
(all in `R/adapter-ssurgo-simulate.R`); the SOLUS likelihood from
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
(`R/adapter-solus.R`).

## Usage

``` r
run_fusion(
  aoi_vect,
  property_config,
  top_depth,
  bottom_depth,
  composition_groups = NULL,
  property_configs = NULL,
  parallel = FALSE,
  n_cores = NULL,
  seed = NULL,
  resampling = c("down", "up")
)
```

## Arguments

- aoi_vect:

  A
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  AOI (projected, e.g. EPSG:5070).

- property_config:

  A list with `id` (used as the cache key, and as the SSURGO property id
  when `solus_variable` is absent), `solus_variable` (a
  [`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)-recognized
  variable name, also used as the SSURGO property id), and
  `dist`/`bounds`/`boundedness`/`auto_skew_threshold`/`composition_group`/`prior_fusion_method`
  as needed by
  [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md).

- top_depth, bottom_depth:

  Numeric depth bounds in cm.

- composition_groups, property_configs:

  Only needed when `property_config$composition_group` is set - passed
  through to
  [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
  (see its docs).

- parallel, n_cores:

  Passed through to
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)'s
  `parallel`/`n_cores` (directly, or via
  [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
  when the property belongs to a composition group) - the SSURGO
  adapter's per-cokey depth-trend GP fitting is this pipeline's dominant
  cost for AOIs with many cokeys. Default `parallel = FALSE`.

- seed:

  Optional integer for opt-in determinism. `NULL` (default) keeps the
  current stochastic behavior. When set, `set.seed(seed)` runs once at
  the top of this call and `seed` is forwarded to
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
  so the whole call (SSURGO simulation, depth-trend GP fit, and the
  posterior-sampling fusion step) is reproducible given identical
  upstream SSURGO/SOLUS data. See
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)'s
  `seed` docs for the conditional-determinism caveats.

- resampling:

  `"down"` (default) resamples the SSURGO prior onto SOLUS100's coarser
  100 m grid before fusing. `"up"` instead resamples SOLUS100 onto
  SSURGO's finer native grid (nearest-neighbor block replication, not
  interpolation), so the fused output preserves SSURGO's real map-unit
  boundary resolution instead of blurring it away - at the cost of
  ~(100/native_res)^2 more output cells and no gain in SOLUS100's own
  information content (its real resolving power stays 100 m either way).
  See
  [`align_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/align_prior_likelihood.md)'s
  docs for the full discussion.

## Value

A `soilSIM_fusion` object (a list; `$`-access unchanged, see
[`new_soilSIM_fusion()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_fusion.md)):
`list(prior=, likelihood=, posterior=, dist=, dist_source=, skew_proxy=, route=, route_detail=, n_fallback_cells=)`,
or `NULL` if the SSURGO or SOLUS side failed. `posterior`'s shape
depends on `dist` - see
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)'s
docs. `posterior` also carries a `percentiles` field (a named list of
`SpatRaster`s named `paste0("P", round(p * 100))`, i.e. `"P1"`, `"P5"`,
..., `"P99"` by default - see
[FUSE_POSTERIOR_DEFAULT_PROBS](https://jjmaynard.github.io/soilSIM/reference/FUSE_POSTERIOR_DEFAULT_PROBS.md))
regardless of `dist`, for every non-compositional property - this
function doesn't expose its own `posterior_probs` parameter (matching
the convention that `n_samples`/`grid_resolution` also aren't threaded
this far down; the underlying `fuse_*()` route's own default applies).
For a compositional property the returned object is that member's slice
of
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)'s
result (see
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md)),
whose `posterior` is `list(value, ilr_mu, ilr_Sigma, percentiles)`.

## Details

Compositional properties (`property_config$composition_group` set) are
detected up front and delegated to
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
instead, since they must be fetched/fit jointly.

Internal (not exported): call it as `soilSIM:::run_fusion()`.

## SSURGO simulation scope

The SSURGO prior simulation is restricted to just this call's own
property (plus the full sand/silt/clay draw for any texture member) via
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)'s
`requested_properties` - the per-cokey depth-trend GP fit is the
pipeline's dominant cost and scales with the property count.
Consequences: (1) the prior is *statistically equivalent* to, not
bit-identical to, a full-property simulation's matching column - the
pipeline is unseeded by default (a fresh draw either way), and even with
`seed` set, a subset consumes the RNG stream differently from a full
run; (2) a map unit whose components carry no data for *this* property
does not gain from those components' other properties being present, so
a single-property prior - and hence the fused posterior - can be `NA`
for a few cells a full-property run would have covered. Those cells
genuinely lack data for the property in question.

## Fusion fidelity - `prior_fusion_method`

Controls whether fusion runs against each mukey's real per-cell Monte
Carlo draws (`"raw_draws"`) or a percentile-reconstructed approximation
(`"percentile"`) - see
[`fuse_general_kde()`](https://jjmaynard.github.io/soilSIM/reference/fuse_general_kde.md)'s
docs. Leaving `property_config$prior_fusion_method` unset defaults to
`"raw_draws"` for
`dist %in% c("auto","normal","beta","gamma","lognormal")` - see
[`resolve_want_raw_draws()`](https://jjmaynard.github.io/soilSIM/reference/resolve_want_raw_draws.md)
for the exact rule. An explicit `dist = "metalog"` uses `"percentile"`.
Set `property_config$prior_fusion_method = "percentile"` explicitly to
force the percentile path for any `dist` (e.g. to avoid the live
simulation dependency); `"raw_draws"` forces it on even for
`dist = "metalog"`.

The real draws are held in memory only for the duration of this one
call, never disk-cached (see
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)'s
docs for why) - so raw_draws fusion (whether defaulted or explicit)
forces a fresh simulation even when this AOI/property/depth-window's
`"ssurgo"` percentile cache is already warm (the draws that produced
that cached percentile summary weren't kept). That simulation still runs
at most once per call regardless of cache state - it is shared with the
percentile-cache-population step when both are needed in the same call.
