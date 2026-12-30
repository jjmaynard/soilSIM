# Fusion run orchestration: run_fusion(), run_fusion_group(), run_fusion_multiproperty().
# The fusion math they call lives in core-fusion.R.

#' Run Stage 1 Fusion for One Property/Depth over an AOI
#'
#' Gets the SSURGO prior and SOLUS likelihood percentile lists for one property and depth window,
#' aligns them onto one grid (`align_prior_likelihood()`), then fuses via
#' `fuse_property_adaptive()`. Each side is disk-cached (`R/cache.R`; kinds `"ssurgo"` and
#' `"solus"`). The SSURGO prior is built from `fetch_ssurgo_mukey_raster()` +
#' `simulate_ssurgo_mapunit_draws()` + `percentiles_from_draws()` (all in
#' `R/adapter-ssurgo-simulate.R`); the SOLUS likelihood from `fetch_solus_percentiles()`
#' (`R/adapter-solus.R`).
#'
#' Compositional properties (`property_config$composition_group` set) are detected up front and
#' delegated to `run_fusion_group()` instead, since they must be fetched/fit jointly.
#'
#' Internal (not exported): call it as `soilSIM:::run_fusion()`.
#'
#' @param aoi_vect A `terra::SpatVector` AOI (projected, e.g. EPSG:5070).
#' @param property_config A list with `id` (used as the cache key, and as the SSURGO property id
#'   when `solus_variable` is absent), `solus_variable` (a `soilDB::fetchSOLUS()`-recognized
#'   variable name, also used as the SSURGO property id), and
#'   `dist`/`bounds`/`boundedness`/`auto_skew_threshold`/`composition_group`/`prior_fusion_method`
#'   as needed by `fuse_property_adaptive()`.
#' @param top_depth,bottom_depth Numeric depth bounds in cm.
#' @param composition_groups,property_configs Only needed when `property_config$composition_group`
#'   is set - passed through to `run_fusion_group()` (see its docs).
#' @param parallel,n_cores Passed through to `simulate_ssurgo_mapunit_draws()`'s
#'   `parallel`/`n_cores` (directly, or via `run_fusion_group()` when the property belongs to a
#'   composition group) - the SSURGO adapter's per-cokey depth-trend GP fitting is
#'   this pipeline's dominant cost for AOIs with many cokeys. Default `parallel = FALSE`.
#' @param seed Optional integer for opt-in determinism. `NULL` (default) keeps the current
#'   stochastic behavior. When set, `set.seed(seed)` runs once at the top of this call and `seed`
#'   is forwarded to `simulate_ssurgo_mapunit_draws()`, so the whole call (SSURGO simulation,
#'   depth-trend GP fit, and the posterior-sampling fusion step) is reproducible given identical
#'   upstream SSURGO/SOLUS data. See `simulate_ssurgo_mapunit_draws()`'s `seed` docs for the
#'   conditional-determinism caveats.
#' @param resampling `"down"` (default) resamples the SSURGO
#'   prior onto SOLUS100's coarser 100 m grid before fusing. `"up"` instead resamples SOLUS100
#'   onto SSURGO's finer native grid (nearest-neighbor block replication, not interpolation),
#'   so the fused output preserves SSURGO's real map-unit boundary resolution instead of blurring
#'   it away - at the cost of ~(100/native_res)^2 more output cells and no gain in SOLUS100's own
#'   information content (its real resolving power stays 100 m either way). See
#'   [align_prior_likelihood()]'s docs for the full discussion.
#' @return A `soilSIM_fusion` object (a list; `$`-access unchanged, see `new_soilSIM_fusion()`):
#'   `list(prior=, likelihood=, posterior=, dist=, dist_source=, skew_proxy=, route=,
#'   route_detail=, n_fallback_cells=)`, or `NULL` if the SSURGO or SOLUS side failed.
#'   `posterior`'s shape depends on `dist` - see `fuse_property_adaptive()`'s docs. `posterior`
#'   also carries a `percentiles` field (a named list of `SpatRaster`s named
#'   `paste0("P", round(p * 100))`, i.e. `"P1"`, `"P5"`, ..., `"P99"` by default - see
#'   [FUSE_POSTERIOR_DEFAULT_PROBS]) regardless of `dist`, for every non-compositional property -
#'   this function doesn't expose its own `posterior_probs` parameter (matching the
#'   convention that `n_samples`/`grid_resolution` also aren't threaded this far down; the
#'   underlying `fuse_*()` route's own default applies). For a compositional property the
#'   returned object is that member's slice of `run_fusion_group()`'s result (see
#'   `fuse_texture_group()`), whose `posterior` is `list(value, ilr_mu, ilr_Sigma, percentiles)`.
#' @section SSURGO simulation scope:
#' The SSURGO prior simulation is restricted to just this call's own property (plus the full
#' sand/silt/clay draw for any texture member) via `simulate_ssurgo_mapunit_draws()`'s
#' `requested_properties` - the per-cokey depth-trend GP fit is the pipeline's dominant cost and
#' scales with the property count. Consequences: (1) the prior is *statistically equivalent* to,
#' not bit-identical to, a full-property simulation's matching column - the pipeline is unseeded by
#' default (a fresh draw either way), and even with `seed` set, a subset consumes the RNG stream
#' differently from a full run; (2) a map unit whose components carry no data for *this* property
#' does not gain from those components' other properties being present, so a single-property
#' prior - and hence the fused posterior - can be `NA` for a few cells a full-property run would
#' have covered. Those cells genuinely lack data for the property in question.
#' @section Fusion fidelity - `prior_fusion_method`:
#' Controls whether fusion runs against each mukey's real per-cell Monte Carlo draws
#' (`"raw_draws"`) or a percentile-reconstructed approximation (`"percentile"`) - see
#' `fuse_general_kde()`'s docs. Leaving `property_config$prior_fusion_method` unset defaults to
#' `"raw_draws"` for `dist %in% c("auto","normal","beta","gamma","lognormal")` - see
#' `resolve_want_raw_draws()` for the exact rule. An explicit `dist = "metalog"` uses
#' `"percentile"`. Set `property_config$prior_fusion_method = "percentile"` explicitly to force
#' the percentile path for any `dist` (e.g. to avoid the live simulation dependency);
#' `"raw_draws"` forces it on even for `dist = "metalog"`.
#'
#' The real draws are held in memory only for the duration of this one call, never disk-cached
#' (see `simulate_ssurgo_mapunit_draws()`'s docs for why) - so raw_draws fusion (whether defaulted
#' or explicit) forces a fresh simulation even when this AOI/property/depth-window's `"ssurgo"`
#' percentile cache is already warm (the draws that produced that cached percentile summary weren't
#' kept). That simulation still runs at most once per call regardless of cache state - it is shared
#' with the percentile-cache-population step when both are needed in the same call.
#' @keywords internal
run_fusion <- function(aoi_vect, property_config, top_depth, bottom_depth,
                               composition_groups = NULL, property_configs = NULL,
                               parallel = FALSE, n_cores = NULL, seed = NULL,
                               resampling = c("down", "up")) {
  resampling <- match.arg(resampling)
  # Opt-in determinism: seed once up front so the whole call - including a fusion-sampling step
  # that runs even on a warm percentile cache - is reproducible. simulate_ssurgo_mapunit_draws()
  # re-seeds to the same value for its own scope (and the parallel depth-trend path); nothing
  # between here and there consumes the RNG.
  if (!is.null(seed)) set.seed(seed)

  if (!is.null(property_config$composition_group)) {
    group_result <- run_fusion_group(
      aoi_vect, property_config$composition_group, composition_groups, property_configs,
      top_depth, bottom_depth, parallel = parallel, n_cores = n_cores, seed = seed,
      resampling = resampling
    )
    return(if (is.null(group_result)) NULL else new_soilSIM_fusion(group_result[[property_config$id]]))
  }

  ssurgo_property_id <- if (!is.null(property_config$solus_variable)) property_config$solus_variable else property_config$id
  want_raw_draws <- resolve_want_raw_draws(property_config$prior_fusion_method, property_config$dist)

  ssurgo_key <- build_cache_key(aoi_vect, property_config$id, top_depth, bottom_depth, "ssurgo")
  prior <- cache_get_valid_percentiles(ssurgo_key)

  # The mukey grid/draws are computed AT MOST ONCE and reused in-memory for both the percentile
  # cache (below) and the raw-draws lookup (further down) - needed whenever the percentile cache
  # is cold (have to simulate anyway) OR raw-draws fusion was explicitly requested (needs the real
  # draws regardless of whether percentiles are already cached). This avoids literally re-running
  # the expensive simulation twice in one call, which an earlier version of this function did.
  # simulate_ssurgo_mapunit_draws() itself is deliberately NOT disk-cached - see its own docs.
  mukey_raster_native <- NULL
  draws <- NULL
  if (is.null(prior) || want_raw_draws) {
    mukey_raster_native <- fetch_ssurgo_mukey_raster(aoi_vect)
    if (is.null(mukey_raster_native)) return(NULL)
    # Simulate only the one property this call fuses (plus texture coupling) - the per-cokey GP
    # depth-trend fit is the pipeline's dominant cost and scales with the property count. Only
    # ever law-equivalent (not bit-identical) to a full simulation's matching column, and only
    # under the default joint_copula vertical method - see simulate_ssurgo_mapunit_draws()'s
    # `requested_properties` docs. run_fusion() never forwards `config`, so it always gets
    # joint_copula. A cokey with no data for this one property no longer rides along on the
    # others, so a single-property prior can be NA for a mukey a full-property run would have
    # covered - documented in this function's @return.
    draws <- simulate_ssurgo_mapunit_draws(aoi_vect, top_depth, bottom_depth,
                                            parallel = parallel, n_cores = n_cores,
                                            mukey_raster = mukey_raster_native,
                                            requested_properties = ssurgo_property_id, seed = seed)
    if (is.null(draws)) return(NULL)
  }

  if (is.null(prior)) {
    prior <- percentiles_from_draws(mukey_raster_native, draws, ssurgo_property_id)
    if (is.null(prior)) return(NULL)
    cache_set(ssurgo_key, "ssurgo", wrap_percentile_list(prior))
  }

  solus_key <- build_cache_key(aoi_vect, property_config$id, top_depth, bottom_depth, "solus")
  solus <- cache_get_valid_percentiles(solus_key)
  if (is.null(solus)) {
    solus <- fetch_solus_percentiles(aoi_vect, property_config$solus_variable, top_depth, bottom_depth)
    if (is.null(solus)) return(NULL)
    cache_set(solus_key, "solus", wrap_percentile_list(solus))
  }

  # `draws`/`mukey_raster_native` are already in memory from above whenever want_raw_draws is TRUE
  # (part of the is.null(prior) || want_raw_draws condition), so the shared fusion tail never
  # triggers a further simulation.
  new_soilSIM_fusion(stage1_fuse_from_prior_solus(
    property_config, prior, solus,
    draws = draws, mukey_raster_native = mukey_raster_native, resampling = resampling
  ))
}

#' Run Stage 1 Fusion for a Whole Compositional Group Jointly
#'
#' Fuses a compositional group's members (currently only `"texture"`: clay/sand/silt) jointly via
#' `fuse_texture_group()`, instead of one independent `run_fusion()` call per member -
#' independent fusion measurably breaks sum-to-100. Each member's SSURGO/SOLUS percentiles are
#' still fetched/cached per-property (so a later request for just one member's raw percentiles
#' still hits cache), but the fusion itself runs once for the whole group, under a `"texture_group"`
#' cache kind (`"texture_group_raw_draws"` when `prior_fusion_method = "raw_draws"` was requested -
#' see the section below for why these must be distinct kinds), with each member's resulting
#' posterior also seeded into a per-property `"posterior"`/`"posterior_raw_draws"` cache kind - so
#' three sequential `run_fusion()` calls for clay, then sand, then silt trigger the joint
#' fetch+fusion exactly once, not three times.
#'
#' @param aoi_vect A `terra::SpatVector` AOI.
#' @param group A composition group name (e.g. `"texture"`).
#' @param composition_groups A `config$monte_carlo$composition_groups`-shaped list (see
#'   `group_members()`) giving this group's member ids in order.
#' @param property_configs A named list, keyed by each member id `composition_groups` lists,
#'   of per-member config lists (each needs at least `id`/`solus_variable`; `prior_fusion_method`
#'   is read here too).
#' @param top_depth,bottom_depth Numeric depth bounds in cm.
#' @param parallel,n_cores Passed through to `simulate_ssurgo_mapunit_draws()`'s
#'   `parallel`/`n_cores` for the shared draws computation below (only relevant when at least one
#'   member isn't already disk-cached). Default `parallel = FALSE` matches prior behavior exactly.
#' @param seed Optional integer for opt-in determinism, forwarded to
#'   `simulate_ssurgo_mapunit_draws()` (and `set.seed()` once up front). `NULL` (default) =
#'   current stochastic behavior.
#' @param resampling Passed through to [align_prior_likelihood()] for every member's
#'   prior/likelihood alignment - `"down"` (default) matches all prior behavior; `"up"`
#'   preserves SSURGO's native grid instead. See [align_prior_likelihood()]'s docs.
#' @return The full group result: a named list keyed by member id, each element
#'   `list(posterior = list(value=, ilr_mu=, ilr_Sigma=, percentiles=), dist = "texture_ilr", route =
#'   "closed_form_ilr_group", route_detail = NULL, n_fallback_cells = 0)` (see
#'   `fuse_texture_group()`'s docs - NOT the uniform `(mu,sigma)`/`(alpha,beta)` contract
#'   non-compositional properties get) - or `NULL` if any member's SSURGO/SOLUS fetch failed.
#'   `run_fusion()`'s own dispatch slices this down to the single requested member
#'   (`group_result[[property_config$id]]`) to keep its own per-property return contract
#'   consistent regardless of `dist`. `percentiles` is THIS member's own fraction's
#'   percentiles (a named list of `SpatRaster`s) - see `texture_group_percentiles_raster()`'s
#'   "Sum-to-100 caveat" section: unlike `value`, these do NOT generally sum to 100 across the
#'   group's three members. The group result is a plain list (not a `soilSIM_fusion` object);
#'   `run_fusion()` wraps its single-member slice.
#' @section Higher-fidelity fusion (opt-in):
#' Set `prior_fusion_method = "raw_draws"` on ANY member's `property_configs` entry to fuse the
#' whole group against the real joint (clay, sand, silt) Monte Carlo draws instead of independent
#' percentile-reconstructed marginals - see `fuse_texture_group()`'s docs. It is checked across
#' all members (not just one), since the group is always fused jointly regardless of which
#' member's config carries the setting. This forces the shared simulation to run even when every
#' member's own `"ssurgo"` percentile cache is already warm (the draws that produced those cached
#' percentiles are not kept - see `simulate_ssurgo_mapunit_draws()`'s docs). Unset on every
#' member (default) uses the percentile-reconstruction path; unlike `run_fusion()`, the
#' joint texture-group route does not default to raw draws.
#' @keywords internal
run_fusion_group <- function(aoi_vect, group, composition_groups, property_configs,
                                     top_depth, bottom_depth, parallel = FALSE, n_cores = NULL,
                                     seed = NULL, resampling = c("down", "up")) {
  resampling <- match.arg(resampling)
  if (!is.null(seed)) set.seed(seed)
  member_ids <- group_members(group, composition_groups)
  members <- property_configs[member_ids]
  want_raw_draws <- any(vapply(members, function(m) identical(m$prior_fusion_method, "raw_draws"), logical(1)))

  # The "kind" strings below encode want_raw_draws (e.g. "texture_group" vs
  # "texture_group_raw_draws") so a cached FUSED result from one prior_fusion_method is never
  # silently served back to a caller requesting the other: without
  # this, switching prior_fusion_method for the same AOI/depth-window returned a stale,
  # method-mismatched cached group result (the group-level cache stores the fused POSTERIOR, unlike
  # run_fusion()'s own "ssurgo" cache, which only stores the pre-fusion PRIOR - re-fused
  # fresh every call - so this staleness risk is specific to the group path).
  group_kind <- if (want_raw_draws) "texture_group_raw_draws" else "texture_group"
  member_kind <- if (want_raw_draws) "posterior_raw_draws" else "posterior"

  group_key <- build_cache_key(aoi_vect, group, top_depth, bottom_depth, group_kind)
  # cache_set()'s own docs flag that SpatRasters must be wrap()/unwrap()ed around a cache
  # round-trip - group_result nests them inside each member's $posterior$value/ilr_mu/ilr_Sigma,
  # not the simple list(values=, probs=) shape wrap_percentile_list() handles, so the generic
  # wrap_nested_rasters()/unwrap_nested_rasters() pair is needed here instead. A malformed hit
  # (see cache_get_valid_percentiles()'s docs for why this matters) is discarded rather than
  # trusted, via cache_get_valid_group_result()'s shape check.
  group_result <- cache_get_valid_group_result(group_key, member_ids)

  if (is.null(group_result)) {
    # Each member's own SSURGO percentile cache is still checked first (so a later single-
    # property request, or a partially-cached group, still hits cache per member) - but if any
    # member is missing, run the shared mukey-raster fetch + Monte Carlo simulation ONCE here
    # rather than once per member. simulate_cokey_generalized() already simulates every
    # recognized property (clay/sand/silt/db/ph/...) jointly per cokey in one pass, so calling
    # fetch_ssurgo_percentiles() independently per texture member would re-run that expensive
    # simulation (the dominant cost of the whole fusion pipeline) 3 times for a 3-member group,
    # to extract 3 columns a single simulation pass already produces together.
    # percentiles_from_draws() (R/adapter-ssurgo-simulate.R) is the shared quantile/
    # rasterize step, factored out of fetch_ssurgo_percentiles() for exactly this reuse.
    ssurgo_keys <- lapply(members, function(m) build_cache_key(aoi_vect, m$id, top_depth, bottom_depth, "ssurgo"))
    ssurgo_cached <- lapply(ssurgo_keys, cache_get_valid_percentiles)

    # Restrict the shared simulation to this group's members - for texture that normalizes to
    # "just the sand/silt/clay draw" (both ILR axes), skipping the other ~6 properties' GP fits.
    member_props <- unique(vapply(members, function(m) {
      if (!is.null(m$solus_variable)) m$solus_variable else m$id
    }, character(1)))

    shared_mukey_raster <- NULL
    shared_draws <- NULL
    if (want_raw_draws || any(vapply(ssurgo_cached, is.null, logical(1)))) {
      shared_mukey_raster <- fetch_ssurgo_mukey_raster(aoi_vect)
      if (!is.null(shared_mukey_raster)) {
        shared_draws <- simulate_ssurgo_mapunit_draws(aoi_vect, top_depth, bottom_depth,
                                                        parallel = parallel, n_cores = n_cores,
                                                        mukey_raster = shared_mukey_raster,
                                                        requested_properties = member_props,
                                                        seed = seed)
      }
    }

    fetched <- lapply(seq_along(members), function(idx) {
      m <- members[[idx]]

      prior <- ssurgo_cached[[idx]]
      if (is.null(prior)) {
        prior <- if (is.null(shared_mukey_raster) || is.null(shared_draws)) {
          NULL
        } else {
          ssurgo_property_id <- if (!is.null(m$solus_variable)) m$solus_variable else m$id
          percentiles_from_draws(shared_mukey_raster, shared_draws, ssurgo_property_id)
        }
        if (!is.null(prior)) cache_set(ssurgo_keys[[idx]], "ssurgo", wrap_percentile_list(prior))
      }

      solus_key <- build_cache_key(aoi_vect, m$id, top_depth, bottom_depth, "solus")
      solus <- cache_get_valid_percentiles(solus_key)
      if (is.null(solus)) {
        solus <- fetch_solus_percentiles(aoi_vect, m$solus_variable, top_depth, bottom_depth)
        if (!is.null(solus)) cache_set(solus_key, "solus", wrap_percentile_list(solus))
      }

      if (is.null(prior) || is.null(solus)) return(NULL)
      aligned <- align_prior_likelihood(prior$values, solus$values, resampling = resampling)
      list(id = m$id, prior = aligned$prior_values, prior_probs = prior$probs,
           lik = aligned$lik_values, lik_probs = solus$probs, reference_grid = aligned$reference_grid)
    })
    if (any(vapply(fetched, is.null, logical(1)))) return(NULL)

    # `shared_draws`/`shared_mukey_raster` are already in memory from above whenever want_raw_draws
    # is TRUE, so the shared texture-group fusion tail never triggers a further simulation.
    group_result <- stage1_fuse_texture_group_from_fetched(
      fetched, want_raw_draws = want_raw_draws,
      shared_draws = shared_draws, shared_mukey_raster = shared_mukey_raster,
      reference_grid = fetched[[1]]$reference_grid
    )
    cache_set(group_key, group_kind, wrap_nested_rasters(group_result))

    for (id in member_ids) {
      member_key <- build_cache_key(aoi_vect, id, top_depth, bottom_depth, member_kind)
      cache_set(member_key, member_kind, wrap_nested_rasters(group_result[[id]]))
    }
  }

  group_result
}

#' Run Stage 1 Fusion for Many Properties over an AOI in One Simulation Pass
#'
#' The multi-property / multi-depth-window counterpart of [run_fusion()]: runs the
#' expensive SSURGO Monte Carlo simulation **once** - covering every requested property and every
#' depth window via [simulate_ssurgo_mapunit_draws()]'s `depth_windows` argument - then fuses each
#' property/window against SOLUS, seeding the same per-property `"ssurgo"`/`"solus"`/`"posterior"`
#' disk caches [run_fusion()] reads. A later single-property `run_fusion()` call for
#' the same AOI/property/window therefore hits cache instead of re-simulating.
#'
#' Calling `run_fusion()` in a loop over N properties x M windows runs the (dominant-cost)
#' per-cokey simulation N*M times, each discarding all but one of the ~9 jointly-simulated
#' properties; this runs it once. Every leaf shares that one draw set, so - unlike independent
#' `run_fusion()` calls - their `NA` masks are mutually consistent.
#'
#' @param aoi_vect A `terra::SpatVector` AOI (projected, e.g. EPSG:5070).
#' @param property_configs A **named** list, keyed by each config's own `id`, of `property_config`
#'   lists exactly as [run_fusion()] takes them (each needs `id`/`solus_variable`, optionally
#'   `dist`/`bounds`/`composition_group`/`prior_fusion_method`/...). Configs carrying a
#'   `composition_group` are fused jointly per [run_fusion_group()]; **every** member of any
#'   referenced group must have its own entry here.
#' @param depth_windows A non-empty list of `c(top, bottom)` numeric pairs (cm, `bottom > top`).
#' @param composition_groups A `config$monte_carlo$composition_groups`-shaped list (see
#'   [group_members()]); required if any config sets `composition_group`.
#' @param n_mc,parallel,n_cores Passed to [simulate_ssurgo_mapunit_draws()].
#' @param seed Optional integer for opt-in determinism. `NULL` (default) = current stochastic
#'   behavior. When set, `set.seed(seed)` runs once up front and `seed` is forwarded to the one
#'   shared [simulate_ssurgo_mapunit_draws()] call, so the whole batch is reproducible given
#'   identical upstream SSURGO/SOLUS data.
#' @param verbose Passed to [fuse_property_adaptive()] - default `FALSE` (a multi-leaf batch is
#'   otherwise noisy with per-route messages).
#' @param simplify If `TRUE`, each leaf is reduced to `list(percentiles = <named SpatRasters>)`
#'   (what per-pixel re-marginalization consumes); default `FALSE` returns the full
#'   [run_fusion()]-shaped list per leaf.
#' @param resampling Passed through to [align_prior_likelihood()] for every leaf's
#'   prior/likelihood alignment - `"down"` (default) matches all prior behavior; `"up"`
#'   preserves SSURGO's native grid instead. See [align_prior_likelihood()]'s docs.
#' @return A nested named list `result[[config_id]][["<top>-<bottom>"]]`. Each leaf is a plain list
#'   (not a `soilSIM_fusion` object) shaped like [run_fusion()]'s return value (or, for group members,
#'   the `texture_ilr`-shaped member list from [run_fusion_group()], whose `posterior` is
#'   `list(value, ilr_mu, ilr_Sigma, percentiles)`), or `NULL` on that leaf's own failure; the whole
#'   call returns `NULL` only if the shared simulation (or the mukey-raster fetch) fails. With
#'   `simplify = TRUE` each leaf is `list(percentiles = )`.
#' @seealso [run_fusion()], [run_fusion_group()], [extract_mukey_joint_ensemble()]
#' @keywords internal
run_fusion_multiproperty <- function(aoi_vect, property_configs, depth_windows,
                                     composition_groups = NULL,
                                     n_mc = 1000, parallel = FALSE, n_cores = NULL,
                                     seed = NULL, verbose = FALSE, simplify = FALSE,
                                     resampling = c("down", "up")) {
  resampling <- match.arg(resampling)
  if (!is.null(seed)) set.seed(seed)

  ## --- validate ---------------------------------------------------------------
  if (!is.list(property_configs) || length(property_configs) == 0 ||
      is.null(names(property_configs)) || any(!nzchar(names(property_configs)))) {
    stop("run_fusion_multiproperty(): `property_configs` must be a non-empty named list keyed by config id.")
  }
  if (!all(vapply(seq_along(property_configs),
                  function(i) identical(property_configs[[i]]$id, names(property_configs)[i]),
                  logical(1)))) {
    stop("run_fusion_multiproperty(): each `property_configs` entry's $id must match its list name.")
  }
  ok_pair <- function(w) length(w) == 2 && is.numeric(w) && is.finite(w[[1]]) &&
    is.finite(w[[2]]) && w[[2]] > w[[1]]
  if (!is.list(depth_windows) || length(depth_windows) == 0 ||
      !all(vapply(depth_windows, ok_pair, logical(1)))) {
    stop("run_fusion_multiproperty(): `depth_windows` must be a non-empty list of c(top, bottom) pairs with bottom > top.")
  }
  window_names <- vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), character(1))

  ## --- partition standalone vs compositional-group configs -------------------
  is_group <- vapply(property_configs, function(cfg) !is.null(cfg$composition_group), logical(1))
  group_names <- unique(vapply(property_configs[is_group],
                               function(cfg) cfg$composition_group, character(1)))
  if (length(group_names) && is.null(composition_groups)) {
    stop("run_fusion_multiproperty(): a config sets `composition_group` but `composition_groups` is NULL.")
  }
  for (g in group_names) {
    miss <- setdiff(group_members(g, composition_groups), names(property_configs))
    if (length(miss)) {
      stop(sprintf("run_fusion_multiproperty(): composition group '%s' member(s) missing from property_configs: %s",
                   g, paste(miss, collapse = ", ")))
    }
  }
  standalone_ids <- names(property_configs)[!is_group]

  ## --- decide whether the shared simulation is needed at all -----------------
  cfg_id_prop <- function(cfg) if (!is.null(cfg$solus_variable)) cfg$solus_variable else cfg$id
  need_sim <- any(vapply(property_configs,
                         function(cfg) resolve_want_raw_draws(cfg$prior_fusion_method, cfg$dist),
                         logical(1)))
  if (!need_sim) {
    for (w in depth_windows) {
      for (cfg in property_configs) {
        k <- build_cache_key(aoi_vect, cfg$id, w[[1]], w[[2]], "ssurgo")
        if (is.null(cache_get_valid_percentiles(k))) { need_sim <- TRUE; break }
      }
      if (need_sim) break
    }
  }

  ## --- one simulation, every window -----------------------------------------
  mukey_raster <- fetch_ssurgo_mukey_raster(aoi_vect)
  if (is.null(mukey_raster)) return(NULL)

  draws_by_window <- NULL
  if (need_sim) {
    req_props <- unique(unlist(lapply(property_configs, cfg_id_prop), use.names = FALSE))
    span <- range(unlist(depth_windows))
    draws_by_window <- simulate_ssurgo_mapunit_draws(
      aoi_vect, top_depth = span[1], bottom_depth = span[2],
      n_mc = n_mc, parallel = parallel, n_cores = n_cores,
      mukey_raster = mukey_raster, depth_windows = depth_windows,
      requested_properties = req_props, seed = seed
    )
    if (is.null(draws_by_window)) return(NULL)
  }

  ## --- SOLUS fetch memo (per solus_variable x window) -----------------------
  # S1: one batched fetch_solus_percentiles_multiproperty() call per window covers every variable needed
  # by any standalone config or group member, instead of one fetch_solus_percentiles() call per
  # (variable, window). Falls back to the scalar per-variable path only if the batched request
  # itself errors outright (get_solus()'s memo-miss path below already does that transparently).
  vars_needed <- unique(c(
    vapply(property_configs[standalone_ids], cfg_id_prop, character(1)),
    unlist(lapply(group_names, function(g) {
      vapply(property_configs[group_members(g, composition_groups)], cfg_id_prop, character(1))
    }), use.names = FALSE)
  ))

  solus_memo <- list()
  get_solus <- function(solus_variable, w) {
    key <- paste0(solus_variable, "@", w[[1]], "-", w[[2]])
    if (!is.null(solus_memo[[key]])) {
      return(if (identical(solus_memo[[key]], "MISS")) NULL else solus_memo[[key]])
    }
    val <- fetch_solus_percentiles(aoi_vect, solus_variable, w[[1]], w[[2]])
    solus_memo[[key]] <<- if (is.null(val)) "MISS" else val
    val
  }
  prefetch_solus_batch <- function(w) {
    batch <- tryCatch(
      fetch_solus_percentiles_multiproperty(aoi_vect, vars_needed, w[[1]], w[[2]]),
      error = function(e) NULL
    )
    if (is.null(batch)) return(invisible(NULL))  # defensive: get_solus() falls back per-variable
    for (v in vars_needed) {
      key <- paste0(v, "@", w[[1]], "-", w[[2]])
      solus_memo[[key]] <<- if (is.null(batch[[v]])) "MISS" else batch[[v]]
    }
    invisible(NULL)
  }
  seed_solus_cache <- function(cfg_id, w, solus) {
    k <- build_cache_key(aoi_vect, cfg_id, w[[1]], w[[2]], "solus")
    if (is.null(cache_get_valid_percentiles(k))) cache_set(k, "solus", wrap_percentile_list(solus))
  }

  result <- stats::setNames(lapply(names(property_configs), function(id) {
    stats::setNames(vector("list", length(window_names)), window_names)
  }), names(property_configs))

  ## --- per window: standalone leaves, then compositional groups -------------
  for (wi in seq_along(depth_windows)) {
    w <- depth_windows[[wi]]
    wname <- window_names[wi]
    prefetch_solus_batch(w)
    dw <- if (is.null(draws_by_window)) NULL else draws_by_window[[wname]]

    for (id in standalone_ids) {
      cfg <- property_configs[[id]]
      ssid <- cfg_id_prop(cfg)
      cfg_raw <- resolve_want_raw_draws(cfg$prior_fusion_method, cfg$dist)
      skey <- build_cache_key(aoi_vect, cfg$id, w[[1]], w[[2]], "ssurgo")

      # raw-draws leaf: skip the percentile-cache READ so prior + draws come from one sim.
      prior <- if (cfg_raw) NULL else cache_get_valid_percentiles(skey)
      if (is.null(prior)) {
        if (is.null(dw)) next
        prior <- percentiles_from_draws(mukey_raster, dw, ssid)
        if (is.null(prior)) next
        cache_set(skey, "ssurgo", wrap_percentile_list(prior))
      }
      solus <- get_solus(cfg$solus_variable, w)
      if (is.null(solus)) next
      seed_solus_cache(cfg$id, w, solus)

      leaf <- stage1_fuse_from_prior_solus(
        cfg, prior, solus,
        draws = if (cfg_raw) dw else NULL,
        mukey_raster_native = mukey_raster, verbose = verbose, resampling = resampling
      )
      result[[id]][[wname]] <- if (isTRUE(simplify)) list(percentiles = leaf$posterior$percentiles) else leaf
    }

    for (g in group_names) {
      member_ids <- group_members(g, composition_groups)
      members <- property_configs[member_ids]
      want_raw <- any(vapply(members, function(m) identical(m$prior_fusion_method, "raw_draws"), logical(1)))
      group_kind  <- if (want_raw) "texture_group_raw_draws" else "texture_group"
      member_kind <- if (want_raw) "posterior_raw_draws" else "posterior"

      fetched <- lapply(members, function(m) {
        ssid <- cfg_id_prop(m)
        skey <- build_cache_key(aoi_vect, m$id, w[[1]], w[[2]], "ssurgo")
        prior <- if (want_raw) NULL else cache_get_valid_percentiles(skey)
        if (is.null(prior)) {
          if (is.null(dw)) return(NULL)
          prior <- percentiles_from_draws(mukey_raster, dw, ssid)
          if (!is.null(prior)) cache_set(skey, "ssurgo", wrap_percentile_list(prior))
        }
        solus <- get_solus(m$solus_variable, w)
        if (is.null(prior) || is.null(solus)) return(NULL)
        seed_solus_cache(m$id, w, solus)
        aligned <- align_prior_likelihood(prior$values, solus$values, resampling = resampling)
        list(id = m$id, prior = aligned$prior_values, prior_probs = prior$probs,
             lik = aligned$lik_values, lik_probs = solus$probs, reference_grid = aligned$reference_grid)
      })
      if (any(vapply(fetched, is.null, logical(1)))) next

      group_result <- stage1_fuse_texture_group_from_fetched(
        fetched, want_raw_draws = want_raw,
        shared_draws = if (want_raw) dw else NULL,
        shared_mukey_raster = if (want_raw) mukey_raster else NULL,
        reference_grid = fetched[[1]]$reference_grid
      )
      cache_set(build_cache_key(aoi_vect, g, w[[1]], w[[2]], group_kind), group_kind,
                wrap_nested_rasters(group_result))
      for (mid in member_ids) {
        cache_set(build_cache_key(aoi_vect, mid, w[[1]], w[[2]], member_kind), member_kind,
                  wrap_nested_rasters(group_result[[mid]]))
        if (mid %in% names(result)) {
          result[[mid]][[wname]] <- if (isTRUE(simplify)) {
            list(percentiles = group_result[[mid]]$posterior$percentiles)
          } else {
            group_result[[mid]]
          }
        }
      }
    }

    if (!is.null(draws_by_window)) draws_by_window[[wname]] <- NULL  # release as we go
  }

  rm(draws_by_window)
  gc(verbose = FALSE)
  result
}
