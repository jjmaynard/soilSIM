# Fusion run orchestration: run_fusion(), run_fusion_group(), run_fusion_multiproperty(), and the
# execute_fusion_run() they share. The fusion math lives in core-fusion.R; data sources are passed
# in (see build_solus_likelihood_source() for what a fusion source is), so nothing here names one beyond
# choosing the two defaults.

#' Turn a Fusion Run's Request into Posteriors
#'
#' Combines one prior source with one likelihood source for several properties and depth windows.
#' Only source inputs are disk-cached, under each source's `cache_kind`; posteriors are always
#' re-fused. Each source's `fetch()` is called at most once, for what the cache lacks. A property
#' fused against the prior's draws never reads a cached prior, so percentiles and draws come from one
#' `fetch()`. With a `seed`, a fetch covers the whole request and the RNG is reset before fusing, so
#' repeating a call gives the same result. A different call can still leave a percentile entry under
#' the same cache key, and reusing it can change the result.
#'
#' @param aoi_vect A `terra::SpatVector` AOI.
#' @param configs Named list of property configs; each name equals its `$id`.
#' @param depth_windows List of `c(top, bottom)` pairs in cm.
#' @param prior_source,likelihood_source Fusion sources, see `build_solus_likelihood_source()`.
#' @param groups Named list: composition group to its member ids, which must all be in `configs`.
#'   A group uses the prior's draws only when a member sets `prior_fusion_method = "raw_draws"`, and
#'   gets no result unless every member has both inputs.
#' @param seed,resampling,verbose,simplify As in [run_fusion_multiproperty()].
#' @return `result[[id]][["top-bottom"]]`: a leaf, or `NULL` when an input is missing. The whole
#'   result is `NULL` when a source cannot serve the request at all.
#' @keywords internal
execute_fusion_run <- function(aoi_vect, configs, depth_windows, prior_source, likelihood_source,
                               groups = list(), seed = NULL, resampling = c("down", "up"),
                               verbose = FALSE, simplify = FALSE) {
  resampling <- match.arg(resampling)
  if (!is.null(seed)) set.seed(seed)

  window_names <- vapply(depth_windows, build_depth_window_name, character(1))
  singles <- setdiff(names(configs), unlist(groups, use.names = FALSE))

  # which properties are fused against the prior's draws
  draws_for <- character()
  joint <- list()
  if (prior_source$has_draws) {
    draws_for <- singles[vapply(configs[singles], function(cfg) {
      resolve_want_raw_draws(cfg$prior_fusion_method, cfg$dist)
    }, logical(1))]
    joint <- Filter(function(members) {
      any(vapply(configs[members], function(cfg) identical(cfg$prior_fusion_method, "raw_draws"),
                 logical(1)))
    }, groups)
  }

  prior <- resolve_fusion_inputs(aoi_vect, prior_source, configs, depth_windows,
                                 uncached = c(draws_for, unlist(joint, use.names = FALSE)),
                                 draws_for = draws_for, joint = joint, whole = !is.null(seed))
  if (is.null(prior)) return(NULL)
  likelihood <- resolve_fusion_inputs(aoi_vect, likelihood_source, configs, depth_windows,
                                      whole = !is.null(seed))
  if (is.null(likelihood)) return(NULL)

  result <- lapply(configs, function(cfg) {
    stats::setNames(vector("list", length(window_names)), window_names)
  })
  as_leaf <- function(leaf) {
    if (isTRUE(simplify)) list(percentiles = leaf$posterior$percentiles) else leaf
  }

  # reset, so fusion does not depend on how much of the random stream fetching used
  if (!is.null(seed)) set.seed(seed)

  for (w in window_names) {
    draws <- prior$draws[[w]]

    for (id in singles) {
      p <- prior$percentiles[[id]][[w]]
      l <- likelihood$percentiles[[id]][[w]]
      if (is.null(p) || is.null(l)) next
      result[[id]][[w]] <- as_leaf(stage1_fuse_prior_likelihood(
        configs[[id]], p, l,
        unit_raster = draws$unit_raster, unit_draws = draws$property[[id]],
        verbose = verbose, resampling = resampling
      ))
    }

    for (g in names(groups)) {
      members <- groups[[g]]
      fetched <- lapply(members, function(id) {
        p <- prior$percentiles[[id]][[w]]
        l <- likelihood$percentiles[[id]][[w]]
        if (is.null(p) || is.null(l)) return(NULL)
        aligned <- align_prior_likelihood(p$values, l$values, resampling = resampling)
        list(id = id, prior = aligned$prior_values, prior_probs = p$probs,
             lik = aligned$lik_values, lik_probs = l$probs, reference_grid = aligned$reference_grid)
      })
      if (any(vapply(fetched, is.null, logical(1)))) next
      group_result <- stage1_fuse_texture_group_from_fetched(
        fetched, unit_raster = draws$unit_raster, joint_draws = draws$joint[[g]],
        reference_grid = fetched[[1]]$reference_grid
      )
      for (id in members) result[[id]][[w]] <- as_leaf(group_result[[id]])
    }

    prior$draws[[w]] <- NULL  # release as we go
  }

  result
}

#' One Source's Inputs for a Fusion Run: Cached, Else Fetched and Cached
#'
#' @param aoi_vect,configs,depth_windows As in `execute_fusion_run()`.
#' @param source A fusion source.
#' @param uncached Ids whose cached percentiles are not used, because their draws are needed.
#' @param draws_for,joint Passed to the source's `fetch()`.
#' @param whole Whether any fetch covers every config and depth window, not only what is missing.
#' @return `list(percentiles=, draws=)`, or `NULL` if a needed `fetch()` returned `NULL`.
#' @keywords internal
resolve_fusion_inputs <- function(aoi_vect, source, configs, depth_windows, uncached = character(),
                                  draws_for = character(), joint = list(), whole = FALSE) {
  window_names <- vapply(depth_windows, build_depth_window_name, character(1))
  key <- function(id, i) {
    build_cache_key(aoi_vect, paste(configs[[id]]$id, source$variable(configs[[id]]), sep = "_"),
                    depth_windows[[i]][[1]], depth_windows[[i]][[2]], source$cache_kind)
  }

  percentiles <- lapply(stats::setNames(nm = names(configs)), function(id) {
    stats::setNames(lapply(seq_along(depth_windows), function(i) {
      if (!id %in% uncached) cache_get_valid_percentiles(key(id, i))
    }), window_names)
  })

  missing <- vapply(percentiles, function(by_window) vapply(by_window, is.null, logical(1)),
                    logical(length(depth_windows)))
  missing <- matrix(missing, nrow = length(depth_windows), dimnames = list(window_names, names(configs)))
  ids <- names(configs)[colSums(missing) > 0]
  if (!length(ids)) return(list(percentiles = percentiles, draws = NULL))
  needed <- which(rowSums(missing) > 0)
  asked <- if (whole) names(configs) else ids
  if (whole) needed <- seq_along(depth_windows)

  fetched <- source$fetch(aoi_vect, configs[asked], depth_windows[needed],
                          draws_for = draws_for, joint = joint)
  if (is.null(fetched)) return(NULL)

  for (id in ids) {
    for (i in which(missing[, id])) {
      value <- fetched$percentiles[[id]][[window_names[i]]]
      if (is.null(value)) next
      percentiles[[id]][[i]] <- value
      cache_set(key(id, i), source$cache_kind, wrap_percentile_list(value))
    }
  }

  list(percentiles = percentiles, draws = fetched$draws)
}

#' Run Stage 1 Fusion for One Property/Depth over an AOI
#'
#' Fuses one property over one depth window through `execute_fusion_run()`, with
#' `build_ssurgo_prior_source()` as the prior and `build_solus_likelihood_source()` as the likelihood. Each
#' source's percentiles are disk-cached (`R/cache.R`); the fused result is not.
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
#' or explicit) forces a fresh simulation even when the SSURGO percentile cache is warm, and takes
#' its percentiles from that same simulation.
#' @keywords internal
run_fusion <- function(aoi_vect, property_config, top_depth, bottom_depth,
                               composition_groups = NULL, property_configs = NULL,
                               parallel = FALSE, n_cores = NULL, seed = NULL,
                               resampling = c("down", "up")) {
  resampling <- match.arg(resampling)

  if (!is.null(property_config$composition_group)) {
    group_result <- run_fusion_group(
      aoi_vect, property_config$composition_group, composition_groups, property_configs,
      top_depth, bottom_depth, parallel = parallel, n_cores = n_cores, seed = seed,
      resampling = resampling
    )
    return(if (is.null(group_result)) NULL else new_soilSIM_fusion(group_result[[property_config$id]]))
  }

  result <- execute_fusion_run(
    aoi_vect, stats::setNames(list(property_config), property_config$id),
    list(c(top_depth, bottom_depth)),
    prior_source = build_ssurgo_prior_source(seed = seed, parallel = parallel, n_cores = n_cores),
    likelihood_source = build_solus_likelihood_source(),
    seed = seed, resampling = resampling, verbose = TRUE
  )
  leaf <- result[[property_config$id]][[1]]
  if (is.null(leaf)) NULL else new_soilSIM_fusion(leaf)
}

#' Run Stage 1 Fusion for a Whole Compositional Group Jointly
#'
#' Fuses a compositional group's members (currently only `"texture"`: clay/sand/silt) jointly via
#' `fuse_texture_group()`, instead of one independent `run_fusion()` call per member -
#' independent fusion measurably breaks sum-to-100. Each member's SSURGO/SOLUS percentiles are
#' disk-cached per property; the joint fusion runs again on every call, so three sequential
#' `run_fusion()` calls for clay, then sand, then silt each fuse the whole group.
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
#' member's config carries the setting. This forces the shared simulation to run even when the
#' members' SSURGO percentiles are cached (the draws that produced them are not kept - see
#' `simulate_ssurgo_mapunit_draws()`'s docs). Unset on every
#' member (default) uses the percentile-reconstruction path; unlike `run_fusion()`, the
#' joint texture-group route does not default to raw draws.
#' @keywords internal
run_fusion_group <- function(aoi_vect, group, composition_groups, property_configs,
                                     top_depth, bottom_depth, parallel = FALSE, n_cores = NULL,
                                     seed = NULL, resampling = c("down", "up")) {
  resampling <- match.arg(resampling)
  member_ids <- group_members(group, composition_groups)
  validate_group_members("run_fusion_group", group, member_ids, property_configs)

  result <- execute_fusion_run(
    aoi_vect, property_configs[member_ids], list(c(top_depth, bottom_depth)),
    prior_source = build_ssurgo_prior_source(seed = seed, parallel = parallel, n_cores = n_cores),
    likelihood_source = build_solus_likelihood_source(),
    groups = stats::setNames(list(member_ids), group), seed = seed, resampling = resampling
  )
  leaves <- lapply(result, `[[`, 1)
  if (is.null(result) || any(vapply(leaves, is.null, logical(1)))) return(NULL)
  leaves
}

#' Run Stage 1 Fusion for Many Properties over an AOI in One Simulation Pass
#'
#' The multi-property / multi-depth-window counterpart of [run_fusion()]: runs the
#' expensive SSURGO Monte Carlo simulation **once** - covering every requested property and every
#' depth window via [simulate_ssurgo_mapunit_draws()]'s `depth_windows` argument - then fuses each
#' property/window against SOLUS. Source percentiles are disk-cached as for [run_fusion()], so a
#' later single-property call for the same AOI/property/window reuses them.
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
  window_names <- vapply(depth_windows, build_depth_window_name, character(1))

  ## --- partition standalone vs compositional-group configs -------------------
  is_group <- vapply(property_configs, function(cfg) !is.null(cfg$composition_group), logical(1))
  group_names <- unique(vapply(property_configs[is_group],
                               function(cfg) cfg$composition_group, character(1)))
  if (length(group_names) && is.null(composition_groups)) {
    stop("run_fusion_multiproperty(): a config sets `composition_group` but `composition_groups` is NULL.")
  }
  for (g in group_names) {
    validate_group_members("run_fusion_multiproperty", g, group_members(g, composition_groups),
                           property_configs)
  }
  groups <- lapply(stats::setNames(nm = group_names), group_members,
                   composition_groups = composition_groups)
  # a config naming a group that does not list it is fused neither with the group nor alone
  stray <- setdiff(names(property_configs)[is_group], unlist(groups, use.names = FALSE))

  result <- execute_fusion_run(
    aoi_vect, property_configs[setdiff(names(property_configs), stray)], depth_windows,
    prior_source = build_ssurgo_prior_source(n_mc = n_mc, seed = seed, parallel = parallel,
                                             n_cores = n_cores),
    likelihood_source = build_solus_likelihood_source(),
    groups = groups, seed = seed, resampling = resampling, verbose = verbose, simplify = simplify
  )
  if (is.null(result)) return(NULL)
  for (id in stray) {
    result[[id]] <- stats::setNames(vector("list", length(window_names)), window_names)
  }
  result[names(property_configs)]
}

#' Stop When a Composition Group Member Has No Property Config
#'
#' @param caller Function name used in the error message.
#' @param group Composition group name.
#' @param member_ids The group's member ids.
#' @param property_configs Named list of property configs.
#' @return `NULL`, invisibly; errors when a member id is not a name of `property_configs`.
#' @keywords internal
validate_group_members <- function(caller, group, member_ids, property_configs) {
  miss <- setdiff(member_ids, names(property_configs))
  if (length(miss)) {
    stop(sprintf("%s(): composition group '%s' member(s) missing from property_configs: %s",
                 caller, group, paste(miss, collapse = ", ")))
  }
  invisible(NULL)
}
