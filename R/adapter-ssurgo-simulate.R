#' @title Raster SSURGO Percentile Prior: Mukey Lookup and Monte Carlo Draws
#'
#' @description The SSURGO half of the raster fusion prior/likelihood pipeline (see
#'   `R/core-fusion.R`): given a `terra::SpatVector` AOI, rasterizes SSURGO map units,
#'   Monte Carlo-simulates per-component soil properties (via
#'   `simulate_component_composition()`/`simulate_cokey_generalized()` in `R/core-simulation.R`),
#'   aggregates to a requested depth window, and rasterizes per-mukey percentiles for
#'   `fuse_property_adaptive()` to consume.
#'
#'   Uses `R/core-correlations.R`'s
#'   `.kssl_property_matrices()`/`.kssl_texture_matrices()` genhz-keyed correlation matrices
#'   directly as `simulate_cokey_generalized()`'s `correlation_matrices`/
#'   `txt_correlation_matrices` arguments (these back `R/sysdata.rda`, built once via
#'   `data-raw/build_kssl_reference_correlations.R`), and `classify_genhz()` for the
#'   generalized-horizon assignment.
#'
#'   `download_ssurgo_tabular()`'s (`R/adapter-ssurgo-acquire.R`) default `properties` and always-included
#'   base columns (`comppct_l/r/h`, all `_l/_r/_h` horizon triplets) already match
#'   `simulate_component_composition()`/`simulate_cokey_generalized()`'s expected SSURGO-stem input vocabulary
#'   directly - the only translation table genuinely needed is `property_to_sim_column()`, mapping
#'   a caller-facing property id to `simulate_cokey_generalized()`'s short-code *output* column
#'   name.
#'
#'   Organic (O) horizons are kept at their true depth (depth 0 is the true ground surface);
#'   this pipeline never calls `remove_organic_layer()`.
#'
#'   Exported: `fetch_ssurgo_mukey_raster()`, `simulate_ssurgo_mapunit_draws()`,
#'   `SSURGO_SIM_PROPERTY_COLUMNS`, `property_to_sim_column()`, `fetch_ssurgo_percentiles()`.
#'   Internal: `infill_ssurgo_data()`, `adjust_one_cokey_depth_trend()`,
#'   `maybe_adjust_soil_data_depth_trend()`, `aggregate_depth_window_by_replicate()`,
#'   `normalize_requested_properties()`, `rasterize_mukey_percentiles()`,
#'   `percentiles_from_draws()`, `lookup_mukey_draws()`, `lookup_mukey_texture_draws()`,
#'   `extract_mukey_joint_ensemble()`.
#' @name ssurgo_simulation
NULL

#' Fetch a Raster of SSURGO Map Unit Keys for an AOI
#'
#' @param aoi_vect A `terra::SpatVector` (projected, e.g. EPSG:5070) - the AOI footprint itself,
#'   not widened to its bounding box (unlike `R/adapter-ssurgo-acquire.R`'s
#'   `process_aoi_and_get_mukeys_working()`, which bbox-widens for its tabular by-mukey-list
#'   query - `soilDB::mukey.wcs()` bbox-clips internally regardless of input polygon shape, so
#'   both resolve to the same extent; passing the footprint here avoids widening the *cached*
#'   grid's extent unnecessarily for callers that only need the AOI itself covered).
#' @return A single-layer, categorical (factor) `terra::SpatRaster` named `"mukey"`, or `NULL` if
#'   the grid fetch returns nothing.
#'
#' @section Implementation note:
#' `soilDB::mukey.wcs()` returns a raster whose cell values are the mukey codes
#' (`unique(values(res))`), so no separate polygon fetch/rasterize step is needed - the
#' function issues exactly one network call per cache miss. The result is disk-cached
#' (`cache.R`, kind `"mukey_grid"`, depth-agnostic key via `mukey_grid_cache_key()`) so
#' repeated calls for the same AOI across separate top-level user calls hit zero network calls.
#' @family raster-fusion
#' @export
fetch_ssurgo_mukey_raster <- function(aoi_vect) {
  cache_key <- mukey_grid_cache_key(aoi_vect)
  cached <- cache_get(cache_key)
  if (!is.null(cached)) {
    cached_raster <- tryCatch(terra::unwrap(cached), error = function(e) NULL)
    if (inherits(cached_raster, "SpatRaster")) return(cached_raster)
  }

  mu <- soilDB::mukey.wcs(aoi = aoi_vect, db = "gssurgo")
  if (is.null(mu)) return(NULL)

  names(mu) <- "mukey"
  mukey_raster <- terra::as.factor(mu)

  cache_set(cache_key, "mukey_grid", terra::wrap(mukey_raster))
  mukey_raster
}

#' Infill Missing Soil Property Values (raster-fusion entry point)
#'
#' Thin wrapper: infills the standard SSURGO property set present in `df` via
#' [process_soil_properties_comprehensive()] - the single infilling orchestrator - restricted to
#' the columns actually present. Kept as a named entry point because the raster-fusion pipeline
#' (`simulate_ssurgo_mapunit_draws()`) calls it with a fixed property vocabulary.
#'
#' @param df A horizon data frame, as returned by `download_ssurgo_tabular()`.
#' @param water_retention_method Passed through to [process_soil_properties_comprehensive()]:
#'   `"saxton_rawls"` (default) derives `wthirdbar`/`wfifteenbar` via the pedotransfer function
#'   where texture + bulk density allow; `"generic"` sends them through the six-strategy hierarchy.
#' @return `df` with missing values infilled where possible.
#' @keywords internal
infill_ssurgo_data <- function(df, water_retention_method = c("saxton_rawls", "generic")) {
  water_retention_method <- match.arg(water_retention_method)

  standard_props <- c("sandtotal", "claytotal", "silttotal", "dbovendry", "om", "rfv",
                      "wthirdbar", "wfifteenbar", "ph1to1h2o", "cec7",
                      "caco3", "ec", "ecec", "gypsum", "sar")
  present <- standard_props[paste0(standard_props, "_r") %in% names(df)]

  process_soil_properties_comprehensive(
    df, properties = present,
    water_retention_method = water_retention_method,
    verbose = FALSE
  )
}

#' Depth-Trend GP Adjustment for a Single Cokey's Data
#'
#' The per-cokey unit of work `maybe_adjust_soil_data_depth_trend()` maps over every cokey,
#' factored out so it can be dispatched to parallel workers unchanged.
#'
#' @param cokey_data Simulation data for a single cokey.
#' @param properties Character vector of property column names to adjust.
#' @param min_depths Minimum distinct depths required to attempt GP fitting.
#' @param config Optional Monte Carlo config, passed through to `apply_local_gp_adjustments()`
#'   - see `maybe_adjust_soil_data_depth_trend()`'s own `config` docs.
#' @return `cokey_data`, depth-trend-adjusted where possible.
#' @keywords internal
adjust_one_cokey_depth_trend <- function(cokey_data, properties, min_depths, config = NULL) {
  n_depths <- length(unique(cokey_data$hzdept_r[!is.na(cokey_data$hzdept_r)]))
  if (n_depths < min_depths) {
    return(cokey_data)
  }
  apply_local_gp_adjustments(cokey_data, properties = properties, min_depths = min_depths, config = config)
}

#' Depth-Trend GP Adjustment, Guarded by `GPfit` Availability
#'
#' Applies `apply_local_gp_adjustments()` (`R/core-gp.R` - fits its own local GP
#' per property from each cokey's own within-simulation depth trend, no pre-supplied GP models
#' needed) per cokey, when `GPfit` is installed and a cokey has enough distinct depths. Cokeys
#' with fewer than `min_depths` distinct depths pass through unadjusted.
#'
#' Each cokey's GP fitting is completely independent of every other cokey's, so this step is
#' embarrassingly parallel and is the dominant cost of the whole
#' SSURGO simulation pipeline (see `apply_local_gp_adjustments()`/`fit_local_gp_model_single()`),
#' so for AOIs with many cokeys, `parallel = TRUE` can give a further speedup roughly proportional
#' to available cores.
#'
#' @param sim_long Long-format simulated data with `cokey`, `hzdept_r`, and property columns.
#' @param properties Character vector of property column names to adjust.
#' @param min_depths Minimum distinct depths required to attempt GP fitting (default 2).
#' @param parallel Logical; if `TRUE`, process cokeys across multiple `future::multisession`
#'   worker processes (default `FALSE`, sequential). Falls back
#'   to sequential processing if the parallel setup itself errors. See `run_parallel_lapply()`
#'   (`R/parallel.R`).
#' @param n_cores Number of worker processes to use when `parallel = TRUE` (default
#'   `max(1, parallel::detectCores() - 1)`).
#' @param config Optional Monte Carlo config, passed through to
#'   `adjust_one_cokey_depth_trend()` -> `apply_local_gp_adjustments()` ->
#'   `apply_gp_depth_trends()`. `config$monte_carlo$vertical_correlation_method` (default
#'   `"joint_copula"`, or `"gp_quantile_retrofit"`) selects the
#'   vertical-correlation method; `NULL` (default) resolves to `"joint_copula"`, matching
#'   `default_monte_carlo_config()`'s own default.
#' @param seed Optional integer. When set, seeds the parallel depth-trend path via
#'   `future.seed`. `NULL` (default) leaves the RNG stream unseeded.
#' @return `sim_long`, depth-trend-adjusted where possible.
#' @keywords internal
maybe_adjust_soil_data_depth_trend <- function(sim_long, properties, min_depths = 2,
                                                parallel = FALSE, n_cores = NULL, config = NULL,
                                                seed = NULL) {
  if (!requireNamespace("GPfit", quietly = TRUE)) {
    warning("GPfit not installed - skipping depth-trend GP adjustment.")
    return(sim_long)
  }

  properties <- intersect(properties, names(sim_long))
  if (length(properties) == 0) {
    return(sim_long)
  }

  if (!parallel) {
    return(
      sim_long |>
        dplyr::group_by(cokey) |>
        dplyr::group_modify(function(cokey_data, ...) {
          adjust_one_cokey_depth_trend(cokey_data, properties, min_depths, config = config)
        }) |>
        dplyr::ungroup()
    )
  }

  cokey_groups <- split(sim_long, sim_long$cokey)

  adjusted <- run_parallel_lapply(
    cokey_groups, adjust_one_cokey_depth_trend,
    properties = properties, min_depths = min_depths, config = config,
    n_cores = n_cores,
    # GPfit::GP_fit()'s internal hyperparameter search is a genetic algorithm and genuinely uses
    # R's RNG internally (confirmed empirically - future_lapply(future.seed = FALSE) raises an
    # "UNRELIABLE VALUE" warning here), despite the fitted result itself being highly stable
    # across runs/searches (see fit_local_gp_model_single()'s gp_control docs). future_seed =
    # TRUE for parallel-safe RNG streams, not FALSE. An explicit integer `seed` (opt-in
    # determinism) is passed straight through as
    # future.seed's L'Ecuyer seed so the parallel path is reproducible too; NULL keeps the
    # random-per-run parallel-safe stream.
    future_seed = if (is.null(seed)) TRUE else seed,
    op_name = "depth-trend adjustment",
    sequential_fallback = function() {
      lapply(cokey_groups, adjust_one_cokey_depth_trend, properties = properties, min_depths = min_depths, config = config)
    }
  )

  dplyr::bind_rows(adjusted)
}

#' Thickness-Weighted Mean of Simulated Properties over a Depth Window
#'
#' For each replicate (a unique combination of `replicate_cols`), averages every property column
#' across that replicate's horizons, weighted by how much of each horizon's thickness overlaps
#' `[top_depth, bottom_depth]`. Horizons with zero overlap contribute nothing.
#'
#' @param sim_long Long-format simulated data with `hzdept_r`/`hzdepb_r` and `replicate_cols`.
#' @param top_depth,bottom_depth Numeric depth window bounds in cm, measured from the true
#'   ground surface (depth 0) - including any organic (O) horizon material present there, not
#'   from the top of the mineral soil. A profile with e.g. a 30 cm-thick O horizon over mineral
#'   soil has that O horizon at `[0, 30]` and its mineral horizon starting at `hzdept_r = 30`; a
#'   `[0, 5]` query returns the organic horizon's own properties, not the underlying mineral
#'   horizon's.
#' @param property_cols Character vector of property columns to aggregate.
#' @param replicate_cols Columns identifying one replicate (default `c("mukey", "cokey",
#'   "simulation_number")`).
#' @return One row per replicate that has any horizon overlapping the window, with `top`/`bottom`
#'   set to the requested window and each property column replaced by its overlap-weighted mean
#'   (`stats::weighted.mean(na.rm = TRUE)` over that replicate's overlapping horizons). Replicates
#'   with no overlap produce no row; if nothing overlaps, a zero-row slice of `sim_long`.
#' @keywords internal
aggregate_depth_window_by_replicate <- function(sim_long, top_depth, bottom_depth, property_cols,
                                                 replicate_cols = c("mukey", "cokey", "simulation_number")) {
  overlap <- pmax(0, pmin(sim_long$hzdepb_r, bottom_depth) - pmax(sim_long$hzdept_r, top_depth))
  sim_long <- sim_long[overlap > 0, , drop = FALSE]
  overlap <- overlap[overlap > 0]

  if (nrow(sim_long) == 0) {
    return(sim_long[0, ])
  }

  sim_long$.weight <- overlap

  sim_long |>
    dplyr::group_by(dplyr::across(dplyr::all_of(replicate_cols))) |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(property_cols), ~ stats::weighted.mean(.x, w = .weight, na.rm = TRUE)),
      .groups = "drop"
    ) |>
    dplyr::mutate(top = top_depth, bottom = bottom_depth)
}

#' Map a Property Id to its Simulated-Data Column Name
#'
#' @param property_id One of `"ph"`, `"ph1to1h2o"`, `"bulk_density"`, `"dbovendry"`,
#'   `"soc"`, `"om"`, `"cec"`, `"cec7"`, `"clay"`, `"claytotal"`/`"clay_total"`, `"sand"`,
#'   `"sandtotal"`/`"sand_total"`, `"silt"`, `"silttotal"`/`"silt_total"`,
#'   `"rock_fragments"`/`"rfv"`/`"fragvol"`,
#'   `"wthirdbar"`/`"water_retention_third_bar"`/`"wr_3b"`,
#'   `"wfifteenbar"`/`"water_retention_15_bar"`/`"wr_15b"`, or `"caco3"`, `"ec"`, `"ecec"`,
#'   `"gypsum"`, `"sar"`.
#' @return The corresponding column name in `simulate_cokey_generalized()`'s output (one of
#'   `"ph"`, `"db"`, `"soc"`, `"cec"`, `"clay_total"`, `"sand_total"`, `"silt_total"`, `"rfv"`,
#'   `"wr_3b"`, `"wr_15b"`, `"caco3"`, `"ec"`, `"ecec"`, `"gypsum"`, `"sar"`). `stop()`s on an
#'   unrecognized id. Note that `"om"` maps to the SOC column (SSURGO organic matter is converted
#'   to SOC-scale inside `simulate_cokey_generalized()`).
#' @family raster-fusion
#' @export
property_to_sim_column <- function(property_id) {
  mapping <- c(
    ph = "ph", ph1to1h2o = "ph",
    bulk_density = "db", dbovendry = "db",
    soc = "soc", om = "soc",
    cec = "cec", cec7 = "cec",
    clay = "clay_total", claytotal = "clay_total", clay_total = "clay_total",
    sand = "sand_total", sandtotal = "sand_total", sand_total = "sand_total",
    silt = "silt_total", silttotal = "silt_total", silt_total = "silt_total",
    rock_fragments = "rfv", rfv = "rfv", fragvol = "rfv",  # `fragvol` = fetchSOLUS()'s rock-fragment id
    # Water retention: simulate_cokey_generalized() already emits `wr_3b`/`wr_15b`
    # (`.kssl_property_name_map` in R/core-correlations.R maps wthirdbar/wfifteenbar to
    # them) and SSURGO_SIM_PROPERTY_COLUMNS lists them, but this id->column map was missing the
    # entries - added so run_fusion()/percentiles_from_draws() can produce water-retention
    # posteriors (needed by remarginalize_awc()).
    water_retention_third_bar = "wr_3b", wthirdbar = "wr_3b", wr_3b = "wr_3b",
    water_retention_15_bar = "wr_15b", wfifteenbar = "wr_15b", wr_15b = "wr_15b",
    # 5 chemistry properties - self-mapping, same as
    # simulate_cokey_generalized()'s param_order names (no SSURGO-stem alias needed; the SOLUS
    # variable name, the SSURGO chorizon column stem, and the id are all identical spellings).
    caco3 = "caco3", ec = "ec", ecec = "ecec", gypsum = "gypsum", sar = "sar"
  )
  if (!property_id %in% names(mapping)) {
    stop(sprintf("property_to_sim_column(): no simulated column mapping for property '%s'.", property_id))
  }
  unname(mapping[property_id])
}

#' Normalize a Requested-Properties Vector to `simulate_cokey_generalized()` Parameter Names
#'
#' Resolves a caller's mixed vocabulary (caller-facing ids like `"clay"`/`"bulk_density"`, SSURGO
#' stems like `"ph1to1h2o"`, `simulate_cokey_generalized()` output columns like `"clay_total"`, or
#' the internal parameter names themselves) into the fixed
#' `c("db","wr_3b","wr_15b","ilr1","ilr2","rfv","ph","cec","soc")` vocabulary that
#' `simulate_cokey_generalized()` gates its per-row `param_list` on.
#'
#' Texture is a coupled all-or-nothing unit: any texture member (`sand`/`silt`/`clay` in any
#' spelling, or `ilr1`/`ilr2` directly) pulls in **both** ILR axes, since
#' `simulate_cokey_generalized()` derives `ilr1`/`ilr2` jointly from one sand+silt+clay draw and
#' only ever adds them as a pair. The only intra-`simulate_cokey_generalized()` derivation is this
#' texture coupling - any future dependency (e.g. a property estimated from another) is expanded
#' here.
#'
#' Total and idempotent: `normalize_requested_properties(normalize_requested_properties(x))` equals
#' `normalize_requested_properties(x)`, so callers (including `simulate_cokey_generalized()` itself)
#' can normalize freely. `NULL` in -> `NULL` out ("simulate everything", the unchanged default).
#'
#' @param requested_properties `NULL`, or a character vector of property identifiers in any of the
#'   accepted vocabularies.
#' @return `NULL`, or a de-duplicated character vector in canonical `param_order` order.
#' @keywords internal
normalize_requested_properties <- function(requested_properties) {
  if (is.null(requested_properties)) return(NULL)

  # Must match simulate_cokey_generalized()'s own param_order exactly (R/core-simulation.R).
  param_order <- c("db", "wr_3b", "wr_15b", "ilr1", "ilr2", "rfv", "ph", "cec", "soc",
                   "caco3", "ec", "ecec", "gypsum", "sar")
  texture_sentinel <- c("ilr1", "ilr2")

  resolve_one <- function(id) {
    if (id %in% texture_sentinel) return(texture_sentinel)
    if (id %in% param_order) return(id)
    col <- property_to_sim_column(id)  # stop()s on an unknown id
    if (col %in% c("clay_total", "sand_total", "silt_total")) return(texture_sentinel)
    col                                # db / wr_3b / wr_15b / rfv / ph / cec / soc
  }

  resolved <- unique(unlist(lapply(requested_properties, resolve_one), use.names = FALSE))
  param_order[param_order %in% resolved]
}

#' Monte Carlo-Simulate SSURGO Property Draws for an AOI
#'
#' Orchestrates the full SSURGO percentile-prior pipeline for one AOI/depth-window: fetch (cached)
#' tabular SSURGO data, infill missing values, derive `genhz`, attach OSD-derived boundary
#' distinctness, simulate component composition
#' (`simulate_component_composition()`) and join it onto horizons, simulate correlated properties per cokey
#' (`simulate_cokey_generalized()`, using the KSSL reference correlation matrices, extended with
#' identity rows/columns for the five chemistry properties), apply the depth-trend GP /
#' vertical-correlation adjustment, then aggregate to the requested depth window(s).
#'
#' Organic (O) horizons are NOT stripped: every horizon keeps its true `hzdept_r`/`hzdepb_r`, so
#' depth 0 is the true ground surface and a `[0, N]` window over an O-horizon profile returns
#' that O horizon's own (organic-appropriate, infilled) properties. `remove_organic_layer()` is
#' not called; it remains available as an explicit, opt-in utility. A `log_message("WARN", ...)`
#' is emitted if any `hzdept_r` is negative (not a valid SSURGO encoding here).
#'
#' @param aoi_vect A `terra::SpatVector` AOI.
#' @param top_depth,bottom_depth Numeric depth window bounds in cm, measured from the true
#'   ground surface (depth 0) - including any organic (O) horizon material present there, not
#'   from the top of the mineral soil. A profile with e.g. a 30 cm-thick O horizon over mineral
#'   soil has that O horizon at `[0, 30]` and its mineral horizon starting at `hzdept_r = 30`; a
#'   `[0, 5]` query returns the organic horizon's own properties, not the underlying mineral
#'   horizon's.
#' @param n_mc Number of triangular draws `simulate_component_composition()` uses per component (default 1000).
#' @param parallel,n_cores Passed through to `maybe_adjust_soil_data_depth_trend()`'s
#'   `parallel`/`n_cores` - the depth-trend GP adjustment step is this function's dominant cost
#'   for AOIs with many cokeys, and each cokey's GP fitting is independent of every other cokey's.
#'   Default `parallel = FALSE` (sequential).
#' @param config Optional Monte Carlo config, passed through to
#'   `maybe_adjust_soil_data_depth_trend()` -> `apply_local_gp_adjustments()` ->
#'   `apply_gp_depth_trends()`. `config$monte_carlo$vertical_correlation_method`
#'   (`"joint_copula"` or `"gp_quantile_retrofit"`) selects this top-level entry
#'   point's vertical-correlation method; `NULL` (default) resolves to `"joint_copula"`,
#'   matching `default_monte_carlo_config()`'s own default.
#' @param mukey_raster Optional, already-fetched `terra::SpatRaster` of mukey codes for this same
#'   `aoi_vect` (e.g. from \code{\link{fetch_ssurgo_mukey_raster}}), passed through to
#'   `download_ssurgo_tabular()` so its tabular fetch reuses it instead of issuing a second,
#'   independent `soilDB::mukey.wcs()` call. Only consulted on a `"ssurgo_tabular"` cache
#'   miss. `NULL` (default): the tabular fetch issues its own call.
#' @param requested_properties `NULL` (default) simulates every recognized property. Otherwise a character vector (any vocabulary `normalize_requested_properties()`
#'   accepts) restricting `simulate_cokey_generalized()` to just those (plus texture coupling) -
#'   the per-cokey GP depth-trend fit then runs once per kept property instead of ~8 times, the
#'   pipeline's dominant saving. A restricted simulation is only *law*-equivalent (not
#'   bit-identical) to slicing the same columns from a full simulation, and only under the default
#'   `vertical_correlation_method = "joint_copula"`; under `"gp_quantile_retrofit"` (not
#'   subset-invariant - its rank retrofit keys off the first property in the list)
#'   `requested_properties` is ignored with a warning and all properties are simulated.
#' @param seed Optional integer. `NULL` (default) keeps the current stochastic behavior. When set,
#'   `set.seed(seed)` runs once at the top (covering the whole sequential RNG stream: component
#'   composition, per-cokey property/texture draws, sequential depth-trend), and the parallel
#'   depth-trend path uses it as `future.seed`'s L'Ecuyer seed. Determinism is **conditional** on
#'   identical upstream SSURGO data (`download_ssurgo_tabular()` can change over time) and does
#'   **not** make a `requested_properties` subset bit-identical to a full simulation.
#' @param depth_windows Optional list of `c(top, bottom)` numeric pairs. `NULL` (default) - one
#'   aggregation over `[top_depth, bottom_depth]`, returning a single data frame. When supplied, the (expensive) per-horizon simulation runs once and is then
#'   aggregated once per window, returning a **named list** of data frames (names `"top-bottom"`).
#'   `top_depth`/`bottom_depth` are ignored in this mode - pass the overall span for them. Built for
#'   `extract_mukey_joint_ensemble()`, which needs the SOLUS depth windows from one simulation.
#' @return With `depth_windows = NULL`: a data frame, one row per `mukey`/`cokey`/`simulation_number`
#'   replicate, with simulated property columns aggregated over the depth window - or `NULL` if the
#'   tabular fetch fails. With `depth_windows` supplied: a named list of such data frames, one per
#'   window (or `NULL` on fetch failure). Minor components that `download_ssurgo_tabular()`'s
#'   underlying query would otherwise drop entirely (real `comppct`, zero `chorizon` rows in SDA)
#'   are included transparently here whenever an AOI sibling let them be recovered - see
#'   `download_ssurgo_tabular()`'s "Component recovery" section.
#' @section Cache invalidation:
#' This function's own disk cache (`build_cache_key()`/`cache_get()`/`cache_set()` via
#' `ssurgo_tabular_cache_key()`) is keyed by `aoi_vect` **only** - `download_ssurgo_tabular()`
#' takes no depth-window argument and fetches every horizon for every AOI mukey - and is
#' separate from `download_ssurgo_tabular()`'s own `cache_dir` parameter (always `NULL` here).
#' One AOI's tabular download is shared across every depth window/call requested for that AOI.
#' Clear the cache entry (or the whole cache directory) to force a fresh fetch.
#'
#' This function's SIMULATED output is not disk-cached: every call re-simulates fresh random
#' draws. Raw-draws fusion reuses draws in memory within one `run_fusion()` call
#' (computed once, used for both the percentile cache and `lookup_mukey_draws()`); see also
#' `run_fusion_group()`'s `shared_draws` pattern.
#' @seealso `SSURGO_SIM_PROPERTY_COLUMNS`, `fetch_ssurgo_percentiles()`
#' @family raster-fusion
#' @export
simulate_ssurgo_mapunit_draws <- function(aoi_vect, top_depth, bottom_depth, n_mc = 1000,
                                           parallel = FALSE, n_cores = NULL, config = NULL,
                                           mukey_raster = NULL, depth_windows = NULL,
                                           requested_properties = NULL, seed = NULL) {
  # Opt-in determinism: seed the global RNG stream once, up front. R's RNG is a single stream, so
  # this one call covers simulate_component_composition(), every per-cokey simulate_cokey_generalized(), the
  # texture sub-sim, and the sequential joint-copula depth-trend step. The parallel depth-trend
  # path is seeded separately via maybe_adjust_soil_data_depth_trend(seed=) -> future.seed.
  # Determinism is conditional on identical upstream SSURGO data (download_ssurgo_tabular() can
  # return different rows over time) and does NOT make a requested_properties subset bit-identical
  # to a full simulation (fewer columns -> the RNG stream is consumed differently).
  if (!is.null(seed)) set.seed(seed)

  req_props <- normalize_requested_properties(requested_properties)
  if (!is.null(req_props) &&
      identical(config$monte_carlo$vertical_correlation_method, "gp_quantile_retrofit")) {
    warning("simulate_ssurgo_mapunit_draws(): requested_properties ignored under ",
            "'gp_quantile_retrofit' (not subset-invariant); simulating all properties.")
    req_props <- NULL
  }

  # download_ssurgo_tabular()/process_aoi_and_get_mukeys_working() (R/adapter-ssurgo-acquire.R)
  # always assume their aoi_wkt argument is lon/lat EPSG:4326 (hardcoded there), regardless of
  # aoi_vect's actual CRS - extracting WKT directly from an already-projected aoi_vect (e.g.
  # EPSG:5070, as this pipeline's other functions expect) would silently mislabel projected
  # meter coordinates as degrees, producing an invalid request. Reproject to EPSG:4326 first.
  aoi_wkt <- terra::geom(terra::project(aoi_vect, "epsg:4326"), wkt = TRUE)[1]

  # Depth-independent (L1 fix): download_ssurgo_tabular() takes no depth-window argument at all,
  # so this cache is keyed by AOI alone (ssurgo_tabular_cache_key()'s fixed-sentinel pattern) -
  # one AOI's tabular download is now shared across every window/call requested for it, not
  # fragmented into one unusable copy per distinct window.
  cache_key <- ssurgo_tabular_cache_key(aoi_vect)
  hz_data <- cache_get(cache_key)

  if (is.null(hz_data)) {
    # download_ssurgo_tabular() returns list(ssurgo_data=, mu=, metadata=, ...), not a bare
    # data frame - unwrap it here.
    download_result <- tryCatch(
      download_ssurgo_tabular(aoi_wkt, cache_dir = NULL, verbose = FALSE, mukey_raster = mukey_raster),
      error = function(e) NULL
    )
    if (is.null(download_result) || is.null(download_result$ssurgo_data) || nrow(download_result$ssurgo_data) == 0) {
      return(NULL)
    }
    hz_data <- download_result$ssurgo_data
    cache_set(cache_key, "ssurgo_tabular", hz_data)
  }

  hz_data <- infill_ssurgo_data(hz_data)

  # Organic (O) horizons are represented at their true depth, not stripped/reanchored to a
  # mineral-surface datum - see remove_organic_layer()'s roxygen for why that was actively wrong
  # for genuine organic soil material, and classify_horizon_material()/
  # related_property_estimation()'s organic branches (R/utils.R, R/adapter-ssurgo-infill.R) for
  # how organic horizons get organic-appropriate property estimates instead.
  #
  # SSURGO's real chorizon table never encodes negative hzdept_r for O horizons (that convention
  # only ever applied to the reanchoring this pipeline no longer does) - warn rather than
  # silently mis-slicing depth windows if it's ever seen.
  if (any(hz_data$hzdept_r < 0, na.rm = TRUE)) {
    log_message("WARN", "Negative hzdept_r found in SSURGO data - unexpected encoding, depths not reanchored",
                category = "Simulation")
  }

  hz_data$genhz <- classify_genhz(hz_data$hzname)

  # Attach OSD-derived boundary distinctness (bound_sd) so the vertical-correlation depth kernel
  # can gate against genuine horizon discontinuities - degrades to bound_sd = NA (no gating)
  # on OSD lookup failure, never blocks the
  # rest of this pipeline. Genhz-generic (per soil-series x generalized-horizon-group), not
  # cokey-specific - SSURGO's chorizon table has no per-cokey boundary-distinctness field
  # (per the SSURGO 2.2.6 schema), so this genhz-generic value is the only data source
  # available.
  hz_data <- attach_osd_boundary_distinctness(hz_data)

  component_data <- simulate_component_composition(hz_data, n_simulations = n_mc)
  hz_data <- dplyr::left_join(
    hz_data, component_data[, c("cokey", "sim_comppct")],
    by = "cokey"
  )

  # Extend each genhz's raw 9x9 KSSL matrix to cover the full param_order vocabulary (14 names as
  # matching simulate_cokey_generalized()'s param_order, R/core-simulation.R) via
  # build_kssl_fallback_matrix() - the 5 chemistry properties have no KSSL-fit entry, so this
  # overlays the real 9x9 submatrix unchanged and adds them as identity (uncorrelated). Built
  # once here (not per-cokey/per-row) since it's deterministic given genhz alone; when real KSSL
  # data for those 5 properties becomes available and the reference matrix is re-fit,
  # build_kssl_fallback_matrix() picks it up automatically with no change needed here.
  full_param_order <- c("db", "wr_3b", "wr_15b", "ilr1", "ilr2", "rfv", "ph", "cec", "soc",
                        "caco3", "ec", "ecec", "gypsum", "sar")
  property_matrices <- stats::setNames(
    lapply(names(.kssl_property_matrices()), function(g) {
      build_kssl_fallback_matrix(full_param_order, genhz = g)
    }),
    names(.kssl_property_matrices())
  )
  texture_matrices <- .kssl_texture_matrices()

  sim_results <- lapply(unique(hz_data$cokey), function(ck) {
    sim_cokey <- hz_data[hz_data$cokey == ck, , drop = FALSE]
    tryCatch(
      simulate_cokey_generalized(sim_cokey, property_matrices, texture_matrices,
                                 requested_properties = req_props),
      error = function(e) {
        message("simulate_ssurgo_mapunit_draws(): skipping cokey ", ck, ": ", e$message)
        NULL
      }
    )
  })
  # dplyr::bind_rows() (not base do.call(rbind, ...)) - one cokey can come back with
  # texture columns (sand_total/silt_total/clay_total) while another lacks them entirely
  # (e.g. every one of its rows had a texture triplet with a leftover NA - see
  # simulate_cokey_generalized()'s own per-row texture tryCatch()). Base rbind() requires
  # identical columns across all inputs and would otherwise drop the WHOLE mukey's data by
  # erroring here. bind_rows() unions columns, filling NA where a given cokey has none.
  sim_long <- dplyr::bind_rows(sim_results)

  if (is.null(sim_long) || nrow(sim_long) == 0) {
    return(NULL)
  }

  property_cols <- intersect(SSURGO_SIM_PROPERTY_COLUMNS, names(sim_long))
  sim_long <- maybe_adjust_soil_data_depth_trend(sim_long, property_cols,
                                                  parallel = parallel, n_cores = n_cores,
                                                  config = config, seed = seed)

  if (is.null(depth_windows)) {
    return(aggregate_depth_window_by_replicate(
      sim_long, top_depth, bottom_depth, property_cols,
      replicate_cols = c("mukey", "cokey", "simulation_number")
    ))
  }

  stats::setNames(
    lapply(depth_windows, function(w) {
      aggregate_depth_window_by_replicate(
        sim_long, w[[1]], w[[2]], property_cols,
        replicate_cols = c("mukey", "cokey", "simulation_number")
      )
    }),
    vapply(depth_windows, build_depth_window_name, character(1))
  )
}

#' Simulated Property Columns Aggregated by the SSURGO Pipeline
#'
#' The fixed set of simulated property columns (`simulate_cokey_generalized()` output names)
#' that `simulate_ssurgo_mapunit_draws()` depth-trend-adjusts and aggregates, and the default
#' `properties` of `extract_mukey_joint_ensemble()`: `"db"`, `"wr_3b"`, `"wr_15b"`, `"rfv"`,
#' `"ph"`, `"cec"`, `"soc"`, `"sand_total"`, `"silt_total"`, `"clay_total"`, `"caco3"`, `"ec"`,
#' `"ecec"`, `"gypsum"`, `"sar"`.
#' @format A character vector of length 15.
#' @seealso [simulate_ssurgo_mapunit_draws()], [property_to_sim_column()]
#' @family raster-fusion
#' @export
SSURGO_SIM_PROPERTY_COLUMNS <- c("db", "wr_3b", "wr_15b", "rfv", "ph", "cec", "soc",
                                  "sand_total", "silt_total", "clay_total",
                                  "caco3", "ec", "ecec", "gypsum", "sar")

#' Merge Per-Mukey Percentile Values onto a Mukey Raster
#'
#' @param mukey_raster A categorical (factor) mukey `terra::SpatRaster` from
#'   `fetch_ssurgo_mukey_raster()`.
#' @param percentile_by_mukey A data frame with a `mukey` column and one column per percentile
#'   (e.g. `P05`, `P25`, `P50`, `P75`, `P95`).
#' @return A named list of single-layer `terra::SpatRaster`s, one per percentile column.
#' @keywords internal
rasterize_mukey_percentiles <- function(mukey_raster, percentile_by_mukey) {
  # terra::cats()'s first column is the raster's internal numeric factor ID (must stay first -
  # levels<- requires it); the SECOND column holds the actual category labels (here, the mukey
  # codes) as CHARACTER, not numeric - both confirmed empirically (as.factor()/cats()'s exact
  # column shape isn't documented precisely enough to assume). dplyr::left_join() (not base
  # merge(), which reorders the `by` column to the front and breaks the "ID must stay first" rule)
  # preserves that column order.
  cats_table <- terra::cats(mukey_raster)[[1]]
  mukey_col <- names(cats_table)[2]

  percentile_cols <- setdiff(names(percentile_by_mukey), "mukey")
  percentile_by_mukey[[mukey_col]] <- as.character(percentile_by_mukey$mukey)

  merged <- dplyr::left_join(cats_table, percentile_by_mukey[, c(mukey_col, percentile_cols)], by = mukey_col)
  levels(mukey_raster) <- merged

  value_stack <- terra::catalyze(mukey_raster)

  stats::setNames(
    lapply(percentile_cols, function(p) value_stack[[p]]),
    percentile_cols
  )
}

#' Compute Per-Mukey Percentile Rasters from Already-Simulated SSURGO Draws
#'
#' The quantile/rasterize half of [fetch_ssurgo_percentiles()], factored out so a single shared
#' [simulate_ssurgo_mapunit_draws()] result can be reused across multiple properties instead of
#' resimulating once per property - `simulate_cokey_generalized()` already simulates every
#' recognized property jointly in one pass per cokey, so a caller that needs several properties
#' from the same AOI/depth window (e.g. `run_fusion_group()`'s texture members) only needs
#' to run the (expensive) simulation once and call this per property afterward.
#'
#' @param mukey_raster A categorical (factor) mukey `terra::SpatRaster` from
#'   `fetch_ssurgo_mukey_raster()`.
#' @param draws A data frame from `simulate_ssurgo_mapunit_draws()`, for the same AOI/depth
#'   window `mukey_raster` covers.
#' @param property_id One of `property_to_sim_column()`'s recognized ids.
#' @param probs Percentile probabilities to compute (default `c(0.05, 0.25, 0.5, 0.75, 0.95)`).
#' @return `list(values = <named list of percentile-value SpatRasters>, probs = probs)`, or `NULL`
#'   if `property_id`'s simulated column isn't present in `draws`.
#' @keywords internal
#' @family raster-fusion
percentiles_from_draws <- function(mukey_raster, draws, property_id,
                                    probs = c(0.05, 0.25, 0.5, 0.75, 0.95)) {
  sim_col <- property_to_sim_column(property_id)
  if (!sim_col %in% names(draws)) return(NULL)

  percentile_names <- sprintf("P%02d", round(probs * 100))
  by_mukey <- draws |>
    dplyr::group_by(mukey) |>
    dplyr::summarise(q = list(stats::quantile(.data[[sim_col]], probs = probs, na.rm = TRUE)), .groups = "drop")
  q_mat <- do.call(rbind, by_mukey$q)
  colnames(q_mat) <- percentile_names
  percentile_by_mukey <- cbind(mukey = by_mukey$mukey, as.data.frame(q_mat))

  values <- rasterize_mukey_percentiles(mukey_raster, percentile_by_mukey)

  list(values = values, probs = probs)
}

#' Raw Per-Mukey Monte Carlo Draws, Keyed by Mukey (Not Collapsed to Percentiles)
#'
#' The raw-draws analogue of \code{\link{percentiles_from_draws}}: groups `draws` by `mukey` the
#' same way, but keeps each mukey's full vector of simulated values instead of collapsing it to a
#' handful of quantiles. This is what lets raster-fusion routes (`R/core-fusion.R`'s
#' `fuse_general_kde()`/`fuse_closed_form()`, used when `prior_fusion_method = "raw_draws"` is
#' explicit or defaulted by `resolve_want_raw_draws()`) fuse directly against the real empirical
#' distribution computed once per unique mukey, rather than resampling a lower-fidelity
#' reconstruction from just a few percentile values.
#'
#' @param draws A data frame from \code{\link{simulate_ssurgo_mapunit_draws}}, for the same
#'   AOI/depth window the caller's mukey raster covers.
#' @param property_id One of \code{\link{property_to_sim_column}}'s recognized ids.
#' @return A named list keyed by mukey (as character), each element a numeric vector of that
#'   mukey's simulated values (across every cokey/replicate) - or `NULL` if `property_id`'s
#'   simulated column isn't present in `draws`.
#' @keywords internal
lookup_mukey_draws <- function(draws, property_id) {
  sim_col <- property_to_sim_column(property_id)
  if (!sim_col %in% names(draws)) return(NULL)

  by_mukey <- draws |>
    dplyr::group_by(mukey) |>
    dplyr::summarise(values = list(.data[[sim_col]][is.finite(.data[[sim_col]])]), .groups = "drop")

  stats::setNames(by_mukey$values, as.character(by_mukey$mukey))
}

#' Raw Per-Mukey JOINT Texture Draws, Keyed by Mukey (clay/sand/silt Row-Aligned)
#'
#' The texture-group counterpart of \code{\link{lookup_mukey_draws}}: instead of one property's
#' values, returns the row-aligned `(clay_total, sand_total, silt_total)` TRIPLES simulated
#' together for the same cokey/replicate. This preserves the real cross-property correlation
#' between the three fractions (from `simulate_cokey_generalized()`'s KSSL texture correlation
#' matrix) - something `fuse_texture_group()`'s current percentile-reconstruction fusion discards
#' entirely, since it draws each fraction independently from its own marginal
#' percentile-derived normal. Used by `fuse_texture_group_batch_core()`'s `prior_fusion_method =
#' "raw_draws"` opt-in.
#'
#' @param draws A data frame from \code{\link{simulate_ssurgo_mapunit_draws}}, for the same
#'   AOI/depth window the caller's mukey raster covers.
#' @return A named list keyed by mukey (as character), each element a matrix with columns
#'   `clay_total`/`sand_total`/`silt_total` (one row per cokey/replicate with a complete texture
#'   triplet for that row - rows with any missing fraction, e.g. a cokey where texture simulation
#'   failed for that replicate, are dropped rather than kept partially). `NULL` if `draws` doesn't
#'   carry all three texture columns at all (e.g. no member of the AOI's data had texture data).
#' @keywords internal
lookup_mukey_texture_draws <- function(draws) {
  texture_cols <- c("clay_total", "sand_total", "silt_total")
  if (!all(texture_cols %in% names(draws))) return(NULL)

  complete <- stats::complete.cases(draws[, texture_cols])
  draws <- draws[complete, , drop = FALSE]
  if (nrow(draws) == 0) return(NULL)

  by_mukey <- split(draws[, texture_cols], draws$mukey)
  lapply(by_mukey, function(d) {
    m <- as.matrix(d)
    rownames(m) <- NULL
    m
  })
}

#' Per-Mukey Joint Multivariate Profile Ensemble at Several Depth Windows
#'
#' The multi-property, multi-depth-window analogue of \code{\link{lookup_mukey_draws}} /
#' \code{\link{lookup_mukey_texture_draws}}: runs the (expensive) SSURGO Monte Carlo once via
#' \code{\link{simulate_ssurgo_mapunit_draws}} and returns, per mukey, the **retained bag of joint
#' realizations** - every simulated property together, row-aligned across depth windows, so the
#' KSSL cross-property and cross-depth rank structure is preserved. This is the input to
#' `remarginalize_ensemble_to_posterior()` (`R/core-fusion.R`), which transforms each
#' pixel's marginals to a fused posterior while keeping this ensemble's empirical copula.
#'
#' Replicates are aligned across windows on `(cokey, simulation_number)`; a replicate that has no
#' thickness overlap with some window (so no aggregate there) is dropped from that mukey entirely,
#' keeping every window's matrix the same number of rows.
#'
#' @param aoi_vect A `terra::SpatVector` AOI.
#' @param depth_windows Non-empty list of `c(top, bottom)` numeric pairs (cm, `bottom > top`).
#' @param n_mc,parallel,n_cores,config Passed through to \code{\link{simulate_ssurgo_mapunit_draws}}.
#' @param mukey_raster Optional already-fetched mukey raster for this AOI (cache hit otherwise).
#' @param draws_by_window Optional pre-computed `simulate_ssurgo_mapunit_draws(..., depth_windows =)`
#'   result (named list of per-window data frames) - supply to reuse an existing simulation or to
#'   test offline; when given, `aoi_vect`/`n_mc`/`parallel`/`n_cores`/`config` are unused.
#' @param properties Property columns to retain (default \code{SSURGO_SIM_PROPERTY_COLUMNS}); the
#'   returned `properties` element is the subset actually present for this AOI.
#' @param requested_properties Passed through to `simulate_ssurgo_mapunit_draws()` to restrict the
#'   simulation itself (as opposed to `properties`, which only filters columns after the fact).
#'   `NULL` (default) restricts to `properties`; ignored when `draws_by_window` is supplied.
#' @param seed Optional integer for opt-in determinism, forwarded to
#'   `simulate_ssurgo_mapunit_draws()`; ignored when `draws_by_window` is supplied.
#' @return `list(by_mukey = <named list, keyed by mukey code>, properties = <character>,
#'   depth_windows = , window_names = , mukey_raster = )`. Each `by_mukey` element is
#'   `list(windows = <named list of [n_replicate x n_property] matrices, one per window>,
#'   replicate_key = data.frame(cokey, simulation_number))`. `NULL` if the simulation fails or no
#'   mukey has a replicate spanning every window.
#' @seealso `remarginalize_ensemble_to_posterior()`, \code{\link{lookup_mukey_draws}}
#' @keywords internal
extract_mukey_joint_ensemble <- function(aoi_vect, depth_windows, n_mc = 1000,
                                          parallel = FALSE, n_cores = NULL, config = NULL,
                                          mukey_raster = NULL, draws_by_window = NULL,
                                          properties = SSURGO_SIM_PROPERTY_COLUMNS,
                                          requested_properties = NULL, seed = NULL) {
  ok_pair <- function(w) length(w) == 2 && is.numeric(w) && is.finite(w[[1]]) &&
    is.finite(w[[2]]) && w[[2]] > w[[1]]
  if (!is.list(depth_windows) || length(depth_windows) == 0 ||
      !all(vapply(depth_windows, ok_pair, logical(1)))) {
    stop("extract_mukey_joint_ensemble(): `depth_windows` must be a non-empty list of c(top, bottom) numeric pairs with bottom > top.")
  }

  if (is.null(mukey_raster) && is.null(draws_by_window)) {
    mukey_raster <- fetch_ssurgo_mukey_raster(aoi_vect)
    if (is.null(mukey_raster)) return(NULL)
  }

  if (is.null(draws_by_window)) {
    span <- range(unlist(depth_windows))
    draws_by_window <- simulate_ssurgo_mapunit_draws(
      aoi_vect, top_depth = span[1], bottom_depth = span[2],
      n_mc = n_mc, parallel = parallel, n_cores = n_cores, config = config,
      mukey_raster = mukey_raster, depth_windows = depth_windows,
      requested_properties = if (is.null(requested_properties)) properties else requested_properties,
      seed = seed
    )
  }
  if (is.null(draws_by_window)) return(NULL)
  if (is.null(names(draws_by_window))) {
    names(draws_by_window) <- vapply(depth_windows, build_depth_window_name, character(1))
  }

  window_names <- names(draws_by_window)
  present_props <- Reduce(intersect, lapply(draws_by_window, function(df) intersect(properties, names(df))))
  if (length(present_props) == 0) return(NULL)

  all_mukeys <- unique(unlist(lapply(draws_by_window, function(df) as.character(df$mukey))))
  sep <- "::"

  by_mukey <- stats::setNames(lapply(all_mukeys, function(mk) {
    per_window <- lapply(draws_by_window, function(df) {
      sub <- df[as.character(df$mukey) == mk, , drop = FALSE]
      sub[order(sub$cokey, sub$simulation_number), , drop = FALSE]
    })
    keys <- lapply(per_window, function(sub) paste(sub$cokey, sub$simulation_number, sep = sep))
    common <- Reduce(intersect, keys)
    if (length(common) == 0) return(NULL)

    windows <- stats::setNames(lapply(seq_along(per_window), function(i) {
      sub <- per_window[[i]][match(common, keys[[i]]), , drop = FALSE]
      m <- as.matrix(sub[, present_props, drop = FALSE])
      rownames(m) <- NULL
      m
    }), window_names)

    key_split <- do.call(rbind, strsplit(common, sep, fixed = TRUE))
    list(
      windows = windows,
      replicate_key = data.frame(cokey = key_split[, 1],
                                  simulation_number = as.integer(key_split[, 2]),
                                  stringsAsFactors = FALSE)
    )
  }), all_mukeys)

  by_mukey <- Filter(Negate(is.null), by_mukey)
  if (length(by_mukey) == 0) return(NULL)

  list(
    by_mukey = by_mukey,
    properties = present_props,
    depth_windows = depth_windows,
    window_names = window_names,
    mukey_raster = mukey_raster
  )
}

#' Fetch SSURGO Percentile-Value Rasters for an AOI
#'
#' The top-level SSURGO "prior" entry point for `R/core-fusion.R`'s `fuse_property_adaptive()`:
#' rasterizes map units, Monte Carlo-simulates the requested property, and returns per-cell
#' percentile-value rasters in the `list(values=, probs=)` shape `fuse_property_adaptive()` expects.
#'
#' @param aoi_vect A `terra::SpatVector` AOI.
#' @param property_id One of `property_to_sim_column()`'s recognized ids.
#' @param top_depth,bottom_depth Numeric depth window bounds in cm, measured from the true
#'   ground surface (depth 0) - including any organic (O) horizon material present there, not
#'   from the top of the mineral soil. A profile with e.g. a 30 cm-thick O horizon over mineral
#'   soil has that O horizon at `[0, 30]` and its mineral horizon starting at `hzdept_r = 30`; a
#'   `[0, 5]` query returns the organic horizon's own properties, not the underlying mineral
#'   horizon's.
#' @param probs Percentile probabilities to compute (default `c(0.05, 0.25, 0.5, 0.75, 0.95)`).
#' @param n_mc Number of triangular draws per component (default 1000).
#' @param parallel,n_cores Passed through to `simulate_ssurgo_mapunit_draws()`'s
#'   `parallel`/`n_cores` - the per-cokey depth-trend GP fitting step is this function's
#'   dominant cost for AOIs with many cokeys. Default `parallel = FALSE` (sequential).
#' @param requested_properties Passed through to `simulate_ssurgo_mapunit_draws()` to restrict the
#'   simulation. Default `NULL` here means "just `property_id`" (this function only ever reads one
#'   property's column back out), so a bare call simulates only what it needs. Pass an explicit
#'   vector to keep extra properties in the shared draws (e.g. a caller reusing them). `NULL`
#'   is the "just this property" shortcut, not "all".
#' @param seed Optional integer for opt-in determinism, forwarded to
#'   `simulate_ssurgo_mapunit_draws()`. `NULL` (default) = current stochastic behavior.
#' @return `list(values = <named list of percentile-value SpatRasters>, probs = probs)`, or `NULL`
#'   if the mukey raster or the Monte Carlo draws are unavailable for this AOI.
#' @family raster-fusion
#' @export
fetch_ssurgo_percentiles <- function(aoi_vect, property_id, top_depth, bottom_depth,
                                      probs = c(0.05, 0.25, 0.5, 0.75, 0.95), n_mc = 1000,
                                      parallel = FALSE, n_cores = NULL,
                                      requested_properties = NULL, seed = NULL) {
  mukey_raster <- fetch_ssurgo_mukey_raster(aoi_vect)
  if (is.null(mukey_raster)) return(NULL)

  req_props <- if (is.null(requested_properties)) property_id else requested_properties
  draws <- simulate_ssurgo_mapunit_draws(aoi_vect, top_depth, bottom_depth, n_mc,
                                          parallel = parallel, n_cores = n_cores,
                                          mukey_raster = mukey_raster,
                                          requested_properties = req_props, seed = seed)
  if (is.null(draws) || nrow(draws) == 0) return(NULL)

  percentiles_from_draws(mukey_raster, draws, property_id, probs)
}

#' SSURGO as a Fusion Source
#'
#' The prior adapter for `execute_fusion_run()`; see `build_solus_likelihood_source()` for what a fusion
#' source is. One `fetch()` fetches the mukey raster and runs one Monte Carlo simulation covering
#' every config and depth window. The simulated property is the config's `solus_variable`, or its
#' `id` when that is absent.
#' @param n_mc,seed,parallel,n_cores Passed to `simulate_ssurgo_mapunit_draws()`. `n_mc` and `seed`
#'   are part of the source's `cache_kind`.
#' @return A fusion source.
#' @keywords internal
build_ssurgo_prior_source <- function(n_mc = 1000, seed = NULL, parallel = FALSE, n_cores = NULL) {
  property_of <- function(cfg) if (!is.null(cfg$solus_variable)) cfg$solus_variable else cfg$id

  fetch <- function(aoi_vect, configs, depth_windows, draws_for = character(), joint = list()) {
    mukey_raster <- fetch_ssurgo_mukey_raster(aoi_vect)
    if (is.null(mukey_raster)) return(NULL)
    span <- range(unlist(depth_windows))
    draws <- simulate_ssurgo_mapunit_draws(
      aoi_vect, top_depth = span[1], bottom_depth = span[2], n_mc = n_mc,
      parallel = parallel, n_cores = n_cores, mukey_raster = mukey_raster,
      depth_windows = depth_windows,
      requested_properties = unique(vapply(configs, property_of, character(1), USE.NAMES = FALSE)),
      seed = seed
    )
    if (is.null(draws)) return(NULL)
    window_names <- vapply(depth_windows, build_depth_window_name, character(1))

    percentiles <- lapply(configs, function(cfg) {
      stats::setNames(lapply(window_names, function(w) {
        percentiles_from_draws(mukey_raster, draws[[w]], property_of(cfg))
      }), window_names)
    })

    member_order <- function(by_unit, members) {
      columns <- vapply(members, function(id) property_to_sim_column(property_of(configs[[id]])),
                        character(1))
      lapply(by_unit, function(m) m[, columns, drop = FALSE])
    }
    window_draws <- function(dw) {
      texture <- if (length(joint)) lookup_mukey_texture_draws(dw)
      list(
        unit_raster = mukey_raster,
        property = stats::setNames(
          lapply(draws_for, function(id) lookup_mukey_draws(dw, property_of(configs[[id]]))),
          draws_for
        ),
        joint = if (!is.null(texture)) lapply(joint, function(members) member_order(texture, members))
      )
    }

    list(percentiles = percentiles,
         draws = stats::setNames(lapply(window_names, function(w) window_draws(draws[[w]])),
                                 window_names))
  }

  list(name = "ssurgo",
       cache_kind = sprintf("ssurgo_n%s_s%s", format(n_mc, scientific = FALSE),
                            if (is.null(seed)) "none" else format(seed, scientific = FALSE)),
       variable = property_of, has_draws = TRUE, fetch = fetch)
}
