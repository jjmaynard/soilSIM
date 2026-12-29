#' @title Disk Cache for Raster Fusion Fetch Results
#'
#' @description Disk cache shared by the raster fusion pipeline: `build_cache_key()`/`cache_get()`/
#'   `cache_set()`/`CACHE_TTL_SECONDS` are called by `run_fusion()`/`run_fusion_group()`/
#'   `run_fusion_multiproperty()` (`R/core-fusion.R`), `fetch_ssurgo_mukey_raster()`/
#'   `simulate_ssurgo_mapunit_draws()` (`R/adapter-ssurgo-simulate.R`), and (for OSD series
#'   horizons) `fetch_osd_horizons_cached()` (`R/core-simulation.R`).
#'
#'   The implementation follows the disk-RDS cache pattern of
#'   `R/adapter-ssurgo-acquire.R`'s `generate_ssurgo_cache_key()`/`check_ssurgo_cache()`/
#'   `cache_ssurgo_data()` (`digest`-based keying, age/TTL invalidation via file mtime),
#'   generalized to the AOI/property-id/depth/kind shape the raster fusion code uses.
#'
#'   Cache files (`<key>.rds`) live under `tools::R_user_dir("soilSIM", "cache")` (the standard
#'   R >= 4.0 per-package cache location) rather than a caller-supplied directory, since
#'   the orchestrators' own calls (`cache_get(key, CACHE_TTL_SECONDS)`,
#'   `cache_set(key, "ssurgo", data)`) don't thread a directory argument through at all.
#'   There is no explicit purge function: staleness is decided only by the TTL
#'   (`CACHE_TTL_SECONDS`, 30 days); delete files in that directory to force a refresh.
#'
#'   Helpers layered on top (all internal): `mukey_grid_cache_key()` and
#'   `ssurgo_tabular_cache_key()` (depth-independent keys),
#'   `wrap_percentile_list()`/`unwrap_percentile_list()`/`is_valid_percentile_list()`/
#'   `cache_get_valid_percentiles()` (percentile-list values), and
#'   `wrap_nested_rasters()`/`unwrap_nested_rasters()`/`is_valid_group_result()`/
#'   `cache_get_valid_group_result()` (whole fusion results).
#' @name raster_cache
NULL

#' Default Cache Time-To-Live (Seconds)
#'
#' The default maximum age of a cache entry: `30 * 24 * 3600` seconds (30 days). Used as the
#' default `ttl_seconds` of `cache_get()` and of the internal validating getters.
#' @format A numeric scalar.
#' @seealso [cache_get()], [cache_set()], [build_cache_key()]
#' @family raster-fusion
#' @export
CACHE_TTL_SECONDS <- 30 * 24 * 3600

# Part of every build_cache_key() key. Bump it when a change alters what is computed from the same
# AOI, so results cached by older code are not reused.
CACHE_SCHEMA_VERSION <- "v4"

# Directory holding the cache files: tools::R_user_dir("soilSIM", "cache").
#' @noRd
raster_cache_dir <- function() {
  tools::R_user_dir("soilSIM", "cache")
}

#' Build a cache key for one AOI/property/depth-window/kind combination
#'
#' The key is `"raster_"`, the first 12 characters of `digest::digest()` of the AOI's WKT,
#' then `id`, `top_depth`, `bottom_depth`, and `kind`, joined with underscores, with every
#' character outside `[A-Za-z0-9_-]` replaced by `"_"`.
#'
#' Only the WKT of the AOI's FIRST geometry (`terra::geom(aoi_vect, wkt = TRUE)[1]`) is hashed,
#' so a multi-feature `SpatVector` shares keys with its first feature alone; and neither the CRS
#' nor options such as `resampling`/`prior_fusion_method` are part of the key (the orchestrators
#' encode the latter via `kind`, e.g. `"texture_group"` vs `"texture_group_raw_draws"`).
#'
#' @param aoi_vect A `terra::SpatVector` (single-feature AOI).
#' @param id A property id or composition-group name (e.g. `"ph"`, `"texture"`).
#' @param top_depth,bottom_depth Numeric depth bounds in cm.
#' @param kind A short string distinguishing what's cached for this key. Kinds used by the
#'   package: `"ssurgo"`, `"solus"`, `"texture_group"`, `"texture_group_raw_draws"`,
#'   `"posterior"`, `"posterior_raw_draws"`, `"mukey_grid"`, `"ssurgo_tabular"`.
#' @return A character string, safe for use as a filename.
#' @family raster-fusion
#' @export
build_cache_key <- function(aoi_vect, id, top_depth, bottom_depth, kind) {
  aoi_wkt <- terra::geom(aoi_vect, wkt = TRUE)[1]
  aoi_hash <- digest::digest(aoi_wkt)

  key <- paste0("raster_", CACHE_SCHEMA_VERSION, "_", substr(aoi_hash, 1, 12), "_", id, "_",
                top_depth, "_", bottom_depth, "_", kind)
  gsub("[^A-Za-z0-9_-]", "_", key)
}

#' Build a cache key for one AOI's SSURGO mukey grid (depth-independent)
#'
#' A mukey raster depends only on the AOI, not on any depth window, unlike the cached
#' content of `build_cache_key()`'s other callers (percentile-value rasters, aggregated draws).
#' This calls `build_cache_key()` with fixed sentinel depths (`0`, `0`) and id `"mukey"`, so every
#' mukey-grid request for the same AOI maps to the same key (kind `"mukey_grid"`) regardless of the
#' depth window the caller works with. `ssurgo_tabular_cache_key()` applies the same pattern to the
#' raw tabular download.
#' @param aoi_vect A `terra::SpatVector` (single-feature AOI).
#' @return A character string, safe for use as a filename.
#' @keywords internal
mukey_grid_cache_key <- function(aoi_vect) {
  build_cache_key(aoi_vect, "mukey", 0, 0, "mukey_grid")
}

#' Build a cache key for one AOI's raw SSURGO tabular download (depth-independent)
#'
#' `download_ssurgo_tabular()` (`R/adapter-ssurgo-acquire.R`) takes no depth-window argument - it
#' fetches every horizon for every AOI mukey; depth filtering happens later, per call, in
#' `aggregate_depth_window_by_replicate()`. The downloaded tabular data therefore depends only on
#' the AOI (and the fixed default `properties` list every call site uses), not on any depth
#' window. The key uses fixed sentinel depths (`0`, `0`), id `"ssurgo_tabular"` and kind
#' `"ssurgo_tabular"`, so one AOI's tabular download is shared by every depth window and by
#' every orchestrator (e.g. a `run_fusion_multiproperty()` wide-span simulation and a later
#' single-window `run_fusion()` call). Mirrors `mukey_grid_cache_key()`.
#' @param aoi_vect A `terra::SpatVector` (single-feature AOI).
#' @return A character string, safe for use as a filename.
#' @keywords internal
ssurgo_tabular_cache_key <- function(aoi_vect) {
  build_cache_key(aoi_vect, "ssurgo_tabular", 0, 0, "ssurgo_tabular")
}

#' Retrieve a cached value if present and not older than `ttl_seconds`
#'
#' @param key A cache key from `build_cache_key()`.
#' @param ttl_seconds Maximum cache age in seconds before a hit is treated as stale.
#' @return The cached value, or `NULL` on a cache miss/stale entry/read failure.
#' @family raster-fusion
#' @export
cache_get <- function(key, ttl_seconds = CACHE_TTL_SECONDS) {
  cache_file <- file.path(raster_cache_dir(), paste0(key, ".rds"))

  if (!file.exists(cache_file)) {
    return(NULL)
  }

  age_seconds <- as.numeric(difftime(Sys.time(), file.mtime(cache_file), units = "secs"))
  if (age_seconds > ttl_seconds) {
    return(NULL)
  }

  tryCatch(readRDS(cache_file), error = function(e) NULL)
}

#' Store a value in the cache under `key`
#'
#' @param key A cache key from `build_cache_key()`.
#' @param kind Unused; documents intent at call sites. The value is stored keyed only by
#'   `key`, since `build_cache_key()` already encodes `kind`.
#' @param value The R object to cache (anything `saveRDS()` can serialize, including
#'   `terra::SpatRaster` objects via their `wrap()`-compatible representation - see Known
#'   limitation below).
#' @return `TRUE` on success, `FALSE` on a write failure (never errors).
#'
#' @section Known limitation:
#' `terra::SpatRaster`/`SpatVector` objects hold an external pointer to in-memory/on-disk GDAL
#' state that does not survive a plain `saveRDS()`/`readRDS()` round-trip as-is. Callers caching
#' raster values must `terra::wrap()` them first and `terra::unwrap()` on read
#' (`cache_get()`/`cache_set()` do not do this automatically, since not every cached value is a
#' raster - e.g. Monte Carlo draw data frames are not).
#' @family raster-fusion
#' @export
cache_set <- function(key, kind, value) {
  cache_dir <- raster_cache_dir()
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE)
  }

  cache_file <- file.path(cache_dir, paste0(key, ".rds"))

  tryCatch({
    saveRDS(value, cache_file)
    TRUE
  }, error = function(e) FALSE)
}

#' Wrap/unwrap the `SpatRaster`s inside a `list(values = <list of SpatRaster>, probs = )`
#' percentile structure for caching - see `cache_set()`'s `@section Known limitation:`.
#' @param x A `list(values=, probs=)` structure, as returned by `fetch_ssurgo_percentiles()`/
#'   `fetch_solus_percentiles()`.
#' @keywords internal
wrap_percentile_list <- function(x) {
  x$values <- lapply(x$values, terra::wrap)
  x
}
#' @rdname wrap_percentile_list
#' @keywords internal
unwrap_percentile_list <- function(x) {
  x$values <- lapply(x$values, terra::unwrap)
  x
}

#' Validate a `list(values=, probs=)` percentile structure
#'
#' `cache_get()` returns whatever a cache hit's `.rds` deserializes to without checking its shape,
#' so a stale or corrupted cache entry (e.g. left behind by an interrupted run, or written by a
#' since-changed code path) would otherwise be trusted as-is by every `cache_get()` caller
#' downstream. A malformed hit with an empty/missing `probs` is especially dangerous here: it
#' doesn't error where it's read, it silently propagates into `align_percentile_probs()`'s
#' `range()` calls (degrading into "no non-missing arguments to min/max" warnings) and then into
#' `fuse_property_adaptive()`'s `terra::ncell(prior_value_rasters[[1]])` as a cryptic "subscript
#' out of bounds" error, far from the actual cause. This validator lets cache-hit call sites treat
#' a malformed hit as a plain cache miss (re-fetch) instead.
#' @param x A candidate value read from `cache_get()`, already `unwrap_percentile_list()`-ed.
#' @return `TRUE` if `x` has the expected `list(values = <non-empty list of SpatRaster>,
#'   probs = <numeric vector, same length as values, finite, in [0,1]>)` shape, else `FALSE`.
#' @keywords internal
is_valid_percentile_list <- function(x) {
  if (!is.list(x) || is.null(x$values) || is.null(x$probs)) return(FALSE)
  if (!is.list(x$values) || length(x$values) == 0) return(FALSE)
  if (!all(vapply(x$values, inherits, logical(1), what = "SpatRaster"))) return(FALSE)
  if (!is.numeric(x$probs) || length(x$probs) != length(x$values)) return(FALSE)
  if (any(!is.finite(x$probs)) || any(x$probs < 0 | x$probs > 1)) return(FALSE)
  TRUE
}

#' Cache-hit lookup for a `list(values=, probs=)` percentile structure, with shape validation
#'
#' Combines `cache_get()` + `unwrap_percentile_list()` + `is_valid_percentile_list()` into the one
#' safe operation every `fetch_ssurgo_percentiles()`/`fetch_solus_percentiles()` cache-hit call
#' site needs: a malformed or unreadable hit is treated as a cache miss (returns `NULL`, so the
#' caller re-fetches) rather than being trusted as-is - see `is_valid_percentile_list()`'s docs for
#' why that distinction matters.
#' @param key,ttl_seconds Passed through to `cache_get()`.
#' @return The validated, unwrapped `list(values=, probs=)`, or `NULL` on a miss/stale/malformed
#'   entry.
#' @keywords internal
cache_get_valid_percentiles <- function(key, ttl_seconds = CACHE_TTL_SECONDS) {
  cached <- cache_get(key, ttl_seconds)
  if (is.null(cached)) return(NULL)
  tryCatch({
    cached <- unwrap_percentile_list(cached)
    if (is_valid_percentile_list(cached)) cached else NULL
  }, error = function(e) NULL)
}

#' Wrap/unwrap every `SpatRaster` found anywhere inside an arbitrarily-nested list
#'
#' A generic counterpart to `wrap_percentile_list()`/`unwrap_percentile_list()`, for result
#' structures whose shape isn't the fixed `list(values=, probs=)` percentile form - e.g.
#' `run_fusion()`'s return value, which nests `SpatRaster`s at `prior$values`,
#' `likelihood$values`, and inside `posterior` (whose own shape varies by `dist`). Recurses into
#' every list element, replacing each `SpatRaster` with `terra::wrap()`'s `PackedSpatRaster`
#' representation (or the reverse via `terra::unwrap()`) and leaving everything else untouched -
#' directly addresses `cache_set()`'s own `@section Known limitation:` for callers caching a
#' full fusion result rather than a raw percentile fetch.
#'
#' @param x A list, arbitrarily nested, that may contain `SpatRaster` objects at any depth.
#' @return `x`, with every `SpatRaster` replaced by its wrapped/unwrapped equivalent.
#' @keywords internal
wrap_nested_rasters <- function(x) {
  if (inherits(x, "SpatRaster")) {
    terra::wrap(x)
  } else if (is.list(x)) {
    lapply(x, wrap_nested_rasters)
  } else {
    x
  }
}
#' @rdname wrap_nested_rasters
#' @family raster-fusion
#' @export
unwrap_nested_rasters <- function(x) {
  if (inherits(x, "PackedSpatRaster")) {
    terra::unwrap(x)
  } else if (is.list(x)) {
    lapply(x, unwrap_nested_rasters)
  } else {
    x
  }
}

#' Validate a `run_fusion_group()`-shaped cached group result
#'
#' The `run_fusion_group()` counterpart to `is_valid_percentile_list()` - see its docs for
#' why an unvalidated cache hit is dangerous. A valid group result is a named list keyed by every
#' `member_ids` entry, each element carrying a non-`NULL` `posterior`/`dist` (see
#' `run_fusion_group()`'s return-value docs for the full per-member shape).
#' @param x A candidate value read from `cache_get()`, already `unwrap_nested_rasters()`-ed.
#' @param member_ids Character vector of expected member ids (from `group_members()`).
#' @return `TRUE` if `x` has the expected shape, else `FALSE`.
#' @keywords internal
is_valid_group_result <- function(x, member_ids) {
  if (!is.list(x) || !all(member_ids %in% names(x))) return(FALSE)
  all(vapply(x[member_ids], function(m) {
    is.list(m) && !is.null(m$posterior) && !is.null(m$dist)
  }, logical(1)))
}

#' Cache-hit lookup for a `run_fusion_group()` result, with shape validation
#'
#' The nested-group counterpart to `cache_get_valid_percentiles()` - see its docs for the general
#' rationale. Combines `cache_get()` + `unwrap_nested_rasters()` + `is_valid_group_result()`.
#' @param key,ttl_seconds Passed through to `cache_get()`.
#' @param member_ids Passed through to `is_valid_group_result()`.
#' @return The validated, unwrapped group result, or `NULL` on a miss/stale/malformed entry.
#' @keywords internal
cache_get_valid_group_result <- function(key, member_ids, ttl_seconds = CACHE_TTL_SECONDS) {
  cached <- cache_get(key, ttl_seconds)
  if (is.null(cached)) return(NULL)
  tryCatch({
    cached <- unwrap_nested_rasters(cached)
    if (is_valid_group_result(cached, member_ids)) cached else NULL
  }, error = function(e) NULL)
}
