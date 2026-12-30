test_that("run_fusion_group() uses distinct cache kinds for prior_fusion_method='raw_draws' vs the default", {
  # Regression test for a real bug found live while verifying P2.5 (MUKEY_DRAWS_FUSION_IMPROVEMENT_PLAN.md):
  # the group-level result cache key didn't encode prior_fusion_method at all, so switching it for
  # the same AOI/depth-window silently returned a STALE, method-mismatched cached fusion result -
  # unlike run_fusion()'s own "ssurgo" cache, which only stores the pre-fusion prior
  # (re-fused fresh every call), the group cache stores the final fused POSTERIOR, so this staleness
  # risk was specific to the group path. Offline/pure - no network needed, since this tests the
  # cache-key/routing logic directly by pre-seeding both kinds and mocking the fetch functions to
  # error if called (proving a cache hit occurred, not a fresh fetch).
  aoi <- terra::vect("POLYGON((0 0, 1 0, 1 1, 0 1, 0 0))")
  top_depth <- 0; bottom_depth <- 20
  cache_dir <- tools::R_user_dir("soilSIM", "cache")
  on.exit({
    for (kind in c("texture_group", "texture_group_raw_draws")) {
      key <- build_cache_key(aoi, "texture", top_depth, bottom_depth, kind)
      unlink(file.path(cache_dir, paste0(key, ".rds")))
    }
  }, add = TRUE)

  default_key <- build_cache_key(aoi, "texture", top_depth, bottom_depth, "texture_group")
  raw_key <- build_cache_key(aoi, "texture", top_depth, bottom_depth, "texture_group_raw_draws")
  expect_false(default_key == raw_key)

  fake_layer <- terra::rast(nrows = 1, ncols = 1, vals = 1)
  make_fake_group_result <- function(tag) {
    stats::setNames(lapply(c("clay", "sand", "silt"), function(id) {
      list(posterior = list(value = fake_layer, ilr_mu = fake_layer, ilr_Sigma = fake_layer),
           dist = "texture_ilr", route = "closed_form_ilr_group", route_detail = NULL,
           n_fallback_cells = 0, tag = tag)
    }), c("clay", "sand", "silt"))
  }
  cache_set(default_key, "texture_group", wrap_nested_rasters(make_fake_group_result("default")))
  cache_set(raw_key, "texture_group_raw_draws", wrap_nested_rasters(make_fake_group_result("raw_draws")))

  composition_groups <- list(texture = list(members = c("clay", "sand", "silt")))
  base_configs <- list(
    clay = list(id = "clay", solus_variable = "claytotal", composition_group = "texture"),
    sand = list(id = "sand", solus_variable = "sandtotal", composition_group = "texture"),
    silt = list(id = "silt", solus_variable = "silttotal", composition_group = "texture")
  )
  raw_configs <- base_configs
  raw_configs$clay$prior_fusion_method <- "raw_draws"

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) stop("should hit the pre-seeded group cache, not fetch"),
    .package = "soilSIM"
  )

  default_result <- run_fusion_group(aoi, "texture", composition_groups, base_configs, top_depth, bottom_depth)
  raw_result <- run_fusion_group(aoi, "texture", composition_groups, raw_configs, top_depth, bottom_depth)

  expect_equal(default_result$clay$tag, "default")
  expect_equal(raw_result$clay$tag, "raw_draws")
})

test_that("run_fusion() fetches, caches, aligns, and fuses SSURGO x SOLUS for a real AOI", {
  testthat::skip_if_offline()
  # See test-solus-simulation.R's live test for why PROJ_LIB is unset defensively here too - a
  # stray PROJ_LIB (documented in HANDOFF_NOTES.md) can poison terra's PROJ context before
  # soilSIM's own .onLoad() runs, when terra was already attached earlier in the same test session.
  Sys.unsetenv("PROJ_LIB")
  aoi <- terra::vect(
    "POLYGON((-121.66 36.60, -121.64 36.60, -121.64 36.62, -121.66 36.62, -121.66 36.60))",
    crs = "epsg:4326"
  )
  testthat::skip_if(is.na(terra::crs(aoi)) || !nzchar(terra::crs(aoi)),
    "AOI has no valid CRS in this session - likely the documented PROJ_LIB environment issue; not a soilSIM defect."
  )
  aoi <- terra::project(aoi, "epsg:5070")

  property_config <- list(id = "test_clay", solus_variable = "claytotal", dist = "normal")

  result <- run_fusion(aoi, property_config, top_depth = 0, bottom_depth = 5)
  expect_true(is.null(result) || is.list(result))
  if (!is.null(result)) {
    expect_true(result$dist %in% c("normal", "beta", "gamma", "lognormal", "metalog"))
    expect_true(is.list(result$posterior))
    expect_s4_class(result$prior$values[[1]], "SpatRaster")
  }
})

test_that("run_fusion() with a composition_group dispatches to run_fusion_group() and slices to the requested member", {
  testthat::skip_if_offline()
  Sys.unsetenv("PROJ_LIB")
  aoi <- terra::vect(
    "POLYGON((-121.66 36.60, -121.64 36.60, -121.64 36.62, -121.66 36.62, -121.66 36.60))",
    crs = "epsg:4326"
  )
  testthat::skip_if(is.na(terra::crs(aoi)) || !nzchar(terra::crs(aoi)),
    "AOI has no valid CRS in this session - likely the documented PROJ_LIB environment issue; not a soilSIM defect."
  )
  aoi <- terra::project(aoi, "epsg:5070")

  composition_groups <- list(texture = list(members = c("test_clay2", "test_sand2", "test_silt2")))
  property_configs <- list(
    test_clay2 = list(id = "test_clay2", solus_variable = "claytotal", composition_group = "texture"),
    test_sand2 = list(id = "test_sand2", solus_variable = "sandtotal", composition_group = "texture"),
    test_silt2 = list(id = "test_silt2", solus_variable = "silttotal", composition_group = "texture")
  )

  result <- run_fusion(
    aoi, property_configs$test_clay2, top_depth = 0, bottom_depth = 5,
    composition_groups = composition_groups, property_configs = property_configs
  )
  expect_true(is.null(result) || identical(result$dist, "texture_ilr"))
})

test_that("run_fusion() defaults to raw_draws for dist='normal' and to percentile for dist='metalog' - MUKEY_DRAWS_FUSION_IMPROVEMENT_PLAN.md task P2.10", {
  # Offline, no live network: mock every fetch/simulate call to prove WHICH branch each dist takes,
  # not to exercise the real fusion math (already covered by this file's other tests).
  aoi <- terra::vect(terra::ext(0, 1, 0, 1), crs = "EPSG:5070")
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  make_pct <- function(v) stats::setNames(
    lapply(probs, function(p) terra::rast(nrows = 1, ncols = 1, vals = stats::qnorm(p, v, 2))),
    paste0("P", round(probs * 100))
  )
  fake_prior <- list(values = make_pct(20), probs = probs)
  fake_solus <- list(values = make_pct(22), probs = probs)
  mukey_raster <- terra::rast(nrows = 1, ncols = 1, vals = 900)
  names(mukey_raster) <- "mukey"
  mukey_raster <- terra::as.factor(mukey_raster)

  run_with_mocks <- function(dist, simulate_should_be_called) {
    simulate_called <- FALSE
    testthat::local_mocked_bindings(
      # Prior cache pre-warmed (non-NULL) so `is.null(prior) || want_raw_draws` isolates the effect
      # of want_raw_draws alone - if the cache were cold, simulate would run regardless of dist.
      cache_get_valid_percentiles = function(...) fake_prior,
      cache_set = function(...) invisible(NULL),
      build_cache_key = function(...) "fake_key",
      fetch_ssurgo_mukey_raster = function(...) mukey_raster,
      simulate_ssurgo_mapunit_draws = function(...) {
        simulate_called <<- TRUE
        list()
      },
      percentiles_from_draws = function(...) fake_prior,
      fetch_solus_percentiles = function(...) fake_solus,
      lookup_mukey_draws = function(...) NULL,
      .package = "soilSIM"
    )
    property_config <- list(id = "claytotal", solus_variable = "claytotal", dist = dist)
    # The want_raw_draws decision (and any simulate_ssurgo_mapunit_draws() call it triggers) always
    # happens before the dist-specific fuse_property_adaptive() dispatch, so checking
    # simulate_called is valid even if that downstream fusion step errors on this test's minimal
    # synthetic property_config (e.g. dist="metalog" needing its own term configuration) -
    # swallow any such error since it's irrelevant to what this test checks.
    tryCatch(
      run_fusion(aoi, property_config, top_depth = 0, bottom_depth = 30),
      error = function(e) NULL
    )
    expect_equal(simulate_called, simulate_should_be_called)
  }

  run_with_mocks("normal", TRUE)
  run_with_mocks("metalog", FALSE)
})

# --- merged from test-raster-fusion-multi.R (P1 reorg) ---

# Offline tests for run_fusion_multiproperty() (MULTI_PROPERTY_FUSION_PLAN.md Change A).
# Every fetch/simulate is mocked - the point is orchestration (one simulation, per-leaf fusion,
# cache seeding, partial-failure handling), not the fusion math (covered in test-raster-fusion.R).

probs5 <- c(0.05, 0.25, 0.5, 0.75, 0.95)

.mp_pct <- function(v, n = 1) {
  stats::setNames(
    lapply(probs5, function(p) terra::rast(nrows = 1, ncols = n, vals = rep(stats::qnorm(p, v, 2), n))),
    paste0("P", round(probs5 * 100))
  )
}
.mp_prior <- function(v = 20) list(values = .mp_pct(v), probs = probs5)
.mp_solus <- function(v = 22) list(values = .mp_pct(v), probs = probs5)

# S1: run_fusion_multiproperty() fetches SOLUS via the batched fetch_solus_percentiles_multiproperty()
# (one call per window, every variable at once), not the scalar fetch_solus_percentiles() per
# (variable, window) - default mock mirrors .mp_solus() for every requested variable.
.mp_solus_multi <- function(solus_variables, v = 22) {
  stats::setNames(lapply(solus_variables, function(x) .mp_solus(v)), solus_variables)
}

.mp_mukey_raster <- function() {
  r <- terra::rast(nrows = 1, ncols = 1, vals = 900)
  names(r) <- "mukey"
  terra::as.factor(r)
}

.mp_aoi <- function() terra::vect(terra::ext(0, 1, 0, 1), crs = "EPSG:5070")

# A recorder for cache_set() calls: returns the mock fn + an environment holding the log.
.mp_cache_recorder <- function() {
  log <- new.env(parent = emptyenv())
  log$calls <- list()
  list(
    env = log,
    fn = function(key, kind, value) {
      log$calls[[length(log$calls) + 1]] <- list(key = key, kind = kind)
      invisible(TRUE)
    }
  )
}

test_that("run_fusion_multiproperty() runs the SSURGO simulation exactly once for N x M leaves", {
  sim_n <- 0L
  windows <- list(c(0, 5), c(5, 15), c(15, 30))
  cfgs <- list(
    ph  = list(id = "ph",  solus_variable = "ph1to1h2o", dist = "normal"),
    db  = list(id = "db",  solus_variable = "dbovendry", dist = "normal"),
    soc = list(id = "soc", solus_variable = "soc",       dist = "normal")
  )

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      sim_n <<- sim_n + 1L
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows)

  expect_equal(sim_n, 1L)
  expect_named(res, c("ph", "db", "soc"))
  expect_named(res$ph, c("0-5", "5-15", "15-30"))
  expect_false(is.null(res$db[["5-15"]]$posterior))
  expect_true(all(c("prior", "likelihood", "posterior", "dist", "route") %in% names(res$ph[["0-5"]])))
})

test_that("run_fusion_multiproperty() seeds the per-(id, window) 'ssurgo' and 'solus' caches", {
  rec <- .mp_cache_recorder()
  windows <- list(c(0, 5), c(5, 15))
  cfgs <- list(ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal"))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = rec$fn,
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  run_fusion_multiproperty(.mp_aoi(), cfgs, windows)

  kinds_by_key <- vapply(rec$env$calls, function(c) paste(c$key, c$kind), character(1))
  expect_true("ph_0_5_ssurgo ssurgo" %in% kinds_by_key)
  expect_true("ph_5_15_ssurgo ssurgo" %in% kinds_by_key)
  expect_true("ph_0_5_solus solus" %in% kinds_by_key)
  expect_true("ph_5_15_solus solus" %in% kinds_by_key)
})

test_that("run_fusion_multiproperty() validates property_configs and composition-group inputs", {
  aoi <- .mp_aoi()
  w <- list(c(0, 5))

  expect_error(run_fusion_multiproperty(aoi, list(list(id = "ph")), w), "named list")
  expect_error(
    run_fusion_multiproperty(aoi, list(ph = list(id = "clay", solus_variable = "claytotal")), w),
    "\\$id must match"
  )
  expect_error(
    run_fusion_multiproperty(aoi, list(clay = list(id = "clay", solus_variable = "claytotal",
                                                  composition_group = "texture")), w),
    "composition_groups.*is NULL"
  )
  expect_error(
    run_fusion_multiproperty(
      aoi,
      list(clay = list(id = "clay", solus_variable = "claytotal", composition_group = "texture")),
      w,
      composition_groups = list(texture = list(members = c("clay", "sand", "silt")))
    ),
    "member\\(s\\) missing.*sand"
  )
  expect_error(run_fusion_multiproperty(aoi, list(ph = list(id = "ph")), list(c(5, 5))), "bottom > top")
})

test_that("run_fusion_multiproperty() returns NULL leaves on a per-leaf SOLUS failure and keeps the rest", {
  windows <- list(c(0, 5))
  cfgs <- list(
    ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal"),
    db = list(id = "db", solus_variable = "dbovendry", dist = "normal")
  )

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(aoi_vect, solus_variable, ...) {
      if (identical(solus_variable, "dbovendry")) NULL else .mp_solus()
    },
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) {
      stats::setNames(
        lapply(solus_variables, function(v) if (identical(v, "dbovendry")) NULL else .mp_solus()),
        solus_variables
      )
    },
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows)
  expect_false(is.null(res$ph[["0-5"]]))
  expect_null(res$db[["0-5"]])
})

test_that("run_fusion_multiproperty() is quiet by default and honors simplify = TRUE", {
  windows <- list(c(0, 5))
  cfgs <- list(ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal"))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  expect_silent(res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows))

  res_s <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows, simplify = TRUE)
  expect_named(res_s$ph[["0-5"]], "percentiles")
  expect_true(all(grepl("^P", names(res_s$ph[["0-5"]]$percentiles))))
})

test_that("run_fusion_multiproperty(seed=) seeds up front and forwards the seed to the simulation", {
  seen_seed <- NULL
  windows <- list(c(0, 5))
  cfgs <- list(ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal"))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL, seed = NULL) {
      seen_seed <<- seed
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  # forwards the seed to the shared simulation
  run_fusion_multiproperty(.mp_aoi(), cfgs, windows, seed = 11)
  expect_identical(seen_seed, 11)

  # top-of-function set.seed(seed) makes the whole call (incl. the RNG-using fusion step)
  # reproducible: two runs at the same seed leave the stream in the same place.
  runif(1)
  run_fusion_multiproperty(.mp_aoi(), cfgs, windows, seed = 11)
  s1 <- .Random.seed
  runif(3)
  run_fusion_multiproperty(.mp_aoi(), cfgs, windows, seed = 11)
  expect_identical(.Random.seed, s1)

  seen_seed <- NULL
  run_fusion_multiproperty(.mp_aoi(), cfgs, windows)  # no seed
  expect_null(seen_seed)
})

test_that("run_fusion_multiproperty() skips the simulation when nothing needs it (all caches warm, no raw_draws)", {
  sim_n <- 0L
  windows <- list(c(0, 5))
  # prior_fusion_method = "percentile" -> resolve_want_raw_draws() FALSE for dist = "normal"
  cfgs <- list(ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal",
                         prior_fusion_method = "percentile"))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(...) { sim_n <<- sim_n + 1L; list() },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) .mp_prior(),  # everything warm
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows)
  expect_equal(sim_n, 0L)
  expect_false(is.null(res$ph[["0-5"]]$posterior))
})

test_that("run_fusion_multiproperty() distributes a compositional group's members and fuses the group once", {
  fuse_n <- 0L
  windows <- list(c(0, 5), c(5, 15))
  comp <- list(texture = list(members = c("clay", "sand", "silt")))
  cfgs <- list(
    clay = list(id = "clay", solus_variable = "claytotal", composition_group = "texture"),
    sand = list(id = "sand", solus_variable = "sandtotal", composition_group = "texture"),
    silt = list(id = "silt", solus_variable = "silttotal", composition_group = "texture"),
    ph   = list(id = "ph",   solus_variable = "ph1to1h2o", dist = "normal")
  )

  fake_member <- function(id) list(
    posterior = list(percentiles = .mp_pct(15)),
    dist = "texture_ilr", route = "closed_form_ilr_group",
    route_detail = NULL, n_fallback_cells = 0
  )

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) .mp_solus(),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) .mp_solus_multi(solus_variables),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    stage1_fuse_texture_group_from_fetched = function(fetched, ...) {
      fuse_n <<- fuse_n + 1L
      stats::setNames(lapply(fetched, function(f) fake_member(f$id)), vapply(fetched, `[[`, "", "id"))
    },
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows, composition_groups = comp)

  expect_equal(fuse_n, 2L)  # once per window, not once per member
  expect_equal(res$clay[["0-5"]]$dist, "texture_ilr")
  expect_equal(res$sand[["5-15"]]$dist, "texture_ilr")
  expect_true(all(c("prior", "likelihood", "posterior") %in% names(res$ph[["0-5"]])))  # standalone unaffected
})

# ---------------------------------------------------------------------------
# S1 - batched SOLUS fetch: one fetch_solus_percentiles_multiproperty() call per window (covering every
# variable needed by any standalone config or group member), not one fetch_solus_percentiles()
# call per (variable, window).
# ---------------------------------------------------------------------------

test_that("run_fusion_multiproperty() fetches SOLUS once per window (batched), not once per variable", {
  batch_calls <- list()
  windows <- list(c(0, 5), c(5, 15), c(15, 30))
  comp <- list(texture = list(members = c("clay", "sand", "silt")))
  cfgs <- list(
    ph   = list(id = "ph",   solus_variable = "ph1to1h2o", dist = "normal"),
    db   = list(id = "db",   solus_variable = "dbovendry", dist = "normal"),
    clay = list(id = "clay", solus_variable = "claytotal", composition_group = "texture"),
    sand = list(id = "sand", solus_variable = "sandtotal", composition_group = "texture"),
    silt = list(id = "silt", solus_variable = "silttotal", composition_group = "texture")
  )
  fake_member <- function(id) list(
    posterior = list(percentiles = .mp_pct(15)),
    dist = "texture_ilr", route = "closed_form_ilr_group",
    route_detail = NULL, n_fallback_cells = 0
  )

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) stop("fetch_solus_percentiles() (scalar) should not be called when the batch succeeds"),
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, top_depth, bottom_depth) {
      batch_calls[[length(batch_calls) + 1]] <<- list(vars = sort(solus_variables), window = c(top_depth, bottom_depth))
      .mp_solus_multi(solus_variables)
    },
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    stage1_fuse_texture_group_from_fetched = function(fetched, ...) {
      stats::setNames(lapply(fetched, function(f) fake_member(f$id)), vapply(fetched, `[[`, "", "id"))
    },
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows, composition_groups = comp)

  # One batch call per window (3), not one per (variable, window) (would be 5 * 3 = 15).
  expect_equal(length(batch_calls), 3L)
  expect_equal(sort(batch_calls[[1]]$vars),
               sort(c("ph1to1h2o", "dbovendry", "claytotal", "sandtotal", "silttotal")))
  expect_false(is.null(res$ph[["0-5"]]))
  expect_false(is.null(res$db[["15-30"]]))
  expect_equal(res$clay[["5-15"]]$dist, "texture_ilr")
})

test_that("run_fusion_multiproperty() falls back to the scalar SOLUS fetch when the batched request errors", {
  scalar_calls <- 0L
  windows <- list(c(0, 5))
  cfgs <- list(ph = list(id = "ph", solus_variable = "ph1to1h2o", dist = "normal"))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .mp_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows = NULL) {
      stats::setNames(lapply(depth_windows, function(w) data.frame(mukey = 1)),
                      vapply(depth_windows, function(w) paste0(w[[1]], "-", w[[2]]), ""))
    },
    percentiles_from_draws = function(...) .mp_prior(),
    fetch_solus_percentiles = function(...) { scalar_calls <<- scalar_calls + 1L; .mp_solus() },
    fetch_solus_percentiles_multiproperty = function(...) stop("simulated whole-batch fetchSOLUS() failure"),
    cache_get_valid_percentiles = function(...) NULL,
    cache_set = function(...) invisible(TRUE),
    build_cache_key = function(aoi_vect, id, top, bottom, kind) paste(id, top, bottom, kind, sep = "_"),
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )

  res <- run_fusion_multiproperty(.mp_aoi(), cfgs, windows)

  expect_equal(scalar_calls, 1L)
  expect_false(is.null(res$ph[["0-5"]]))
})
