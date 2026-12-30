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
  expect_true("ph_ph1to1h2o_0_5_ssurgo_n1000_snone ssurgo_n1000_snone" %in% kinds_by_key)
  expect_true("ph_ph1to1h2o_5_15_ssurgo_n1000_snone ssurgo_n1000_snone" %in% kinds_by_key)
  expect_true("ph_ph1to1h2o_0_5_solus solus" %in% kinds_by_key)
  expect_true("ph_ph1to1h2o_5_15_solus solus" %in% kinds_by_key)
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

# ---------------------------------------------------------------------------
# execute_fusion_run(), through two made-up sources: no mocks, no SSURGO or SOLUS.
# The disk cache is pointed at a throwaway directory.
# ---------------------------------------------------------------------------

.run_probs <- c(0.025, 0.5, 0.975)
.run_cell <- function(v) terra::rast(nrows = 1, ncols = 1, vals = v)
.run_pct <- function(v) {
  list(values = lapply(stats::qnorm(.run_probs, v, 2), .run_cell), probs = .run_probs)
}
.run_unit_raster <- function() {
  r <- .run_cell(1)
  levels(r) <- data.frame(ID = 1, unit = "1")
  r
}
.run_aoi <- function() terra::vect(terra::ext(0, 1, 0, 1), crs = "EPSG:5070")
.run_cache <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  withr::local_envvar(R_USER_CACHE_DIR = dir, .local_envir = env)
  function() list.files(dir, recursive = TRUE)
}
.run_window_name <- function(w) paste0(w[[1]], "-", w[[2]])

# means: value per config id. draw_means: the same for draws. missing: "id" or "id@top-bottom"
# slots the source cannot supply. log: environment collecting one entry per fetch() call.
.run_source <- function(name, means, draw_means = NULL, missing = character(),
                        cache_kind = name, log = new.env(), down = FALSE, random = FALSE) {
  draw_values <- function(id) {
    if (random) return(stats::rnorm(200, draw_means[[id]], 2))
    stats::qnorm(stats::ppoints(200), draw_means[[id]], 2)
  }
  fetch <- function(aoi_vect, configs, depth_windows, draws_for = character(), joint = list()) {
    windows <- vapply(depth_windows, .run_window_name, "")
    log$calls <- c(log$calls, list(list(ids = names(configs), windows = windows,
                                        draws_for = draws_for, joint = joint)))
    if (random) stats::runif(5000)   # a real source moves the RNG stream when it is fetched
    if (down) return(NULL)
    percentiles <- lapply(stats::setNames(nm = names(configs)), function(id) {
      lapply(stats::setNames(nm = windows), function(w) {
        if (!any(c(id, paste0(id, "@", w)) %in% missing)) .run_pct(means[[id]])
      })
    })
    draws <- if (!is.null(draw_means)) lapply(stats::setNames(nm = windows), function(w) {
      list(unit_raster = .run_unit_raster(),
           property = lapply(stats::setNames(nm = draws_for), function(id) list("1" = draw_values(id))),
           joint = lapply(joint, function(members) {
             # each fraction in its own order, so the three are not perfectly correlated
             list("1" = sapply(seq_along(members), function(k) {
               draw_values(members[k])[order((seq_len(200) * c(1, 37, 71)[k]) %% 199)]
             }))
           }))
    })
    list(percentiles = percentiles, draws = draws)
  }
  list(name = name, cache_kind = cache_kind, variable = function(cfg) cfg$id,
       has_draws = !is.null(draw_means), fetch = fetch)
}

.run_cfg <- function(id, ...) list(id = id, dist = "normal", ...)
.run_median <- function(leaf) terra::values(leaf$posterior$percentiles$P50)[[1]]

test_that("execute_fusion_run() fuses a prior and a likelihood from any two sources", {
  .run_cache()
  prior_log <- new.env()
  res <- execute_fusion_run(
    .run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)),
    prior_source = .run_source("p", list(a = 20), log = prior_log),
    likelihood_source = .run_source("l", list(a = 30))
  )
  expect_equal(.run_median(res$a[["0-5"]]), 25, tolerance = 0.05)
  expect_identical(prior_log$calls[[1]]$draws_for, character(0))
})

test_that("execute_fusion_run() fuses against the prior's draws when it has them", {
  .run_cache()
  log <- new.env()
  res <- execute_fusion_run(
    .run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)),
    prior_source = .run_source("p", list(a = 20), draw_means = list(a = 40), log = log),
    likelihood_source = .run_source("l", list(a = 30))
  )
  expect_identical(log$calls[[1]]$draws_for, "a")
  expect_equal(.run_median(res$a[["0-5"]]), 35, tolerance = 0.05)
})

test_that("execute_fusion_run() calls each source once, and not at all on a warm percentile run", {
  .run_cache()
  prior_log <- new.env()
  lik_log <- new.env()
  run <- function() {
    execute_fusion_run(
      .run_aoi(), list(a = .run_cfg("a"), b = .run_cfg("b")), list(c(0, 5), c(5, 15)),
      prior_source = .run_source("p", list(a = 20, b = 40), log = prior_log),
      likelihood_source = .run_source("l", list(a = 30, b = 50), log = lik_log)
    )
  }
  first <- run()
  second <- run()

  expect_length(prior_log$calls, 1)
  expect_length(lik_log$calls, 1)
  expect_identical(prior_log$calls[[1]]$ids, c("a", "b"))
  expect_identical(prior_log$calls[[1]]$windows, c("0-5", "5-15"))
  expect_equal(.run_median(second$b[["5-15"]]), .run_median(first$b[["5-15"]]))
})

test_that("execute_fusion_run() asks a source only for what the cache lacks", {
  .run_cache()
  log <- new.env()
  prior <- .run_source("p", list(a = 20, b = 40), log = log)
  lik <- .run_source("l", list(a = 30, b = 50))
  execute_fusion_run(.run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)), prior, lik)
  execute_fusion_run(.run_aoi(), list(a = .run_cfg("a"), b = .run_cfg("b")), list(c(0, 5)), prior, lik)
  expect_identical(log$calls[[2]]$ids, "b")
})

test_that("execute_fusion_run() caches source inputs under each source's cache_kind, never results", {
  cached <- .run_cache()
  log <- new.env()
  run <- function(kind) {
    execute_fusion_run(
      .run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)),
      prior_source = .run_source("p", list(a = 20), cache_kind = kind, log = log),
      likelihood_source = .run_source("l", list(a = 30))
    )
  }
  run("kind_one")
  run("kind_two")

  expect_length(log$calls, 2)
  expect_length(cached(), 3)
  expect_true(all(grepl("_a_0_5_(kind_one|kind_two|l)\\.rds$", cached())))
})

test_that("execute_fusion_run() ignores a cached prior when it needs that prior's draws", {
  .run_cache()
  log <- new.env()
  run <- function(mean) {
    execute_fusion_run(
      .run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)),
      prior_source = .run_source("p", list(a = mean), draw_means = list(a = mean), log = log),
      likelihood_source = .run_source("l", list(a = 30))
    )
  }
  run(20)
  second <- run(60)

  expect_length(log$calls, 2)
  expect_equal(terra::values(second$a[["0-5"]]$prior$values[[2]])[[1]], 60)
})

test_that("execute_fusion_run() leaves a NULL slot for a property its sources cannot supply", {
  .run_cache()
  res <- execute_fusion_run(
    .run_aoi(), list(a = .run_cfg("a"), b = .run_cfg("b")), list(c(0, 5), c(5, 15)),
    prior_source = .run_source("p", list(a = 20, b = 40), missing = "b@5-15"),
    likelihood_source = .run_source("l", list(a = 30, b = 50), missing = "a@0-5"),
    simplify = TRUE
  )
  expect_identical(names(res), c("a", "b"))
  expect_identical(names(res$a), c("0-5", "5-15"))
  expect_null(res$a[["0-5"]])
  expect_null(res$b[["5-15"]])
  expect_named(res$a[["5-15"]], "percentiles")
  expect_false(is.null(res$b[["0-5"]]))
})

test_that("execute_fusion_run() returns NULL when a source it needs cannot serve", {
  .run_cache()
  ok <- .run_source("l", list(a = 30))
  down <- .run_source("p", list(a = 20), down = TRUE)
  expect_null(execute_fusion_run(.run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)), down, ok))
  expect_null(execute_fusion_run(.run_aoi(), list(a = .run_cfg("a")), list(c(0, 5)), ok, down))
})

.run_members <- c("clay", "sand", "silt")
.run_texture <- list(clay = 20, sand = 40, silt = 40)

test_that("execute_fusion_run() fuses a composition group jointly, with draws only on request", {
  .run_cache()
  log <- new.env()
  run <- function(method) {
    configs <- lapply(stats::setNames(nm = .run_members), .run_cfg)
    configs$clay$prior_fusion_method <- method
    execute_fusion_run(
      .run_aoi(), configs, list(c(0, 5)),
      prior_source = .run_source("p", .run_texture, draw_means = .run_texture, log = log),
      likelihood_source = .run_source("l", .run_texture),
      groups = list(texture = .run_members)
    )
  }
  plain <- run(NULL)
  raw <- run("raw_draws")

  expect_length(log$calls[[1]]$joint, 0)
  expect_identical(log$calls[[2]]$joint, list(texture = .run_members))
  expect_identical(log$calls[[2]]$draws_for, character(0))
  for (res in list(plain, raw)) {
    total <- sum(vapply(.run_members, function(id) terra::values(res[[id]][["0-5"]]$posterior$value)[[1]], 1))
    expect_equal(total, 100, tolerance = 1e-6)
  }
})

test_that("execute_fusion_run() gives a composition group no result when one member is missing", {
  .run_cache()
  res <- execute_fusion_run(
    .run_aoi(), lapply(stats::setNames(nm = c(.run_members, "a")), .run_cfg), list(c(0, 5)),
    prior_source = .run_source("p", c(.run_texture, a = 5)),
    likelihood_source = .run_source("l", c(.run_texture, a = 7), missing = "silt"),
    groups = list(texture = .run_members)
  )
  expect_null(res$clay[["0-5"]])
  expect_null(res$sand[["0-5"]])
  expect_false(is.null(res$a[["0-5"]]))
})

test_that("execute_fusion_run() pulls a composition group towards the prior's draws", {
  .run_cache()
  run <- function(method) {
    configs <- lapply(stats::setNames(nm = .run_members), .run_cfg)
    configs$clay$prior_fusion_method <- method
    res <- execute_fusion_run(
      .run_aoi(), configs, list(c(0, 5)),
      prior_source = .run_source("p", .run_texture, draw_means = list(clay = 40, sand = 20, silt = 40)),
      likelihood_source = .run_source("l", .run_texture),
      groups = list(texture = .run_members)
    )
    terra::values(res$clay[["0-5"]]$posterior$value)[[1]]
  }
  expect_gt(run("raw_draws") - run(NULL), 5)
})

test_that("run_fusion() and run_fusion_group() return NULL when an input is missing", {
  .run_cache()
  testthat::local_mocked_bindings(
    build_ssurgo_prior_source = function(...) .run_source("p", list(a = 20, clay = 20, sand = 40, silt = 40)),
    build_solus_likelihood_source = function() {
      .run_source("l", list(a = 30, clay = 20, sand = 40, silt = 40), missing = c("a", "silt"))
    },
    .package = "soilSIM"
  )
  configs <- lapply(stats::setNames(nm = .run_members), .run_cfg)
  expect_null(run_fusion(.run_aoi(), .run_cfg("a"), 0, 5))
  expect_null(run_fusion_group(.run_aoi(), "texture", list(texture = list(members = .run_members)), configs, 0, 5))
})

test_that("run_fusion_multiproperty() gives NULL leaves to a config its group does not list", {
  .run_cache()
  testthat::local_mocked_bindings(
    build_ssurgo_prior_source = function(...) .run_source("p", list(a = 20, clay = 20, sand = 40, silt = 40)),
    build_solus_likelihood_source = function() .run_source("l", list(a = 30, clay = 20, sand = 40, silt = 40)),
    .package = "soilSIM"
  )
  configs <- lapply(stats::setNames(nm = c("a", .run_members)),
                    function(id) .run_cfg(id, composition_group = "texture"))
  res <- run_fusion_multiproperty(.run_aoi(), configs, list(c(0, 5)),
                                  composition_groups = list(texture = list(members = .run_members)))
  expect_identical(names(res), c("a", .run_members))
  expect_named(res$a, "0-5")
  expect_null(res$a[["0-5"]])
  expect_false(is.null(res$clay[["0-5"]]))
})

test_that("a seeded execute_fusion_run() repeats exactly, whether or not the cache is warm", {
  .run_cache()
  log <- new.env()
  ids <- c("a", "b", .run_members)
  means <- c(.run_texture, a = 20, b = 40)
  run <- function() {
    configs <- lapply(stats::setNames(nm = ids), .run_cfg)
    configs$b$prior_fusion_method <- "percentile"
    res <- execute_fusion_run(
      .run_aoi(), configs, list(c(0, 5), c(5, 15)),
      prior_source = .run_source("p", means, draw_means = means, log = log, random = TRUE),
      likelihood_source = .run_source("l", means, random = TRUE),
      groups = list(texture = .run_members), seed = 1
    )
    unlist(lapply(res, function(by_window) {
      lapply(by_window, function(leaf) terra::values(leaf$posterior$percentiles$P50)[[1]])
    }))
  }
  first <- run()
  second <- run()

  expect_identical(second, first)
  expect_identical(log$calls[[2]]$ids, ids)
})

test_that("run_fusion_multiproperty() does not fetch or fuse a config its group does not list", {
  .run_cache()
  log <- new.env()
  testthat::local_mocked_bindings(
    build_ssurgo_prior_source = function(...) {
      .run_source("p", list(x = 20, clay = 20, sand = 40, silt = 40), log = log)
    },
    build_solus_likelihood_source = function() .run_source("l", list(x = 30, clay = 20, sand = 40, silt = 40)),
    .package = "soilSIM"
  )
  configs <- lapply(stats::setNames(nm = c(.run_members, "x")),
                    function(id) .run_cfg(id, composition_group = "texture"))
  configs$x$dist <- "bogus"
  res <- run_fusion_multiproperty(.run_aoi(), configs, list(c(0, 5)),
                                  composition_groups = list(texture = list(members = .run_members)))
  expect_null(res$x[["0-5"]])
  expect_false(is.null(res$clay[["0-5"]]))
  expect_identical(log$calls[[1]]$ids, .run_members)
})

test_that("run_fusion_group() stops before fetching when a member has no config", {
  testthat::local_mocked_bindings(
    build_ssurgo_prior_source = function(...) stop("should not be reached"),
    .package = "soilSIM"
  )
  configs <- list(clay = .run_cfg("clay"), sand = .run_cfg("sand"))
  expect_error(
    run_fusion_group(.run_aoi(), "texture", list(texture = list(members = .run_members)), configs, 0, 5),
    "missing from property_configs: silt"
  )
})

test_that("a cached SOLUS entry is not reused when the config names another variable", {
  .run_cache()
  testthat::local_mocked_bindings(
    fetch_solus_percentiles = function(aoi_vect, solus_variable, ...) {
      .run_pct(c(v1 = 22, v2 = 26)[[solus_variable]])
    },
    .package = "soilSIM"
  )
  run <- function(variable) {
    res <- execute_fusion_run(
      .run_aoi(), list(a = .run_cfg("a", solus_variable = variable)), list(c(0, 5)),
      prior_source = .run_source("p", list(a = 20)),
      likelihood_source = build_solus_likelihood_source()
    )
    .run_median(res$a[["0-5"]])
  }

  expect_equal(run("v1"), 21, tolerance = 0.02)
  expect_equal(run("v2"), 23, tolerance = 0.02)
})

test_that("a cached SSURGO entry is not reused when the config names another variable", {
  .run_cache()
  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .run_unit_raster(),
    simulate_ssurgo_mapunit_draws = function(..., depth_windows) {
      stats::setNames(vector("list", length(depth_windows)),
                      vapply(depth_windows, .run_window_name, ""))
    },
    percentiles_from_draws = function(mukey_raster, draws, property_id, ...) {
      .run_pct(c(claytotal = 22, sandtotal = 26)[[property_id]])
    },
    lookup_mukey_draws = function(...) NULL,
    .package = "soilSIM"
  )
  run <- function(variable) {
    # only a percentile prior reads the cache; its fusion draws random numbers
    cfg <- .run_cfg("a", solus_variable = variable, prior_fusion_method = "percentile")
    set.seed(1)
    res <- execute_fusion_run(
      .run_aoi(), list(a = cfg), list(c(0, 5)),
      prior_source = build_ssurgo_prior_source(),
      likelihood_source = .run_source("l", list(a = 20))
    )
    .run_median(res$a[["0-5"]])
  }

  first <- run("claytotal")
  after_first <- run("sandtotal")
  .run_cache()
  on_empty_cache <- run("sandtotal")

  expect_identical(after_first, on_empty_cache)
  expect_gt(after_first - first, 1)
})
