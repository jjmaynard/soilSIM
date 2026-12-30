# Contract tests for the SSURGO and SOLUS fusion sources. Fetch and simulate calls are mocked.

.src_pct <- function(v = 20) {
  probs <- c(0.025, 0.5, 0.975)
  list(values = lapply(stats::qnorm(probs, v, 2), function(x) terra::rast(nrows = 1, ncols = 1, vals = x)),
       probs = probs)
}
.src_aoi <- function() terra::vect(terra::ext(0, 1, 0, 1), crs = "EPSG:5070")

test_that("build_solus_likelihood_source() returns percentiles by config id and depth window", {
  batches <- list()
  testthat::local_mocked_bindings(
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, top_depth, bottom_depth) {
      batches[[length(batches) + 1]] <<- solus_variables
      stats::setNames(list(.src_pct(20), NULL), solus_variables)[solus_variables]
    },
    fetch_solus_percentiles = function(...) NULL
  )
  src <- build_solus_likelihood_source()
  res <- src$fetch(.src_aoi(), list(clay = list(id = "clay", solus_variable = "claytotal"),
                                    ph = list(id = "ph", solus_variable = "ph1to1h2o")),
                   list(c(0, 5), c(5, 15)))

  expect_identical(src$cache_kind, "solus")
  expect_false(src$has_draws)
  expect_null(res$draws)
  expect_named(res$percentiles, c("clay", "ph"))
  expect_named(res$percentiles$clay, c("0-5", "5-15"))
  expect_identical(res$percentiles$clay[["5-15"]]$probs, c(0.025, 0.5, 0.975))
  expect_true("5-15" %in% names(res$percentiles$ph))
  expect_null(res$percentiles$ph[["5-15"]])
  expect_identical(batches, list(c("claytotal", "ph1to1h2o"), c("claytotal", "ph1to1h2o")))
})

test_that("build_solus_likelihood_source() uses the scalar fetch for one variable or a failed batch", {
  scalar <- character()
  batched <- 0L
  testthat::local_mocked_bindings(
    fetch_solus_percentiles_multiproperty = function(...) { batched <<- batched + 1L; stop("batch failed") },
    fetch_solus_percentiles = function(aoi_vect, solus_variable, ...) {
      scalar <<- c(scalar, solus_variable)
      .src_pct()
    }
  )
  src <- build_solus_likelihood_source()
  one <- src$fetch(.src_aoi(), list(clay = list(id = "clay", solus_variable = "claytotal")), list(c(0, 5)))
  expect_identical(batched, 0L)
  two <- src$fetch(.src_aoi(), list(clay = list(id = "clay", solus_variable = "claytotal"),
                                    ph = list(id = "ph", solus_variable = "ph1to1h2o")), list(c(0, 5)))

  expect_false(is.null(one$percentiles$clay[["0-5"]]))
  expect_false(is.null(two$percentiles$ph[["0-5"]]))
  expect_identical(scalar, c("claytotal", "claytotal", "ph1to1h2o"))
})

.src_mukey_raster <- function() {
  r <- terra::rast(nrows = 1, ncols = 1, vals = 1)
  levels(r) <- data.frame(ID = 1, mukey = "1")
  r
}
.src_draws <- function(windows) {
  stats::setNames(
    lapply(windows, function(w) data.frame(mukey = c("1", "1"), clay_total = c(20, 30),
                                           sand_total = c(50, 40), silt_total = c(30, 30), ph = c(6, 7))),
    vapply(windows, function(w) paste0(w[[1]], "-", w[[2]]), "")
  )
}
.src_configs <- list(
  sand = list(id = "sand", solus_variable = "sandtotal"),
  clay = list(id = "clay", solus_variable = "claytotal"),
  ph = list(id = "ph")
)

test_that("build_ssurgo_prior_source()'s cache kind changes with n_mc and seed", {
  expect_identical(build_ssurgo_prior_source()$cache_kind, "ssurgo_n1000_snone")
  expect_identical(build_ssurgo_prior_source(n_mc = 100000, seed = 7)$cache_kind, "ssurgo_n100000_s7")
  expect_true(build_ssurgo_prior_source()$has_draws)
})

test_that("build_ssurgo_prior_source() simulates once and returns percentiles and requested draws", {
  sim_args <- list()
  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .src_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(aoi_vect, top_depth, bottom_depth, ..., depth_windows,
                                             requested_properties) {
      sim_args[[length(sim_args) + 1]] <<- list(span = c(top_depth, bottom_depth),
                                                props = requested_properties)
      .src_draws(depth_windows)
    }
  )
  res <- build_ssurgo_prior_source()$fetch(.src_aoi(), .src_configs, list(c(5, 15), c(0, 5)),
                                     draws_for = "ph", joint = list(texture = c("sand", "clay")))

  expect_length(sim_args, 1)
  expect_identical(sim_args[[1]], list(span = c(0, 15), props = c("sandtotal", "claytotal", "ph")))
  expect_equal(terra::values(res$percentiles$ph[["0-5"]]$values$P50)[[1]], 6.5)
  d <- res$draws[["5-15"]]
  expect_true(terra::is.factor(d$unit_raster))
  expect_named(d$property, "ph")
  expect_identical(d$property$ph[["1"]], c(6, 7))
  expect_identical(unname(d$joint$texture[["1"]]), matrix(c(50, 40, 20, 30), ncol = 2))
})

test_that("build_ssurgo_prior_source() returns NULL without a mukey raster or a simulation", {
  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) NULL,
    simulate_ssurgo_mapunit_draws = function(...) stop("not expected")
  )
  expect_null(build_ssurgo_prior_source()$fetch(.src_aoi(), .src_configs, list(c(0, 5))))

  testthat::local_mocked_bindings(
    fetch_ssurgo_mukey_raster = function(...) .src_mukey_raster(),
    simulate_ssurgo_mapunit_draws = function(...) NULL
  )
  expect_null(build_ssurgo_prior_source()$fetch(.src_aoi(), .src_configs, list(c(0, 5))))
})

test_that("build_solus_likelihood_source() refetches alone a variable the batch could not supply", {
  testthat::local_mocked_bindings(
    fetch_solus_percentiles_multiproperty = function(aoi_vect, solus_variables, ...) {
      stats::setNames(list(.src_pct(), NULL), solus_variables)
    },
    fetch_solus_percentiles = function(aoi_vect, solus_variable, ...) {
      if (identical(solus_variable, "ph1to1h2o")) .src_pct(7)
    }
  )
  res <- build_solus_likelihood_source()$fetch(
    .src_aoi(), list(clay = list(id = "clay", solus_variable = "claytotal"),
                     ph = list(id = "ph", solus_variable = "ph1to1h2o")), list(c(0, 5))
  )
  expect_false(is.null(res$percentiles$clay[["0-5"]]))
  expect_equal(terra::values(res$percentiles$ph[["0-5"]]$values[[2]])[[1]], 7)
})
