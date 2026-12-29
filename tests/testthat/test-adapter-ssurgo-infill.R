test_that("parse_single_string_advanced() parses ranges, comparisons, and qualitative terms", {
  expect_equal(parse_single_string_advanced("15-20")$value, 17.5)
  expect_equal(parse_single_string_advanced("15-20")$type, "range")
  # NOTE: "TO" in the range regex's character class matches single T/O
  # characters, not the literal word "TO" - so "10 TO 15" does NOT hit the
  # range branch and instead falls through to a plain leading-number
  # extraction. This is pre-existing behavior carried over unchanged from
  # modules/mod03_data_infilling.R, not something introduced by this
  # migration - locking in the actual (if surprising) current behavior here.
  expect_equal(parse_single_string_advanced("10 TO 15")$value, 10)
  expect_equal(parse_single_string_advanced("10 TO 15")$type, "numeric")
  # Non-ASCII dash characters (en dash, em dash) - regex now expressed via
  # \uXXXX escapes in the source, must still match at runtime.
  expect_equal(parse_single_string_advanced("5–20")$value, 12.5)  # en dash
  expect_equal(parse_single_string_advanced("5—20")$value, 12.5)  # em dash
  expect_equal(parse_single_string_advanced("<5")$type, "upper_bound")
  expect_equal(parse_single_string_advanced(">50")$type, "lower_bound")
  # <= / >= unicode comparison operators
  expect_equal(parse_single_string_advanced("≤10")$type, "upper_bound")  # <=10
  expect_equal(parse_single_string_advanced("≥25")$type, "lower_bound")  # >=25
  expect_equal(parse_single_string_advanced("TRACE")$type, "qualitative")
  expect_equal(parse_single_string_advanced("TRACE")$value, 0.1)
})

test_that("compute_saxton_rawls() produces physically plausible, checkable output", {
  result <- compute_saxton_rawls(sand_pct = 40, clay_pct = 20, silt_pct = 40, bulk_density = 1.3)
  expect_true(result$field_capacity > result$wilting_point)
  expect_true(result$available_water_capacity > 0)
  expect_equal(result$available_water_capacity, result$field_capacity - result$wilting_point, tolerance = 0.5)
  expect_true(result$field_capacity_l < result$field_capacity)
  expect_true(result$field_capacity_h > result$field_capacity)

  # Texture renormalization: percentages summing far from 100 still produce
  # finite, plausible output (rescaled internally).
  result_bad_texture <- compute_saxton_rawls(sand_pct = 50, clay_pct = 50, silt_pct = 50, bulk_density = 1.3)
  expect_true(all(is.finite(unlist(result_bad_texture))))
})

test_that("impute_rfv_values() texture-informed default and valid-value spread behave as documented", {
  missing_rfv <- impute_rfv_values(list(claytotal_r = 20, sandtotal_r = 40, silttotal_r = 40, rfv_r = NA))
  expect_equal(missing_rfv$rfv_r, 0.5)
  expect_true(missing_rfv$rfv_l < missing_rfv$rfv_r && missing_rfv$rfv_r < missing_rfv$rfv_h)

  valid_rfv <- impute_rfv_values(list(claytotal_r = 20, sandtotal_r = 40, silttotal_r = 40, rfv_r = 20))
  expect_equal(valid_rfv$rfv_r, 20)
  expect_equal(valid_rfv$rfv_l, 14, tolerance = 1e-6)
  expect_equal(valid_rfv$rfv_h, 26, tolerance = 1e-6)

  # A genuine, exact zero (e.g. a real zero-chfrags-rows chorizon after
  # aggregate_rock_fragment_volume_working()'s fix) survives as exact 0, not floored -
  # fit_percentile_triplet() has a principled zero-width-interval path for this.
  zero_rfv <- impute_rfv_values(list(claytotal_r = 20, sandtotal_r = 40, silttotal_r = 40, rfv_r = 0))
  expect_equal(zero_rfv$rfv_r, 0)
  expect_equal(zero_rfv$rfv_l, 0)
  expect_equal(zero_rfv$rfv_h, 0)

  # A near-zero but NON-zero value still gets floored (the generic +/-30% spread below would
  # otherwise produce an invalid low > high triplet at this scale).
  near_zero_rfv <- impute_rfv_values(list(claytotal_r = 20, sandtotal_r = 40, silttotal_r = 40, rfv_r = 0.005))
  expect_equal(near_zero_rfv$rfv_r, 0.1)
  expect_equal(near_zero_rfv$rfv_l, 0.05)
  expect_equal(near_zero_rfv$rfv_h, 0.5)
})

test_that("cross_component_property_interpolation() fills from another component at a similar depth", {
  group <- data.frame(
    cokey = c("1", "2"),
    hzname = c("A", "A"),
    hzdept_r = c(0, 0),
    hzdepb_r = c(20, 15),
    om_r = c(2, NA),
    unsuitable_horizon = c(FALSE, FALSE)
  )
  res <- cross_component_property_interpolation(group, "om_r")
  # Row 2 (cokey "2") has a depth midpoint of 7.5cm, row 1's midpoint is 10cm -
  # within the 15cm tolerance, so row 2 borrows row 1's om_r.
  expect_equal(res$om_r[2], 2)
  expect_true(grepl("cross_comp", res$infill_method[2]))
  expect_equal(res$om_r[1], 2)  # row 1 (the source) is untouched
})

test_that("cross_component_property_interpolation() leaves a value NA when no source is within depth tolerance", {
  group <- data.frame(
    cokey = c("1", "2"),
    hzname = c("A", "A"),
    hzdept_r = c(0, 100),
    hzdepb_r = c(20, 120),
    om_r = c(2, NA),
    unsuitable_horizon = c(FALSE, FALSE)
  )
  res <- cross_component_property_interpolation(group, "om_r")
  expect_true(is.na(res$om_r[2]))  # depth midpoints are 10cm vs 110cm - far outside the 15cm tolerance
})

test_that("related_property_estimation() applies the texture sum-to-100 constraint", {
  group <- make_horizon_row(sandtotal_r = 40, silttotal_r = 35)
  group$claytotal_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("claytotal")
  res <- related_property_estimation(group, "claytotal", config)
  expect_equal(res$claytotal_r, 25)  # 100 - 40 - 35
})

test_that("related_property_estimation() estimates water retention via Saxton-Rawls when texture + BD are present", {
  # make_horizon_row() supplies sand/silt/clay/dbovendry by default, so Saxton-Rawls can run -
  # the strategy uses the pedotransfer function, not the crude clay-linear model, keeping it
  # consistent with process_soil_properties_comprehensive()'s water-retention phase.
  group <- make_horizon_row(claytotal_r = 30)
  group$wthirdbar_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("wthirdbar")
  res <- related_property_estimation(group, "wthirdbar", config)

  expected <- compute_saxton_rawls(
    sand_pct = group$sandtotal_r, clay_pct = 30, silt_pct = group$silttotal_r,
    bulk_density = group$dbovendry_r, rfv_pct = 0, om_pct = 2
  )$field_capacity
  expect_equal(res$wthirdbar_r, expected)
  expect_match(res$infill_method, "saxton_rawls")
})

test_that("related_property_estimation() falls back to the crude clay-linear model only when Saxton-Rawls cannot run", {
  # No sand / silt / bulk density -> Saxton-Rawls has no inputs -> last-resort clay-linear.
  group <- data.frame(hzname = "A", claytotal_r = 30, wthirdbar_r = NA_real_,
                      unsuitable_horizon = FALSE, stringsAsFactors = FALSE)
  config <- default_property_config("wthirdbar")
  res <- related_property_estimation(group, "wthirdbar", config)
  expect_equal(res$wthirdbar_r, 0.3 * 30 + 10)
  expect_match(res$infill_method, "clay_linear_lastresort")
})

test_that("related_property_estimation() applies clay/OM-based CEC estimation", {
  # "om" isn't one of make_horizon_row()'s default properties, so its _r
  # column must be added explicitly rather than passed as an override.
  group <- make_horizon_row(claytotal_r = 20)
  group$om_r <- 3
  group$cec7_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("cec7")
  res <- related_property_estimation(group, "cec7", config)
  expect_equal(res$cec7_r, max(2, 20 * 0.5 + 3 * 20))
})

test_that("related_property_estimation() applies horizon/OM-adjusted pH estimation", {
  group <- make_horizon_row()
  group$om_r <- 6  # "om" isn't a default property - add its _r column explicitly
  group$ph1to1h2o_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  # Like dbovendry (see below), default_property_config("ph1to1h2o") does
  # not set related_properties (pre-existing legacy config characteristic),
  # so supply it explicitly to exercise the branch directly.
  config <- default_property_config("ph1to1h2o")
  config$related_properties <- c("om")
  res <- related_property_estimation(group, "ph1to1h2o", config)
  expect_equal(res$ph1to1h2o_r, 6.2 - 0.3 - 0.4)
})

test_that("related_property_estimation() is a no-op for ph1to1h2o's actual default config (related_properties unset)", {
  group <- make_horizon_row()
  group$om_r <- 6
  group$ph1to1h2o_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("ph1to1h2o")
  res <- related_property_estimation(group, "ph1to1h2o", config)
  expect_true(is.na(res$ph1to1h2o_r))
})

test_that("related_property_estimation() applies depth/horizon/clay-adjusted organic matter estimation", {
  group <- make_horizon_row(hzname = "A", hzdept_r = 5, claytotal_r = 40)
  group$om_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("om")
  res <- related_property_estimation(group, "om", config)
  expect_equal(res$om_r, 3.5 * 1.5 * 1.3)
})

test_that("related_property_estimation() applies texture-adjusted bulk density estimation", {
  group <- make_horizon_row(claytotal_r = 30, sandtotal_r = 40)
  group$dbovendry_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  # default_property_config("dbovendry") does not set related_properties
  # (a pre-existing characteristic of the legacy reference config, carried
  # over unchanged - not something introduced by this port), so
  # related_property_estimation() bails out before reaching the
  # bulk_density branch when called with the *default* config. Supplying
  # related_properties explicitly here exercises that branch directly.
  config <- default_property_config("dbovendry")
  config$related_properties <- c("claytotal", "sandtotal")
  res <- related_property_estimation(group, "dbovendry", config)
  expect_equal(res$dbovendry_r, 1.4 - (30 - 20) * 0.01 + (40 - 50) * 0.005)
})

test_that("related_property_estimation() is a no-op for dbovendry's actual default config (related_properties unset)", {
  group <- make_horizon_row(claytotal_r = 30, sandtotal_r = 40)
  group$dbovendry_r <- NA_real_
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("dbovendry")
  res <- related_property_estimation(group, "dbovendry", config)
  expect_true(is.na(res$dbovendry_r))
})

test_that("related_property_estimation() estimates organic bulk density even under dbovendry's unconfigured default, and even when unsuitable_horizon is TRUE", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O")
  group$dbovendry_r <- NA_real_
  group$dbovendry_l <- NA_real_  # no reported range: the fixture's defaults are mineral values
  group$dbovendry_h <- NA_real_
  group$om_r <- 65
  group$unsuitable_horizon <- TRUE  # as is_unsuitable() would set it without exclude_organic
  config <- default_property_config("dbovendry")  # related_properties intentionally unset
  res <- related_property_estimation(group, "dbovendry", config)
  expect_equal(res$dbovendry_r, estimate_organic_bulk_density(65))
  expect_true(res$dbovendry_r < 0.5)
  expect_match(res$infill_method, "related_organic_matter_ptf")
})

test_that("related_property_estimation() never overwrites real reported texture on an organic-designated horizon", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O", sandtotal_r = 15, silttotal_r = 20)
  group$claytotal_r <- NA_real_
  group$om_r <- 40
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("claytotal")
  res <- related_property_estimation(group, "claytotal", config)
  # Genuinely missing texture on an organic row must NOT be invented (sum-to-100 estimator
  # excludes organic rows from can_estimate) - stays NA rather than being back-filled to 65.
  expect_true(is.na(res$claytotal_r))

  # But when texture IS already reported on an organic row, it must never be touched/discarded.
  group2 <- make_horizon_row(hzname = "Oa", genhz = "O", sandtotal_r = 15, silttotal_r = 20,
                             claytotal_r = 10)
  group2$om_r <- 40
  group2$unsuitable_horizon <- FALSE
  res2 <- related_property_estimation(group2, "claytotal", config)
  expect_equal(res2$claytotal_r, 10)
})

test_that("related_property_estimation() estimates organic water retention from bulk density, ahead of Saxton-Rawls", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O")
  group$wthirdbar_r <- NA_real_
  group$wfifteenbar_r <- NA_real_
  group$dbovendry_r <- 0.15
  group$om_r <- 60
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("wthirdbar")

  res_fc <- related_property_estimation(group, "wthirdbar", config)
  expect_equal(res_fc$wthirdbar_r, estimate_organic_water_retention(0.15, "wthirdbar"))
  expect_true(res_fc$wthirdbar_r > 70)  # well above the old mineral wthirdbar ceiling of 70
  expect_match(res_fc$infill_method, "related_organic_ptf")

  config_wp <- default_property_config("wfifteenbar")
  res_wp <- related_property_estimation(group, "wfifteenbar", config_wp)
  expect_equal(res_wp$wfifteenbar_r, estimate_organic_water_retention(0.15, "wfifteenbar"))
})

test_that("related_property_estimation() falls back to the Adams bulk-density estimate for organic water retention when dbovendry_r is itself missing", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O")
  group$wthirdbar_r <- NA_real_
  group$dbovendry_r <- NA_real_
  group$om_r <- 65
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("wthirdbar")
  res <- related_property_estimation(group, "wthirdbar", config)
  expected_db <- estimate_organic_bulk_density(65)
  expect_equal(res$wthirdbar_r, estimate_organic_water_retention(expected_db, "wthirdbar"))
})

test_that("related_property_estimation() estimates organic CEC above the mineral-calibrated cap", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O", claytotal_r = 5)
  group$cec7_r <- NA_real_
  group$om_r <- 60
  group$unsuitable_horizon <- FALSE
  config <- default_property_config("cec7")
  res <- related_property_estimation(group, "cec7", config)
  expect_true(res$cec7_r > 100)
  expect_match(res$infill_method, "related_organic_om")
})

test_that("related_property_estimation() estimates a wide-uncertainty organic pH, even under ph1to1h2o's unconfigured default", {
  group <- make_horizon_row(hzname = "Oa", genhz = "O")
  group$ph1to1h2o_r <- NA_real_
  group$om_r <- 55
  group$unsuitable_horizon <- TRUE  # as is_unsuitable() would set it without exclude_organic
  config <- default_property_config("ph1to1h2o")  # related_properties intentionally unset
  res <- related_property_estimation(group, "ph1to1h2o", config)
  expect_equal(res$ph1to1h2o_r, 5.5)
  expect_equal(res$ph1to1h2o_l, 3.5)
  expect_equal(res$ph1to1h2o_h, 7.5)
  expect_match(res$infill_method, "related_organic_wide_uncertainty")
})

test_that("infill_rfv_property_integrated() fills organic-material rows with a near-zero rock-fragment estimate", {
  df <- data.frame(
    cokey = "1", hzname = "Oa", genhz = "O",
    hzdept_r = 0, hzdepb_r = 40, om_r = 45,
    rfv_r = NA_real_, rfv_l = NA_real_, rfv_h = NA_real_,
    stringsAsFactors = FALSE
  )
  res <- infill_rfv_property_integrated(df)
  expect_equal(res$rfv_r, 0.5)
  expect_equal(res$rfv_l, 0)
  expect_equal(res$rfv_h, 3)
  expect_match(res$infill_method, "rfv:related_organic_near_zero")
})

test_that("infill_rfv_property_integrated() preserves real reported RFV on an organic-material row", {
  df <- data.frame(
    cokey = "1", hzname = "Oa", genhz = "O",
    hzdept_r = 0, hzdepb_r = 40, om_r = 45,
    rfv_r = 8, rfv_l = NA_real_, rfv_h = NA_real_,
    stringsAsFactors = FALSE
  )
  res <- infill_rfv_property_integrated(df)
  expect_equal(res$rfv_r, 8)
})

test_that("related_property_estimation()'s vectorized branches match the original per-row scalar loop across many rows", {
  # Regression test for the PERFORMANCE_IMPROVEMENT_PLAN.md Tier 2 related_property_estimation()
  # fix: reimplements the ORIGINAL per-row for-loop version of each branch here and checks the
  # vectorized version matches it exactly across a synthetic multi-row dataset with randomized
  # missingness patterns (not just the single-row cases the tests above already cover).
  old_related_property_estimation <- function(group, property_name, property_config) {
    property_col <- paste0(property_name, "_r")
    if (!property_col %in% names(group)) return(group)
    suitable_mask <- if ("unsuitable_horizon" %in% names(group)) !group$unsuitable_horizon else rep(TRUE, nrow(group))
    if (is.null(property_config$related_properties)) return(group)
    missing_mask <- is.na(group[[property_col]]) & suitable_mask
    if (!any(missing_mask)) return(group)
    if (!"infill_method" %in% names(group)) group$infill_method <- ""

    mark_estimated <- function(group, idx, tag) {
      group$infill_method[idx] <- paste0(group$infill_method[idx], property_col, ":", tag, "; ")
      group
    }

    if (property_config$type == 'texture') {
      texture_cols <- paste0(property_config$related_properties, "_r")
      available_cols <- intersect(texture_cols, names(group))
      if (length(available_cols) >= 2) {
        for (idx in which(missing_mask)) {
          other_values <- unlist(group[idx, available_cols])
          if (sum(!is.na(other_values)) >= 2) {
            sum_others <- sum(other_values, na.rm = TRUE)
            group[[property_col]][idx] <- max(0, min(100, 100 - sum_others))
            group <- mark_estimated(group, idx, "related_texture_sum")
          }
        }
      }
    } else if (property_config$type == 'cec') {
      for (idx in which(missing_mask)) {
        clay <- if ('claytotal_r' %in% names(group)) group$claytotal_r[idx] else NA_real_
        om <- if ('om_r' %in% names(group)) group$om_r[idx] else NA_real_
        if (!is.na(clay) || !is.na(om)) {
          estimated_cec <- 0
          if (!is.na(clay)) estimated_cec <- estimated_cec + (clay * 0.5)
          if (!is.na(om)) estimated_cec <- estimated_cec + (om * 20)
          estimated_cec <- max(2, estimated_cec)
          group[[property_col]][idx] <- max(0, min(100, estimated_cec))
          group <- mark_estimated(group, idx, "related_clay_om")
        }
      }
    } else if (property_config$type == 'ph') {
      for (idx in which(missing_mask)) {
        estimated_ph <- 6.2
        if ('hzname' %in% names(group) && !is.na(group$hzname[idx])) {
          hzname <- toupper(as.character(group$hzname[idx]))
          if (substr(hzname, 1, 1) == 'A') estimated_ph <- estimated_ph - 0.3
          else if (substr(hzname, 1, 1) == 'C') estimated_ph <- estimated_ph + 0.2
        }
        if ('om_r' %in% names(group) && !is.na(group$om_r[idx])) {
          if (group$om_r[idx] > 5) estimated_ph <- estimated_ph - 0.4
        }
        group[[property_col]][idx] <- max(3.0, min(10.0, estimated_ph))
        group <- mark_estimated(group, idx, "related_horizon_om")
      }
    } else if (property_config$type == 'organic_matter') {
      for (idx in which(missing_mask)) {
        estimated_om <- 2.0
        if ('hzdept_r' %in% names(group) && !is.na(group$hzdept_r[idx])) {
          depth <- group$hzdept_r[idx]
          estimated_om <- if (depth <= 15) 3.5 else if (depth <= 30) 1.8 else if (depth <= 50) 0.8 else 0.3
        }
        if ('hzname' %in% names(group) && !is.na(group$hzname[idx])) {
          hzname <- toupper(as.character(group$hzname[idx]))
          if (substr(hzname, 1, 1) == 'A') estimated_om <- estimated_om * 1.5
          else if (substr(hzname, 1, 1) == 'C') estimated_om <- 0.2
        }
        if ('claytotal_r' %in% names(group) && !is.na(group$claytotal_r[idx])) {
          clay_content <- group$claytotal_r[idx]
          if (clay_content > 35) estimated_om <- estimated_om * 1.3
          else if (clay_content < 15) estimated_om <- estimated_om * 0.7
        }
        group[[property_col]][idx] <- max(0, min(50, estimated_om))
        group <- mark_estimated(group, idx, "related_depth_horizon")
      }
    } else if (property_config$type == 'bulk_density' && any(c('sandtotal_r', 'claytotal_r') %in% names(group))) {
      for (idx in which(missing_mask)) {
        clay <- if ('claytotal_r' %in% names(group)) group$claytotal_r[idx] else NA_real_
        sand <- if ('sandtotal_r' %in% names(group)) group$sandtotal_r[idx] else NA_real_
        if (!is.na(clay) || !is.na(sand)) {
          base_bd <- 1.4
          if (!is.na(clay)) base_bd <- base_bd - (clay - 20) * 0.01
          if (!is.na(sand)) base_bd <- base_bd + (sand - 50) * 0.005
          group[[property_col]][idx] <- max(0.8, min(2.2, base_bd))
          group <- mark_estimated(group, idx, "related_texture")
        }
      }
    }
    group
  }

  set.seed(11)
  n <- 40
  make_group <- function(property_name, extra_cols) {
    group <- data.frame(
      hzname = sample(c("A", "Bw", "Cr", NA), n, replace = TRUE),
      hzdept_r = sample(c(5, 20, 40, 80, NA), n, replace = TRUE),
      claytotal_r = ifelse(runif(n) < 0.2, NA, runif(n, 5, 45)),
      sandtotal_r = ifelse(runif(n) < 0.2, NA, runif(n, 10, 60)),
      silttotal_r = ifelse(runif(n) < 0.2, NA, runif(n, 10, 60)),
      om_r = ifelse(runif(n) < 0.2, NA, runif(n, 0, 8)),
      unsuitable_horizon = FALSE,
      stringsAsFactors = FALSE
    )
    for (nm in names(extra_cols)) group[[nm]] <- extra_cols[[nm]]
    group[[paste0(property_name, "_r")]] <- NA_real_
    group
  }

  # water_retention is deliberately excluded here: it is no longer a straight vectorization of the
  # old per-row loop (it now runs Saxton-Rawls first, clay-linear only as a last resort) - covered
  # by its own dedicated tests above.
  configs <- list(
    claytotal = default_property_config("claytotal"),
    cec7 = { c <- default_property_config("cec7"); c },
    om = default_property_config("om")
  )
  # ph1to1h2o/dbovendry need related_properties supplied explicitly (their real default configs
  # leave it unset - see the dedicated no-op tests above).
  ph_config <- default_property_config("ph1to1h2o"); ph_config$related_properties <- c("om")
  bd_config <- default_property_config("dbovendry"); bd_config$related_properties <- c("claytotal", "sandtotal")

  cases <- list(
    list(property = "claytotal", config = configs$claytotal),
    list(property = "cec7", config = configs$cec7),
    list(property = "ph1to1h2o", config = ph_config),
    list(property = "om", config = configs$om),
    list(property = "dbovendry", config = bd_config)
  )

  for (case in cases) {
    group <- make_group(case$property, list())
    expected <- old_related_property_estimation(group, case$property, case$config)
    actual <- related_property_estimation(group, case$property, case$config)
    expect_equal(actual, expected, tolerance = 1e-12, label = paste("property:", case$property))
  }
})

test_that("infill_soil_property() fills missing _l/_h from a complete horizon, and recovers a value via cross-component interpolation", {
  df <- data.frame(
    cokey = c("1", "1", "2"),
    hzname = c("A", "B", "A"),
    hzdept_r = c(0, 20, 0),
    hzdepb_r = c(20, 40, 15),
    om_l = c(1, NA, 2), om_r = c(2, 3, NA), om_h = c(4, NA, 6)
  )
  res <- infill_soil_property(df, "om")
  expect_true(is.finite(res$om_h[2]))  # row 2's om_h recovered from its own om_r + a learned/contextual spread
  expect_true(is.finite(res$om_l[2]))
  # Row 3 (cokey "2") has a depth midpoint of 7.5cm; row 1 (cokey "1") has a
  # midpoint of 10cm - within cross-component interpolation's 15cm tolerance,
  # so row 3's om_r is now recovered from row 1's om_r (=2) rather than
  # staying NA. This is the intended behavior once cross-component
  # interpolation (Strategy 4) is implemented for real - previously, with
  # that strategy stubbed out, row 3 had no way to borrow from another
  # component and stayed NA.
  expect_equal(res$om_r[3], 2)
})

test_that("default_property_config()/create_custom_property_config() return usable configs", {
  db_config <- default_property_config("dbovendry")
  expect_equal(db_config$units, "g/cm^3")  # non-ASCII unit symbol replaced with ASCII-safe text
  expect_true(is.numeric(db_config$typical_range))

  custom <- create_custom_property_config("my_property", property_type = "generic", typical_range = c(0, 10))
  expect_equal(custom$typical_range, c(0, 10))
})

test_that("validate_property_config() accepts a well-formed config and rejects malformed ones", {
  good <- list(type = "generic", units = "%", fallback_range = 5)
  expect_true(validate_property_config(good, "test_prop"))

  expect_error(validate_property_config(list(type = "generic"), "test_prop"), "missing required fields")
  expect_error(validate_property_config(list(type = "generic", units = "%", fallback_range = -1), "test_prop"),
               "must be a positive number")
  expect_error(validate_property_config(list(type = "generic", units = "%", fallback_range = 1,
                                             typical_range = c(10, 5)), "test_prop"),
               "min < max")
  expect_error(validate_property_config("not a list", "test_prop"), "must be a list")
})

test_that("rfv_range_category() categorizes RFV values at documented boundaries", {
  expect_equal(rfv_range_category(NA), "none")
  expect_equal(rfv_range_category(0), "none")
  expect_equal(rfv_range_category(5), "low")
  expect_equal(rfv_range_category(5.001), "moderate")
  expect_equal(rfv_range_category(15), "moderate")
  expect_equal(rfv_range_category(15.001), "high")
  expect_equal(rfv_range_category(35), "high")
  expect_equal(rfv_range_category(35.001), "very_high")
  expect_equal(rfv_range_category(60), "very_high")
  expect_equal(rfv_range_category(61), "extreme")
})

test_that("apply_property_constraints() clamps per property type and typical_range", {
  texture_config <- list(type = "texture", units = "%", fallback_range = 5, typical_range = c(0, 100))
  expect_equal(apply_property_constraints(c(-10, 50, 150), texture_config), c(0, 50, 100))

  ph_config <- list(type = "ph", units = "pH units", fallback_range = 0.5)
  expect_equal(apply_property_constraints(c(-1, 7, 20), ph_config), c(0, 7, 14))

  rfv_config <- list(type = "rock_fragments", units = "%", fallback_range = 5)
  expect_equal(apply_property_constraints(c(-5, 50, 200), rfv_config), c(0.01, 50, 95))

  generic_config <- list(type = "generic", units = "unknown", fallback_range = 5)
  expect_equal(apply_property_constraints(c(-3, 10), generic_config), c(0, 10))

  expect_true(all(is.na(apply_property_constraints(c(NA, NA), texture_config))))
})

test_that("create_validation_config()/add_range_rule()/apply_validation_rules() round-trip correctly", {
  config <- create_validation_config()
  expect_equal(config$range_rules, list())

  config <- add_range_rule(config, "sandtotal", min_val = 0, max_val = 100)
  result <- apply_validation_rules(c(-5, 50, 150), "sandtotal", config)
  expect_equal(result$violations, c(TRUE, FALSE, TRUE))
  expect_equal(result$rules_applied, 1)

  # A rule for a different property doesn't apply
  result_other <- apply_validation_rules(c(-5, 50, 150), "claytotal", config)
  expect_equal(result_other$violations, c(FALSE, FALSE, FALSE))
})

test_that("add_relationship_rule() records the rule but apply_validation_rules() does not yet enforce it (matches legacy behavior)", {
  config <- create_validation_config()
  config <- add_relationship_rule(config, c("sandtotal", "claytotal", "silttotal"),
                                  relationship_type = "sum", expected_sum = 100)
  expect_equal(length(config$relationship_rules), 1)
  # No range_rules were added, so nothing is flagged even for a clearly
  # invalid value - relationship_rules are recorded but not consumed, as in
  # the original reference implementation.
  result <- apply_validation_rules(c(1000), "sandtotal", config)
  expect_equal(result$violations, FALSE)
  expect_equal(result$rules_applied, 0)
})

test_that("summarize_unsuitable_horizons() summarizes excluded horizon types", {
  df <- data.frame(
    hzname = c("A", "O", "R", "Bt"),
    unsuitable_horizon = c(FALSE, TRUE, TRUE, FALSE)
  )
  result <- summarize_unsuitable_horizons(df)
  expect_equal(result$n_unsuitable, 2)
  expect_setequal(result$horizon_types, c("O", "R"))

  expect_error(summarize_unsuitable_horizons(data.frame(x = 1)), "unsuitable_horizon")
})

test_that("infill_property_range_values() classifies depth zones correctly (regression for an apply()-coercion bug)", {
  # Regression test for the PERFORMANCE_IMPROVEMENT_PLAN.md Tier 2 infill_property_range_values()
  # fix. The OLD apply(df, 1, ...) implementation coerced the entire row (all of df's columns) to
  # character via as.matrix() before calling calculate_property_lower_bound()/upper_bound(), which
  # read hzdepb_r WITHOUT as.numeric() for its depth-zone classification (if (depth <= 30) ...) -
  # so with hzdepb_r coerced to character, "5" <= "30" was a STRING comparison (FALSE, since "5" >
  # "30" lexicographically), silently misclassifying a 5cm-deep horizon as "depth_deep" instead of
  # "depth_surface". The new column-subsetted, type-preserving implementation fixes this. Distinct
  # hznames per row (never repeating 3x) keep the horizon-specific learned range from ever
  # qualifying, isolating the depth-zone branch as the one that determines the spread used.
  surface_rows <- data.frame(
    hzname = c("Ax1", "Ax2", "Ax3"), hzdepb_r = c(10, 20, 25),
    testprop_r = 10, testprop_l = 8, testprop_h = 12  # spread = 2 both sides
  )
  deep_rows <- data.frame(
    hzname = c("Cx1", "Cx2", "Cx3"), hzdepb_r = c(120, 150, 180),
    testprop_r = 10, testprop_l = 0, testprop_h = 20  # spread = 10 both sides
  )
  target_row <- data.frame(
    hzname = "Ax_target", hzdepb_r = 5,  # shallow - must classify as depth_surface, not depth_deep
    testprop_r = 10, testprop_l = NA_real_, testprop_h = NA_real_
  )
  df <- rbind(surface_rows, deep_rows, target_row)

  property_config <- list(type = "other", fallback_range = 99, typical_range = NULL)
  result <- infill_property_range_values(df, "testprop", property_config)

  target_idx <- nrow(result)
  # Correct (depth_surface) classification -> spread 2, not the depth_deep spread of 10.
  expect_equal(result$testprop_l[target_idx], 8)
  expect_equal(result$testprop_h[target_idx], 12)
})

test_that("learn_property_ranges() returns the fallback spread (not an error) when _l/_h columns are absent", {
  # Regression: a point-estimate source has only _r. Without the guard, `df[[l_col]]` is NULL,
  # `complete_mask` collapses to logical(0), and `df[complete_mask, ]` errors on a tibble.
  cfg <- default_property_config("claytotal")
  for (ctor in list(data.frame, tibble::tibble)) {
    df <- ctor(claytotal_r = c(15, 22, 30))
    r <- learn_property_ranges(df, "claytotal", cfg)
    expect_equal(r$default_spread, as.numeric(cfg$fallback_range))
  }
  # infill_property_range_values() then still produces _l/_h from that fallback
  out <- infill_property_range_values(tibble::tibble(hzname = "A", claytotal_r = 20), "claytotal", cfg)
  expect_false(is.na(out$claytotal_l))
  expect_false(is.na(out$claytotal_h))
})

test_that("related_property_estimation() leaves organic bulk density missing when there is no organic-matter value", {
  base <- data.frame(hzname = c("Oa", "A"), hzdept_r = c(0, 20), hzdepb_r = c(20, 40),
                     dbovendry_r = c(NA, 1.3), claytotal_r = c(30, 20), sandtotal_r = c(40, 50))
  cfg <- list(type = "bulk_density")
  for (group in list(base, transform(base, om_r = c(NA_real_, 2)))) {
    res <- related_property_estimation(group, "dbovendry", cfg)
    expect_true(is.na(res$dbovendry_r[1]))
    expect_equal(res$dbovendry_r[2], 1.3)
    expect_false(any(grepl("related_", res$infill_method)))
  }
})

# Organic/mineral separation in the infill pipeline
organic_fixture <- function() {
  data.frame(
    mukey = "1", cokey = "a", compname = "x",
    hzname = c("Oa", "A", "Cg"),
    hzdept_r = c(0, 15, 30), hzdepb_r = c(15, 30, 100),
    om_r = c(70, 4, 0.5),
    sandtotal_r = c(NA, 40, 45), silttotal_r = c(NA, 40, 35), claytotal_r = c(NA, 20, 20),
    dbovendry_r = c(NA, 1.3, 1.6),
    wthirdbar_r = c(NA, 25, 22), wfifteenbar_r = c(NA, 12, 11),
    ph1to1h2o_r = c(NA, 6.5, 7), cec7_r = c(NA, 15, 10), rfv_r = c(NA, 2, 2),
    stringsAsFactors = FALSE
  )
}

test_that("infill_ssurgo_data() never fills an organic horizon from mineral horizons", {
  out <- infill_ssurgo_data(organic_fixture())
  oa <- out[out$hzname == "Oa", ]
  expect_true(all(is.na(c(oa$sandtotal_r, oa$claytotal_r, oa$silttotal_r))))
  expect_equal(oa$dbovendry_r, estimate_organic_bulk_density(70))
  expect_equal(oa$ph1to1h2o_r, 5.5)
  expect_gte(oa$cec7_r, 80)
  expect_match(oa$infill_method, "wthirdbar_r:related_organic_ptf")
  expect_false(".material_organic" %in% names(out))
})

test_that("infill_ssurgo_data() never fills a mineral horizon from organic horizons", {
  d <- organic_fixture()
  d$hzname <- c("Oa1", "Oa2", "Cg")
  d$om_r <- c(70, 60, 0.5)
  d$dbovendry_r <- c(0.15, 0.18, NA)
  d$sandtotal_r <- c(NA, NA, 45)
  d$silttotal_r <- c(NA, NA, 35)
  d$claytotal_r <- c(NA, NA, 20)
  out <- infill_ssurgo_data(d)
  # No mineral donor exists, so Cg stays missing instead of taking the peat mean (~0.17)
  expect_true(is.na(out$dbovendry_r[out$hzname == "Cg"]))
  expect_true(all(is.na(out$sandtotal_r[out$hzname != "Cg"])))
})

test_that("organic horizons with texture and bulk density do not get Saxton-Rawls water retention", {
  d <- organic_fixture()
  d$sandtotal_r[1] <- 30
  d$silttotal_r[1] <- 50
  d$claytotal_r[1] <- 20
  d$dbovendry_r[1] <- 0.2
  out <- infill_ssurgo_data(d)
  expect_equal(out$wthirdbar_r[1], estimate_organic_water_retention(0.2, "wthirdbar"))
})

test_that("an unrelated organic row does not change how mineral rows are filled", {
  d <- data.frame(
    cokey = c("a", "a", "b"), hzname = c("Bw", "Bw2", "Oa"),
    hzdept_r = c(0, 20, 0), hzdepb_r = c(20, 50, 20), om_r = c(1, 1, 70),
    ph1to1h2o_r = c(NA, 8.2, NA), stringsAsFactors = FALSE
  )
  cfg <- default_property_config("ph1to1h2o")
  together <- related_property_estimation(d, "ph1to1h2o", cfg)
  alone <- related_property_estimation(d[1:2, ], "ph1to1h2o", cfg)
  expect_equal(together$ph1to1h2o_r[1:2], alone$ph1to1h2o_r)
  expect_equal(together$ph1to1h2o_r[3], 5.5)
})

test_that("an organic horizon without om_r keeps it missing and keeps measured bulk density", {
  d <- data.frame(
    cokey = "a", hzname = c("Oa", "Oe"), hzdept_r = c(0, 40), hzdepb_r = c(40, 90),
    om_r = c(NA_real_, NA), sandtotal_r = c(NA_real_, NA), silttotal_r = c(NA_real_, NA),
    claytotal_r = c(NA_real_, NA), dbovendry_r = c(0.15, 0.2), rfv_r = c(NA_real_, NA),
    stringsAsFactors = FALSE
  )
  out <- infill_ssurgo_data(d)
  expect_true(all(is.na(out$om_r)))
  expect_equal(out$dbovendry_r, c(0.15, 0.2))
})

test_that("organic estimates keep reported low/high values", {
  d <- data.frame(
    cokey = "a", hzname = "Oa", hzdept_r = 0, hzdepb_r = 20, om_r = 70,
    ph1to1h2o_l = 4.0, ph1to1h2o_r = NA_real_, ph1to1h2o_h = 4.6,
    stringsAsFactors = FALSE
  )
  res <- related_property_estimation(d, "ph1to1h2o", default_property_config("ph1to1h2o"))
  expect_equal(c(res$ph1to1h2o_l, res$ph1to1h2o_r, res$ph1to1h2o_h), c(4.0, 4.6, 4.6))
})

test_that("range infill does not apply mineral limits to organic horizons", {
  d <- data.frame(
    cokey = "a", hzname = c("Oa", "Oe"), hzdept_r = c(0, 20), hzdepb_r = c(20, 40),
    om_r = c(70, 70), dbovendry_r = c(0.2, NA), stringsAsFactors = FALSE
  )
  res <- infill_soil_property(d, "dbovendry")
  expect_true(all(res$dbovendry_l < res$dbovendry_r))
})

test_that("organic horizons without organic donors get organic-width ranges", {
  d <- data.frame(
    cokey = "a", hzname = c("Oa", "A"), hzdept_r = c(0, 20), hzdepb_r = c(20, 40),
    om_r = c(70, 3), cec7_r = c(NA, 15), wthirdbar_r = c(NA, 25), dbovendry_r = c(0.2, 1.3),
    claytotal_r = c(NA, 20), stringsAsFactors = FALSE
  )
  cec <- infill_soil_property(d, "cec7")
  expect_equal(c(cec$cec7_l[1], cec$cec7_h[1]), c(80, 350))
  water <- infill_soil_property(d, "wthirdbar")
  expect_equal(c(water$wthirdbar_l[1], water$wthirdbar_h[1]), c(60, max(85, water$wthirdbar_r[1])))
  bulk <- infill_soil_property(d, "dbovendry")
  expect_equal(c(bulk$dbovendry_l[1], bulk$dbovendry_h[1]), 0.2 * c(0.8, 1.2))
})

test_that("range infill keeps reported organic low/high values", {
  cases <- list(
    cec7 = c(120, 180, 220), wthirdbar = c(65, 75, 85), dbovendry = c(0.10, 0.15, 0.20)
  )
  for (property in names(cases)) {
    d <- data.frame(cokey = "a", hzname = "Oa", hzdept_r = 0, hzdepb_r = 20, om_r = 70)
    d[paste0(property, c("_l", "_r", "_h"))] <- as.list(cases[[property]])
    out <- infill_soil_property(d, property)
    expect_equal(unname(unlist(out[paste0(property, c("_l", "_r", "_h"))])), cases[[property]])
  }
})

test_that("organic CEC is estimated as om_r * 2, with an 80 floor", {
  d <- data.frame(
    cokey = c("a", "b"), hzname = c("Oa", "Oa"), hzdept_r = c(0, 0), hzdepb_r = c(20, 20),
    om_r = c(65, 25), cec7_r = c(NA_real_, NA_real_), unsuitable_horizon = FALSE,
    stringsAsFactors = FALSE
  )
  res <- related_property_estimation(d, "cec7", default_property_config("cec7"))
  expect_equal(res$cec7_r, c(130, 80))
})
