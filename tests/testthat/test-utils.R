test_that("is_unsuitable() vectorized toupper()/trimws() matches the original per-row computation", {
  # Regression test for the PERFORMANCE_IMPROVEMENT_PLAN.md Tier 2 is_unsuitable() fix:
  # toupper()/trimws() are now computed once (vectorized) instead of per-row inside the
  # classification loop - this must be a pure vectorization with identical results.
  data <- data.frame(
    hzname = c(" a ", "Bw", "R", " r ", "  ", NA, "2Cr1", "Om", "Bt"),
    desgnmaster = c("A", "B", "R", "C", NA, "O", "C", NA, "B"),
    stringsAsFactors = FALSE
  )
  result <- is_unsuitable(data)
  expect_length(result, nrow(data))
  expect_true(result[3])   # "R" hzname
  expect_true(result[4])   # " r " trims/uppercases to "R", matches R$ pattern
  expect_true(result[6])   # NA hzname but desgnmaster "O"
  expect_false(result[2])  # "Bw" - ordinary suitable horizon
})

test_that("is_unsuitable() works when desgnmaster is absent (no crash, master treated as NA)", {
  data <- data.frame(hzname = c("A", "R", "Bw"), stringsAsFactors = FALSE)
  result <- is_unsuitable(data)
  expect_length(result, 3)
  expect_true(result[2])
  expect_false(result[1])
})

test_that("is_unsuitable() returns all FALSE when hzname_col is missing", {
  data <- data.frame(other_col = 1:3)
  expect_equal(is_unsuitable(data), rep(FALSE, 3))
})

test_that("is_unsuitable(exclude_organic = TRUE) un-flags organic rows but keeps restrictive rows flagged", {
  data <- data.frame(
    hzname = c("Oi", "A", "R", "2R", "Bt"),
    desgnmaster = c(NA, "A", "R", NA, NA),
    stringsAsFactors = FALSE
  )
  default_result <- is_unsuitable(data)
  organic_excluded <- is_unsuitable(data, exclude_organic = TRUE)

  # Default (exclude_organic = FALSE) behavior is unchanged - backward-compatibility guard.
  expect_equal(default_result, c(TRUE, FALSE, TRUE, TRUE, FALSE))
  # exclude_organic = TRUE only un-flags the organic row; restrictive rows stay flagged.
  expect_equal(organic_excluded, c(FALSE, FALSE, TRUE, TRUE, FALSE))
})

test_that("is_unsuitable(exclude_organic = TRUE) also skips the organic_horizon column when present", {
  data <- data.frame(
    hzname = c("A", "Bw"), organic_horizon = c(TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  expect_true(is_unsuitable(data)[1])
  expect_false(is_unsuitable(data, exclude_organic = TRUE)[1])
})

test_that("classify_horizon_material() classifies structural-only, compositional-only, both, and neither", {
  data <- data.frame(
    hzname = c("Oi", "A", "Oa", "Bw"),
    om_r = c(NA, 25, 30, 2),
    stringsAsFactors = FALSE
  )
  result <- classify_horizon_material(data)
  expect_equal(result, c("organic", "organic", "organic", "mineral"))
})

test_that("classify_horizon_material() lets restrictive layers win when a row matches both patterns", {
  # desgnmaster "R" (restrictive) on a row whose hzname also happens to match the organic
  # "(^|[0-9]+)O" pattern (a contrived case; SSURGO wouldn't normally combine these, but the
  # classifier must resolve the conflict deterministically toward "restrictive").
  data <- data.frame(hzname = c("2O", "Bt"), desgnmaster = c("R", "R"), stringsAsFactors = FALSE)
  expect_equal(classify_horizon_material(data), c("restrictive", "restrictive"))
})

test_that("classify_horizon_material() tolerates a missing om_col", {
  data <- data.frame(hzname = c("Oi", "Bw"), stringsAsFactors = FALSE)
  expect_equal(classify_horizon_material(data), c("organic", "mineral"))
})

test_that("is_organic_material() is a logical shorthand for classify_horizon_material() == 'organic'", {
  data <- data.frame(hzname = c("Oi", "Bw", "R"), om_r = c(NA, 5, NA), stringsAsFactors = FALSE)
  expect_equal(is_organic_material(data), c(TRUE, FALSE, FALSE))
})

test_that("restrictive-horizon patterns are matched in their original case", {
  restrictive <- data.frame(hzname = c("Cr", "2Cd", "Cx", "Bkm", "R", "2R"), stringsAsFactors = FALSE)
  expect_equal(classify_horizon_material(restrictive), rep("restrictive", 6))
  expect_true(all(is_unsuitable(restrictive)))
  other <- data.frame(hzname = c("2M", "Bt", "Oa", "BCr"), stringsAsFactors = FALSE)
  expect_false("restrictive" %in% classify_horizon_material(other))
})

test_that("fragipan x suffixes are restrictive", {
  fragipan <- data.frame(
    hzname = c("Bx", "Bx1", "Btx", "2Btx2", "Bgx", "E/Bx", "Btx/E", "Cx"),
    stringsAsFactors = FALSE
  )
  expect_equal(classify_horizon_material(fragipan), rep("restrictive", nrow(fragipan)))
  expect_true(all(is_unsuitable(fragipan)))
  other <- data.frame(hzname = c("A", "Bt", "BX", "Oa", "Ap"), stringsAsFactors = FALSE)
  expect_false("restrictive" %in% classify_horizon_material(other))
})

test_that("classify_horizon_material() compares organic matter stored as text numerically", {
  d <- data.frame(hzname = c("A", "A"), om_r = c("3", "25"), stringsAsFactors = FALSE)
  expect_equal(classify_horizon_material(d), c("mineral", "organic"))
})
