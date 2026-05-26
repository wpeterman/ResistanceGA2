make_commute_recommendation_raster <- function(nrows, ncols = nrows) {
  r <- terra::rast(
    nrows = nrows,
    ncols = ncols,
    xmin = 0,
    xmax = ncols,
    ymin = 0,
    ymax = nrows
  )
  terra::values(r) <- 1
  r
}

test_that("recommend_commute_settings keeps small benchmark cases exact", {
  r <- make_commute_recommendation_raster(250)

  rec <- recommend_commute_settings(r, n.Pops = 20)

  expect_identical(rec$method, "commuteDistance")
  expect_identical(rec$commute.approx, "none")
  expect_identical(rec$approx.factor, 1L)
  expect_false(rec$rerun_exact)
  expect_false(rec$selected_pairs)
  expect_identical(rec$benchmark_band_base, "small")
  expect_identical(rec$benchmark_band, "small")
})

test_that("recommend_commute_settings uses factor 2 for intermediate workloads", {
  r <- make_commute_recommendation_raster(600)

  rec <- recommend_commute_settings(r, n.Pops = 40)

  expect_identical(rec$commute.approx, "aggregate")
  expect_identical(rec$approx.factor, 2L)
  expect_true(rec$rerun_exact)
  expect_identical(rec$benchmark_band_base, "intermediate")
  expect_identical(rec$benchmark_band, "intermediate")
})

test_that("recommend_commute_settings shifts selected-pair workflows toward exact settings", {
  r <- make_commute_recommendation_raster(600)
  keep <- c(1L, 0L, 1L, 1L, 0L, 1L)

  rec <- recommend_commute_settings(
    r,
    n.Pops = 4,
    keep = keep
  )

  expect_true(rec$selected_pairs)
  expect_identical(rec$benchmark_band_base, "intermediate")
  expect_identical(rec$benchmark_band, "small")
  expect_identical(rec$commute.approx, "none")
  expect_identical(rec$approx.factor, 1L)
})

test_that("recommend_commute_settings uses factor 4 for the largest workloads", {
  r <- make_commute_recommendation_raster(1000)

  rec <- recommend_commute_settings(r, n.Pops = 100)

  expect_identical(rec$benchmark_band_base, "large")
  expect_identical(rec$benchmark_band, "large")
  expect_identical(rec$commute.approx, "aggregate")
  expect_identical(rec$approx.factor, 4L)
  expect_true(rec$rerun_exact)
})

test_that("recommend_commute_settings reduces large selected-pair cases to factor 2", {
  r <- make_commute_recommendation_raster(1000)
  pairs_to_include <- c(1L, 0L, 1L, 1L, 0L, 1L)

  rec <- recommend_commute_settings(
    r,
    n.Pops = 4,
    pairs_to_include = pairs_to_include
  )

  expect_true(rec$selected_pairs)
  expect_identical(rec$benchmark_band_base, "large")
  expect_identical(rec$benchmark_band, "intermediate")
  expect_identical(rec$commute.approx, "aggregate")
  expect_identical(rec$approx.factor, 2L)
})

test_that("recommend_commute_settings validates keep arguments", {
  r <- make_commute_recommendation_raster(250)

  expect_error(
    recommend_commute_settings(
      r,
      n.Pops = 10,
      keep = c(1L, 0L),
      pairs_to_include = c(1L, 1L)
    ),
    "either 'keep' or 'pairs_to_include'"
  )
})
