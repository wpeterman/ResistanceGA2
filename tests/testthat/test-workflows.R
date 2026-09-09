get_pkg_data <- function(name) {
  data_env <- new.env(parent = emptyenv())
  utils::data(list = name, package = "ResistanceGA2", envir = data_env)
  get(name, envir = data_env)
}

unwrap_raster <- function(x) {
  if (inherits(x, "PackedSpatRaster")) {
    terra::unwrap(x)
  } else {
    x
  }
}

make_temp_dir <- function(prefix = "ResistanceGA2-test-") {
  path <- tempfile(pattern = prefix)
  dir.create(path, recursive = TRUE)
  paste0(normalizePath(path, winslash = "/"), "/")
}

with_test_plot <- function(code) {
  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}

make_pairwise_example <- function(n = 5, seed = 1) {
  set.seed(seed)
  coords <- matrix(runif(n * 2), ncol = 2)
  genetic_mat <- as.matrix(dist(coords))
  resistance_mat <- as.matrix(dist((coords * 1.25) + 0.1))

  list(
    coords = coords,
    genetic_mat = genetic_mat,
    genetic_vec = ResistanceGA2::lower(genetic_mat),
    resistance_mat = resistance_mat,
    resistance_vec = ResistanceGA2::lower(resistance_mat)
  )
}

make_smoke_inputs <- function(raster, prefix, parallel = FALSE) {
  samples_df <- get_pkg_data("samples")
  pts <- terra::vect(samples_df[, 2:3], type = "points")
  response <- ResistanceGA2::lower(as.matrix(dist(samples_df[, 2:3])))

  list(
    gdist = ResistanceGA2::gdist.prep(
      n.Pops = nrow(samples_df),
      response = response,
      samples = pts,
      method = "costDistance"
    ),
    ga = ResistanceGA2::GA.prep(
      raster = raster,
      Results.dir = tempfile(pattern = prefix),
      pop.size = 10,
      maxiter = 1,
      run = 1,
      seed = 1,
      parallel = parallel,
      monitor = FALSE,
      quiet = TRUE
    )
  )
}

make_covariate_smoke_inputs <- function(raster, prefix, n = 8, parallel = FALSE) {
  samples_df <- get_pkg_data("samples")[seq_len(n), , drop = FALSE]
  pts <- terra::vect(samples_df[, 2:3], type = "points")
  response_base <- ResistanceGA2::lower(as.matrix(dist(samples_df[, 2:3])))
  covariates <- data.frame(elev = seq_along(response_base) / 100)
  response <- response_base + covariates$elev

  list(
    gdist = ResistanceGA2::gdist.prep(
      n.Pops = nrow(samples_df),
      response = response,
      samples = pts,
      method = "costDistance",
      covariates = covariates,
      formula = response ~ elev
    ),
    ga = ResistanceGA2::GA.prep(
      raster = raster,
      Results.dir = tempfile(pattern = prefix),
      pop.size = 10,
      maxiter = 1,
      run = 1,
      seed = 1,
      parallel = parallel,
      monitor = FALSE,
      quiet = TRUE
    )
  )
}

test_that("MLPE.lmm fits vector, matrix, dist, and file inputs", {
  example <- make_pairwise_example()

  fit_vec <- ResistanceGA2::MLPE.lmm(
    resistance = example$resistance_vec,
    pairwise.genetic = example$genetic_vec,
    REML = FALSE,
    scale = FALSE
  )

  fit_mat <- ResistanceGA2::MLPE.lmm(
    resistance = example$resistance_mat,
    pairwise.genetic = example$genetic_vec,
    REML = FALSE
  )

  fit_dist <- ResistanceGA2::MLPE.lmm(
    resistance = stats::as.dist(example$resistance_mat),
    pairwise.genetic = example$genetic_vec,
    REML = FALSE
  )

  resistance_file <- file.path(make_temp_dir("mlpe-file-"), "resistance.txt")
  write.table(
    example$resistance_mat,
    file = resistance_file,
    row.names = TRUE,
    col.names = NA
  )

  fit_file <- ResistanceGA2::MLPE.lmm(
    resistance = resistance_file,
    pairwise.genetic = example$genetic_vec,
    REML = FALSE
  )

  expect_s4_class(fit_vec, "lmerMod")
  expect_s4_class(fit_mat, "lmerMod")
  expect_s4_class(fit_dist, "lmerMod")
  expect_s4_class(fit_file, "lmerMod")
  expect_true(all(is.finite(c(
    AIC(fit_vec),
    AIC(fit_mat),
    AIC(fit_dist),
    AIC(fit_file)
  ))))
})

test_that("Plot.trans returns plot objects and can write TIFF output", {
  skip_if_not(capabilities("tiff"))

  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))

  out_dir <- make_temp_dir("plot-trans-")

  p_numeric <- ResistanceGA2::Plot.trans(
    PARM = c(2.5, 100),
    Resistance = c(0, 1),
    transformation = "Monomolecular",
    marginal.plot = FALSE
  )

  p_raster <- ResistanceGA2::Plot.trans(
    PARM = c(2.5, 100),
    Resistance = terra::subset(resistance_surfaces, "continuous"),
    transformation = "Ricker",
    marginal.plot = TRUE,
    print.dir = out_dir,
    Name = "plot-test"
  )

  expect_s3_class(p_numeric, "ggplot")
  expect_true(any(c("ggExtraPlot", "ggplot") %in% class(p_raster)))
  expect_true(file.exists(file.path(out_dir, "Ricker_Transformation_plot-test.tif")))
})

test_that("Plot.trans does not explicitly print plots without a file device", {
  p <- ResistanceGA2::Plot.trans(
    PARM = c(2.5, 100),
    Resistance = c(0, 1),
    transformation = "Monomolecular",
    marginal.plot = FALSE
  )

  expect_s3_class(p, "ggplot")
  expect_equal(
    sum(grepl(
      "^[[:space:]]*print\\(p\\)$",
      trimws(deparse(body(ResistanceGA2::Plot.trans))),
      perl = TRUE
    )),
    1L
  )
})

test_that("Plot.trans validates Resistance input", {
  expect_error(
    ResistanceGA2::Plot.trans(
      PARM = c(2.5, 100),
      Resistance = 1:3,
      transformation = "Monomolecular",
      marginal.plot = FALSE
    ),
    "SpatRaster or a numeric vector of length 2"
  )
})

test_that("Diagnostic.Plots writes output for vector inputs and accepts file paths", {
  skip_if_not(capabilities("tiff"))

  example <- make_pairwise_example()
  out_dir <- make_temp_dir("diag-plots-")

  diag_out <- ResistanceGA2::Diagnostic.Plots(
    resistance.mat = example$resistance_vec,
    genetic.dist = example$genetic_vec,
    plot.dir = out_dir,
    type = "continuous",
    name = "diag-test"
  )

  expect_type(diag_out, "list")
  expect_s4_class(diag_out$model, "lmerMod")
  expect_true(file.exists(file.path(out_dir, "diag-test_DiagnosticPlots.tif")))

  matrix_out <- ResistanceGA2::Diagnostic.Plots(
    resistance.mat = example$resistance_mat,
    genetic.dist = example$genetic_vec,
    plot.dir = out_dir,
    type = "continuous",
    name = "diag-matrix"
  )
  expect_type(matrix_out, "list")
  expect_equal(nrow(matrix_out$data), length(example$genetic_vec))

  resistance_file <- file.path(out_dir, "diag-resistance.txt")
  write.table(
    example$resistance_mat,
    file = resistance_file,
    row.names = TRUE,
    col.names = NA
  )

  file_out <- ResistanceGA2::Diagnostic.Plots(
    resistance.mat = resistance_file,
    genetic.dist = example$genetic_vec,
    plot.dir = out_dir,
    type = "continuous",
    name = "diag-file"
  )
  expect_type(file_out, "list")
  expect_true(file.exists(file_out$file))
})

test_that("Combine_Surfaces returns a raster and percent contribution summary", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))

  ga_inputs <- ResistanceGA2::GA.prep(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    Results.dir = tempfile(pattern = "combine-surfaces-"),
    monitor = FALSE,
    quiet = TRUE
  )

  parm <- c(1, 5, 10, 3, 2.5, 100)

  contribution <- ResistanceGA2::Combine_Surfaces(
    PARM = parm,
    GA.inputs = ga_inputs,
    p.contribution = TRUE
  )

  expect_named(contribution, c("percent.contribution", "combined.surface"))
  expect_true(inherits(contribution$combined.surface, "SpatRaster"))
  expect_equal(nrow(contribution$percent.contribution), 2L)

  out_dir <- make_temp_dir("combine-surfaces-out-")
  combined <- ResistanceGA2::Combine_Surfaces(
    PARM = parm,
    GA.inputs = ga_inputs,
    out = out_dir,
    File.name = "combined",
    rescale = FALSE
  )

  expect_true(inherits(combined, "SpatRaster"))
  expect_true(file.exists(file.path(out_dir, "combined.asc")))
})

test_that("Resist.boot ranks simple candidate distance matrices", {
  example <- make_pairwise_example(n = 6)
  alt_mat <- as.matrix(dist((example$coords * 0.8) + 0.25))

  boot_out <- ResistanceGA2::Resist.boot(
    mod.names = c("model_1", "model_2"),
    dist.mat = list(example$resistance_mat, alt_mat),
    n.parameters = c(2, 2),
    sample.prop = 0.67,
    iters = 2,
    obs = nrow(example$genetic_mat),
    rank.method = "LL",
    genetic.mat = example$genetic_mat
  )

  expect_s3_class(boot_out, c("resga_bootstrap", "data.frame"))
  expect_equal(nrow(boot_out), 2L)
  expect_true(all(c("surface", "avg.rank", "Percent.top", "k") %in% names(boot_out)))

  boot_summary <- summary(boot_out)
  expect_s3_class(boot_summary, "summary.resga_bootstrap")
  expect_identical(boot_summary$best_surface, "model_1")
  expect_output(print(boot_summary), "ResistanceGA2 bootstrap results")

  expect_no_error(with_test_plot(plot(boot_out)))
})

test_that("Resist.boot gives equivalent serial and Windows-safe parallel results", {
  example <- make_pairwise_example(n = 6, seed = 14)
  alt_mat <- as.matrix(dist(cbind(
    example$coords[, 1],
    example$coords[, 2]^2
  )))

  run_boot <- function(n.cores) {
    set.seed(91)
    ResistanceGA2::Resist.boot(
      mod.names = c("distance", "alternative"),
      dist.mat = list(example$resistance_mat, alt_mat),
      n.parameters = c(4, 4),
      sample.prop = 0.67,
      iters = 2,
      obs = 6,
      rank.method = "RMSE",
      genetic.mat = example$genetic_mat,
      n.cores = n.cores
    )
  }

  serial <- run_boot(1)
  parallel <- run_boot(2)

  expect_equal(as.data.frame(parallel), as.data.frame(serial), tolerance = 1e-10)
  expect_true(all(is.finite(serial$avg.RMSE)))
  expect_equal(sum(serial$n), 2)
  expect_equal(sum(serial$Percent.top), 100)
})

test_that("SS_optim completes a minimal gdistance workflow", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_smoke_inputs(
    raster = terra::subset(resistance_surfaces, "continuous"),
    prefix = "ss-optim-smoke-"
  )

  ss_out <- ResistanceGA2::SS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    dist_mod = FALSE,
    null_mod = FALSE,
    diagnostic_plots = FALSE
  )

  expect_named(
    ss_out,
    c("ContinuousResults", "CategoricalResults", "AICc", "MLPE",
      "Run.Time", "MLPE.list", "cd", "k", "ga")
  )
  expect_s3_class(ss_out, "resga_ss_optim")
  expect_s3_class(ss_out$AICc, "data.frame")
  expect_length(ss_out$ga, 1L)
  expect_true("continuous" %in% names(ss_out$cd))

  ss_summary <- summary(ss_out)
  expect_s3_class(ss_summary, "summary.resga_ss_optim")
  expect_identical(ss_summary$best_surface, "continuous")
  printed <- paste(capture.output(print(ss_summary)), collapse = "\n")
  expect_match(printed, "run time \\(min\\):")
  expect_false(grepl("run time \\(sec\\):", printed))

  expect_no_error(with_test_plot(plot(ss_out)))
})

test_that("MS_optim completes a minimal multisurface workflow", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_smoke_inputs(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    prefix = "ms-optim-smoke-"
  )

  ms_out <- ResistanceGA2::MS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    diagnostic_plots = FALSE
  )

  expect_named(
    ms_out,
    c("GA.summary", "MLPE.model", "MLPE.model_REML", "AICc.tab",
      "cd", "percent.contribution", "k")
  )
  expect_s3_class(ms_out, "resga_ms_optim")
  expect_s4_class(ms_out$GA.summary, "ga")
  expect_s3_class(ms_out$AICc.tab, "data.frame")
  expect_s3_class(ms_out$percent.contribution, "data.frame")

  ms_summary <- summary(ms_out)
  expect_s3_class(ms_summary, "summary.resga_ms_optim")
  expect_false(is.na(ms_summary$best_surface))

  expect_no_error(with_test_plot(plot(ms_out)))
})

test_that("SS_optim covers covariate, distance, and null-model branches", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_covariate_smoke_inputs(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    prefix = "ss-optim-cov-"
  )

  ss_out <- ResistanceGA2::SS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    dist_mod = TRUE,
    null_mod = TRUE,
    diagnostic_plots = FALSE
  )

  expect_s3_class(ss_out$AICc, "data.frame")
  expect_true("Fixed.Effects" %in% names(ss_out$AICc))
  expect_true(all(c("Distance", "Null") %in% ss_out$AICc$Surface))
  expect_true(all(c("categorical", "continuous") %in% ss_out$AICc$Surface))

  null_terms <- ss_out$AICc$Fixed.Effects[ss_out$AICc$Surface == "Null"]
  distance_terms <- ss_out$AICc$Fixed.Effects[ss_out$AICc$Surface == "Distance"]

  expect_match(null_terms, "elev")
  expect_false(grepl("\\bcd\\b", null_terms))
  expect_match(distance_terms, "elev")
  expect_match(distance_terms, "\\bcd\\b")

  expect_equal(
    ss_out$AICc$k[ss_out$AICc$Surface == "Null"],
    length(lme4::fixef(ss_out$MLPE.list[["Null"]]))
  )
})

test_that("MS_optim covers the covariate branch", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_covariate_smoke_inputs(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    prefix = "ms-optim-cov-"
  )

  ms_out <- ResistanceGA2::MS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    diagnostic_plots = FALSE
  )

  expect_s3_class(ms_out$AICc.tab, "data.frame")
  expect_true(all(c("Fixed.Effects", "AICc", "LL", "R2m") %in% names(ms_out$AICc.tab)))
  expect_true(nrow(ms_out$percent.contribution) >= 2L)
  expect_match(ms_out$AICc.tab$Fixed.Effects[[1]], "elev")
  expect_match(ms_out$AICc.tab$Fixed.Effects[[1]], "\\bcd\\b")
  expect_equal(
    ms_out$AICc.tab$k[[1]],
    sum(inputs$ga$parm.type$n.parm) +
      length(lme4::fixef(ms_out$MLPE.model)) - 1
  )
})

test_that("Windows parallel SS_optim completes a minimal workflow", {
  skip_if(.Platform$OS.type != "windows", "Windows-specific regression test")

  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_smoke_inputs(
    raster = terra::subset(resistance_surfaces, "continuous"),
    prefix = "ss-optim-parallel-",
    parallel = 2
  )

  ss_out <- ResistanceGA2::SS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    dist_mod = FALSE,
    null_mod = FALSE,
    diagnostic_plots = FALSE
  )

  expect_s3_class(ss_out, "resga_ss_optim")
  expect_true("continuous" %in% ss_out$AICc$Surface)
})

test_that("Windows parallel MS_optim completes the multisurface covariate workflow", {
  skip_if(.Platform$OS.type != "windows", "Windows-specific regression test")

  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_covariate_smoke_inputs(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    prefix = "ms-optim-parallel-",
    parallel = 2
  )

  ms_out <- ResistanceGA2::MS_optim(
    gdist.inputs = inputs$gdist,
    GA.inputs = inputs$ga,
    diagnostic_plots = FALSE
  )

  expect_s3_class(ms_out, "resga_ms_optim")
  expect_true(nrow(ms_out$AICc.tab) >= 1L)
})

test_that("all_comb aligns bootstrap model metadata when Null is included", {
  resistance_surfaces <- unwrap_raster(get_pkg_data("resistance_surfaces"))
  inputs <- make_smoke_inputs(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    prefix = "all-comb-source-"
  )

  ga_inputs <- ResistanceGA2::GA.prep(
    raster = terra::subset(resistance_surfaces, c("categorical", "continuous")),
    Results.dir = "all.comb",
    pop.size = 10,
    maxiter = 1,
    run = 1,
    seed = 1,
    parallel = FALSE,
    monitor = FALSE,
    quiet = TRUE
  )

  out_dir <- make_temp_dir("all-comb-results-")

  combo_out <- ResistanceGA2::all_comb(
    gdist.inputs = inputs$gdist,
    GA.inputs = ga_inputs,
    results.dir = out_dir,
    max.combination = 2,
    iters = 1,
    replicate = 1,
    dist_mod = TRUE,
    null_mod = TRUE
  )

  expect_s3_class(combo_out, "resga_all_comb")
  expect_true("Null" %in% combo_out$summary.table$Surface)
  expect_false("Null" %in% names(combo_out$all.cd))
  expect_setequal(names(combo_out$all.cd), combo_out$boot.results$surface)
  expect_true(all(names(combo_out$all.cd) %in% combo_out$all.k$surface))
  expect_output(print(summary(combo_out)), "Bootstrap support")
})
