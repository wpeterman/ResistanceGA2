find_julia_bindir <- function() {
  bindir <- Sys.getenv("JULIA_BINDIR", unset = "")
  if (nzchar(bindir) && dir.exists(bindir)) {
    return(normalizePath(bindir, winslash = "/", mustWork = TRUE))
  }

  candidates <- character()
  julia <- Sys.which("julia")
  if (nzchar(julia)) {
    candidates <- c(candidates, julia)
  }

  if (.Platform$OS.type == "windows") {
    install_roots <- c(
      file.path(Sys.getenv("LOCALAPPDATA", unset = ""), "Programs"),
      Sys.getenv("ProgramFiles", unset = "")
    )
    install_roots <- install_roots[dir.exists(install_roots)]
    julia_dirs <- unlist(lapply(install_roots, function(root) {
      dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
      dirs[grepl("^Julia-[0-9]", basename(dirs), ignore.case = TRUE)]
    }), use.names = FALSE)
    if (length(julia_dirs) > 0L) {
      versions <- suppressWarnings(numeric_version(
        sub("^Julia-", "", basename(julia_dirs), ignore.case = TRUE)
      ))
      julia_dirs <- julia_dirs[order(versions, decreasing = TRUE, na.last = TRUE)]
      candidates <- c(
        candidates,
        file.path(julia_dirs, "bin", "julia.exe")
      )
    }

    where_hits <- tryCatch(
      suppressWarnings(system2("where.exe", "julia", stdout = TRUE, stderr = FALSE)),
      error = function(e) character()
    )
    candidates <- c(candidates, where_hits)
  }

  candidates <- unique(candidates[nzchar(candidates)])
  candidates <- candidates[file.exists(candidates)]

  if (.Platform$OS.type == "windows") {
    non_alias <- candidates[!grepl("WindowsApps", candidates, ignore.case = TRUE)]
    if (length(non_alias) > 0) {
      candidates <- c(non_alias, setdiff(candidates, non_alias))
    }
  }

  if (length(candidates) == 0) {
    return("")
  }

  normalizePath(dirname(candidates[[1]]), winslash = "/", mustWork = TRUE)
}

skip_if_julia_unavailable <- function() {
  testthat::skip_if_not_installed("JuliaConnectoR")

  bindir <- find_julia_bindir()
  testthat::skip_if(bindir == "", "Julia executable not available.")

  Sys.setenv(JULIA_BINDIR = bindir)
  cs_ready <- tryCatch({
    JuliaConnectoR::juliaEval("using Circuitscape")
    TRUE
  }, error = function(e) FALSE)
  testthat::skip_if_not(cs_ready, "Circuitscape.jl is not available in Julia.")

  bindir
}

get_julia_pkg_data <- function(name) {
  data_env <- new.env(parent = emptyenv())
  utils::data(list = name, package = "ResistanceGA2", envir = data_env)
  get(name, envir = data_env)
}

unwrap_julia_raster <- function(x) {
  if (inherits(x, "PackedSpatRaster")) {
    terra::unwrap(x)
  } else {
    x
  }
}

make_julia_example <- function(n = 5) {
  sample_pops <- get_julia_pkg_data("sample_pops")
  dc_list <- get_julia_pkg_data("Dc_list")
  pts <- terra::vect(sample_pops[[1]][seq_len(n), ], type = "points")
  gd <- ResistanceGA2::lower(dc_list[[1]][seq_len(n), seq_len(n)])
  keep <- rep(c(1L, 0L), length.out = length(gd))
  covariates <- data.frame(elev = seq_along(gd) / 100)

  list(
    pts = pts,
    gd = gd,
    keep = keep,
    covariates = covariates,
    response_cov = gd + covariates$elev
  )
}

with_mocked_julia_ready <- function(code) {
  testthat::skip_if_not_installed("JuliaConnectoR")

  testthat::with_mocked_bindings(
    force(code),
    juliaEval = function(...) TRUE,
    .package = "JuliaConnectoR"
  )
}

test_that("Julia bindir helpers restore prior environment state", {
  original <- ResistanceGA2:::.rga_env_snapshot("JULIA_BINDIR")
  on.exit(
    ResistanceGA2:::.rga_restore_envvar("JULIA_BINDIR", original),
    add = TRUE
  )

  previous_bindir <- tempfile("rga2-julia-prev-")
  new_bindir <- tempfile("rga2-julia-new-")
  dir.create(previous_bindir)
  dir.create(new_bindir)
  on.exit(unlink(c(previous_bindir, new_bindir), recursive = TRUE, force = TRUE), add = TRUE)

  Sys.setenv(JULIA_BINDIR = previous_bindir)
  snapshot <- ResistanceGA2:::.rga_env_snapshot("JULIA_BINDIR")

  expect_identical(
    ResistanceGA2:::.rga_set_julia_bindir(new_bindir),
    normalizePath(new_bindir, winslash = "/", mustWork = TRUE)
  )
  expect_identical(
    Sys.getenv("JULIA_BINDIR"),
    normalizePath(new_bindir, winslash = "/", mustWork = TRUE)
  )

  ResistanceGA2:::.rga_restore_envvar("JULIA_BINDIR", snapshot)
  expect_identical(Sys.getenv("JULIA_BINDIR"), previous_bindir)

  Sys.unsetenv("JULIA_BINDIR")
  snapshot <- ResistanceGA2:::.rga_env_snapshot("JULIA_BINDIR")
  ResistanceGA2:::.rga_set_julia_bindir(new_bindir)
  ResistanceGA2:::.rga_restore_envvar("JULIA_BINDIR", snapshot)
  expect_identical(Sys.getenv("JULIA_BINDIR", unset = NA_character_), NA_character_)
})

test_that("Circuitscape loader caches repeated Julia imports by bindir", {
  testthat::skip_if_not_installed("JuliaConnectoR")

  original <- ResistanceGA2:::.rga_env_snapshot("JULIA_BINDIR")
  on.exit(
    ResistanceGA2:::.rga_restore_envvar("JULIA_BINDIR", original),
    add = TRUE
  )

  state <- get(".rga_julia_state", envir = asNamespace("ResistanceGA2"))
  old_key <- state$circuitscape_key
  on.exit(state$circuitscape_key <- old_key, add = TRUE)
  state$circuitscape_key <- NA_character_

  julia_bindir <- tempfile("rga2-julia-cache-")
  dir.create(julia_bindir)
  on.exit(unlink(julia_bindir, recursive = TRUE, force = TRUE), add = TRUE)
  ResistanceGA2:::.rga_set_julia_bindir(julia_bindir)

  calls <- 0L
  testthat::with_mocked_bindings(
    {
      ResistanceGA2:::.rga_ensure_circuitscape("testing cache")
      ResistanceGA2:::.rga_ensure_circuitscape("testing cache")
    },
    juliaEval = function(...) {
      calls <<- calls + 1L
      TRUE
    },
    .package = "JuliaConnectoR"
  )

  expect_equal(calls, 1L)
})

test_that("Run_CS.jl auto-creates EXPORT.dir and returns a current map", {
  bindir <- skip_if_julia_unavailable()
  sample_pops <- get_julia_pkg_data("sample_pops")
  dc_list <- get_julia_pkg_data("Dc_list")
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  pts <- terra::vect(sample_pops[[1]][1:5, ], type = "points")
  gd <- ResistanceGA2::lower(dc_list[[1]][1:5, 1:5])

  jl_inputs <- ResistanceGA2::jl.prep(
    n.Pops = 5,
    response = gd,
    CS_Point.File = pts,
    JULIA_HOME = bindir,
    run_test = FALSE,
    silent = TRUE
  )

  export_dir <- tempfile("rga2-jl-current-")
  on.exit(unlink(export_dir, recursive = TRUE, force = TRUE), add = TRUE)

  out <- suppressMessages(
    ResistanceGA2::Run_CS.jl(
      jl.inputs = jl_inputs,
      r = raster_orig[["cont_orig"]],
      CurrentMap = TRUE,
      output = "raster",
      EXPORT.dir = export_dir
    )
  )

  expect_true(dir.exists(export_dir))
  expect_true(inherits(out, "SpatRaster"))
  expect_equal(terra::nlyr(out), 1L)
  expect_identical(names(out), "cont_orig")
})

test_that("jl.prep handles pairs_to_include, covariates, and write.files", {
  bindir <- skip_if_julia_unavailable()
  example <- make_julia_example()

  write_dir <- tempfile("rga2-jl-write-")
  on.exit(unlink(write_dir, recursive = TRUE, force = TRUE), add = TRUE)

  jl_inputs <- suppressMessages(
    suppressWarnings(
      ResistanceGA2::jl.prep(
        n.Pops = 5,
        response = example$response_cov,
        CS_Point.File = example$pts,
        covariates = example$covariates,
        formula = response ~ elev,
        JULIA_HOME = bindir,
        pairs_to_include = example$keep,
        write.files = write_dir,
        run_test = FALSE,
        silent = TRUE
      )
    )
  )

  expect_true(dir.exists(write_dir))
  expect_true(file.exists(jl_inputs$CS_Point.File))
  expect_true(file.exists(jl_inputs$pairs_to_include))
  expect_identical(jl_inputs$keep, example$keep)
  expect_equal(nrow(jl_inputs$df), sum(example$keep))
  expect_equal(nrow(jl_inputs$covariates), sum(example$keep))
  expect_equal(ncol(jl_inputs$ZZ), sum(example$keep))
  expect_true(all(c("gd", "elev", "pop") %in% names(jl_inputs$df)))
  expect_named(attr(jl_inputs$df, "mlpe_pairs"), "pop")
  expect_match(paste(deparse(jl_inputs$formula), collapse = " "), "cd")
})

test_that("jl.prep keeps pairs_to_include files aligned for nb workflows", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             5, 0,
             6, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )
  keep <- c(1L, 0L, 1L, 1L, 0L, 1L)
  response <- seq_len(length(keep)) / 10

  jl_inputs <- suppressWarnings(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 4,
        response = response,
        CS_Point.File = pts,
        JULIA_HOME = tempdir(),
        pairs_to_include = keep,
        nb = 1.1,
        run_test = FALSE,
        silent = TRUE
      )
    )
  )

  include_pairs <- utils::read.table(jl_inputs$pairs_to_include, header = TRUE)

  expect_identical(jl_inputs$keep, keep)
  expect_equal(nrow(jl_inputs$ID), sum(keep))
  expect_equal(nrow(jl_inputs$df), sum(keep))
  expect_equal(ncol(jl_inputs$ZZ), sum(keep))
  expect_true(all(c("gd", "pop", "cor.grp") %in% names(jl_inputs$df)))
  expect_named(attr(jl_inputs$df, "mlpe_pairs"), c("pop", "cor.grp"))
  expect_named(include_pairs, c("mode", "include"))
  expect_equal(nrow(include_pairs), sum(keep))
  expect_match(paste(deparse(jl_inputs$formula), collapse = " "), "cor\\.grp")
})

test_that("jl.prep preserves expanded pop2ind metadata under keep filtering", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             6, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )
  pop2ind <- c(2L, 1L, 2L)
  response <- seq_len(choose(sum(pop2ind), 2L)) / 10
  keep <- c(1L, 0L, 1L, 1L, 0L, 1L, 1L, 0L)

  jl_inputs <- suppressWarnings(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 3,
        response = response,
        CS_Point.File = pts,
        JULIA_HOME = tempdir(),
        pop2ind = pop2ind,
        pairs_to_include = keep,
        nb = 1.1,
        run_test = FALSE,
        silent = TRUE
      )
    )
  )

  include_pairs <- utils::read.table(jl_inputs$pairs_to_include, header = TRUE)

  expect_equal(length(jl_inputs$response.all), 8L)
  expect_equal(length(jl_inputs$response), sum(keep))
  expect_equal(nrow(jl_inputs$ID.all), 8L)
  expect_equal(nrow(jl_inputs$ID), sum(keep))
  expect_equal(ncol(jl_inputs$ZZ), sum(keep))
  expect_true(all(c("gd", "pop", "grp", "cor.grp") %in% names(jl_inputs$df)))
  expect_named(attr(jl_inputs$df, "mlpe_pairs"), c("pop", "grp", "cor.grp"))
  expect_named(include_pairs, c("mode", "include"))
  expect_equal(nrow(include_pairs), sum(keep))
  expect_match(paste(deparse(jl_inputs$formula), collapse = " "), "grp")
  expect_match(paste(deparse(jl_inputs$formula), collapse = " "), "cor\\.grp")
})

test_that("jl.prep keeps shared pair metadata aligned for pop2ind filtering", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             6, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )
  pop2ind <- c(2L, 1L, 2L)
  response <- seq_len(choose(sum(pop2ind), 2L)) / 10
  keep <- c(1L, 0L, 1L, 1L, 0L, 1L, 1L, 0L)

  jl_inputs <- suppressWarnings(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 3,
        response = response,
        CS_Point.File = pts,
        JULIA_HOME = tempdir(),
        pop2ind = pop2ind,
        pairs_to_include = keep,
        nb = 1.1,
        run_test = FALSE,
        silent = TRUE
      )
    )
  )

  expected_pairs <- ResistanceGA2::mlpe_data(
    response = jl_inputs$response.all,
    pairs = jl_inputs$ID.all,
    keep = keep
  )

  expect_equal(jl_inputs$ID, expected_pairs[, names(jl_inputs$ID), drop = FALSE])
  expect_equal(jl_inputs$response, expected_pairs$response)
  expect_equal(jl_inputs$df$gd, expected_pairs$response)
})

test_that("jl.prep expands pop2ind covariates through shared pair metadata", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             6, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )
  pop2ind <- c(2L, 1L, 2L)
  response <- seq_len(choose(sum(pop2ind), 2L)) / 10
  keep <- c(1L, 0L, 1L, 1L, 0L, 1L, 1L, 0L)
  covariates <- data.frame(elev = c(10, 20, 30))

  jl_inputs <- suppressWarnings(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 3,
        response = response,
        CS_Point.File = pts,
        covariates = covariates,
        formula = response ~ elev,
        JULIA_HOME = tempdir(),
        pop2ind = pop2ind,
        pairs_to_include = keep,
        nb = 1.1,
        run_test = FALSE,
        silent = TRUE
      )
    )
  )

  expected_cov <- ResistanceGA2:::expand.mat(
    c(10, 20, 30),
    pop2ind
  )[keep == 1L]
  expected_pairs <- ResistanceGA2::mlpe_data(
    response = jl_inputs$response.all,
    elev = jl_inputs$covariates.all$elev,
    pairs = jl_inputs$ID.all,
    keep = keep
  )
  include_pairs <- utils::read.table(jl_inputs$pairs_to_include, header = TRUE)
  formula_text <- paste(deparse(jl_inputs$formula), collapse = " ")

  expect_equal(jl_inputs$covariates.all$elev, ResistanceGA2:::expand.mat(c(10, 20, 30), pop2ind))
  expect_equal(jl_inputs$covariates$elev, expected_cov)
  expect_equal(jl_inputs$df$elev, expected_pairs$elev)
  expect_equal(jl_inputs$ID, expected_pairs[, names(jl_inputs$ID), drop = FALSE])
  expect_named(attr(jl_inputs$df, "mlpe_pairs"), c("pop", "grp", "cor.grp"))
  expect_named(include_pairs, c("mode", "include"))
  expect_equal(nrow(include_pairs), sum(keep))
  expect_match(formula_text, "elev")
  expect_match(formula_text, "cd")
  expect_match(formula_text, "pop")
  expect_match(formula_text, "grp")
  expect_match(formula_text, "cor\\.grp")
})

test_that("jl.prep validates pop2ind response and covariate lengths before expansion", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             6, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )

  expect_error(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 3,
        response = seq_len(3),
        CS_Point.File = pts,
        JULIA_HOME = tempdir(),
        pop2ind = c(2L, 1L, 2L),
        run_test = FALSE
      )
    ),
    "'response' must have length 10",
    fixed = TRUE
  )

  expect_error(
    with_mocked_julia_ready(
      ResistanceGA2::jl.prep(
        n.Pops = 3,
        response = seq_len(10),
        CS_Point.File = pts,
        covariates = data.frame(elev = seq_len(10)),
        JULIA_HOME = tempdir(),
        pop2ind = c(2L, 1L, 2L),
        run_test = FALSE
      )
    ),
    "'covariates' must have 3 rows",
    fixed = TRUE
  )
})

test_that("Run_CS.jl returns a full matrix with excluded pairs marked -1", {
  bindir <- skip_if_julia_unavailable()
  example <- make_julia_example()
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  jl_inputs <- suppressWarnings(
    ResistanceGA2::jl.prep(
      n.Pops = 5,
      response = example$gd,
      CS_Point.File = example$pts,
      JULIA_HOME = bindir,
      pairs_to_include = example$keep,
      run_test = FALSE,
      silent = TRUE
    )
  )

  expect_warning(
    out <- ResistanceGA2::Run_CS.jl(
      jl.inputs = jl_inputs,
      r = raster_orig[["cont_orig"]],
      full.mat = TRUE
    ),
    "excluded pairs"
  )

  expect_equal(dim(out), c(5L, 5L))
  expect_true(any(out == -1, na.rm = TRUE))
  expect_true(all(diag(out) == 0))
})

test_that("Run_CS.ini writes INI overrides and returns full output", {
  bindir <- skip_if_julia_unavailable()
  example <- make_julia_example()
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  export_dir <- tempfile("rga2-jl-ini-")
  on.exit(unlink(export_dir, recursive = TRUE, force = TRUE), add = TRUE)

  out <- suppressMessages(
    suppressWarnings(
      ResistanceGA2::Run_CS.ini(
        r = raster_orig[["cont_orig"]],
        CS_Point.File = example$pts,
        JULIA_HOME = bindir,
        EXPORT.dir = export_dir,
        return = "all",
        quiet = TRUE,
        connect_four_neighbors_only = TRUE,
        write_cur_maps = TRUE,
        write_cum_cur_map_only = TRUE,
        log_level = "critical",
        screenprint_log = FALSE,
        rm.files = FALSE
      )
    )
  )

  expect_true(file.exists(out$ini_file))
  expect_false(is.null(out$result))
  expect_true(is.matrix(out$pairwise_matrix))
  expect_equal(dim(out$pairwise_matrix), c(5L, 5L))
  expect_true(inherits(out$current_map, "SpatRaster"))

  ini_lines <- readLines(out$ini_file, warn = FALSE)
  ini_text <- paste(ini_lines, collapse = "\n")
  expect_match(ini_text, "scenario = pairwise", fixed = TRUE)
  expect_match(ini_text, "connect_four_neighbors_only = True", fixed = TRUE)
  expect_match(ini_text, "write_cur_maps = True", fixed = TRUE)
  expect_match(ini_text, "write_cum_cur_map_only = True", fixed = TRUE)
})

test_that("Run_CS.ini supports advanced-mode raster files supplied as terra objects", {
  bindir <- skip_if_julia_unavailable()
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  habitat <- raster_orig[["cont_orig"]]
  source_r <- terra::rast(habitat)
  ground_r <- terra::rast(habitat)
  mask_r <- terra::rast(habitat)

  source_vals <- rep(0, terra::ncell(source_r))
  ground_vals <- rep(0, terra::ncell(ground_r))
  source_vals[5] <- 1
  ground_vals[terra::ncell(ground_r) - 4] <- 1
  terra::values(source_r) <- source_vals
  terra::values(ground_r) <- ground_vals
  terra::values(mask_r) <- 1

  export_dir <- tempfile("rga2-jl-advanced-")
  on.exit(unlink(export_dir, recursive = TRUE, force = TRUE), add = TRUE)

  out <- suppressMessages(
    suppressWarnings(
      ResistanceGA2::Run_CS.ini(
        r = habitat,
        JULIA_HOME = bindir,
        EXPORT.dir = export_dir,
        return = "all",
        quiet = TRUE,
        scenario = "advanced",
        source_file = source_r,
        ground_file = ground_r,
        ground_file_is_resistances = FALSE,
        mask_file = mask_r,
        write_cur_maps = TRUE,
        write_cum_cur_map_only = TRUE,
        rm.files = FALSE
      )
    )
  )

  expect_true(file.exists(out$ini_file))
  expect_false(is.null(out$result))
  expect_true(length(out$generated_files) > 0L)

  ini_lines <- readLines(out$ini_file, warn = FALSE)
  ini_text <- paste(ini_lines, collapse = "\n")
  expect_match(ini_text, "scenario = advanced", fixed = TRUE)
  expect_match(ini_text, "use_mask = True", fixed = TRUE)
  mask_line <- ini_lines[grepl("^mask_file = ", ini_lines)]
  source_line <- ini_lines[grepl("^source_file = ", ini_lines)]
  ground_line <- ini_lines[grepl("^ground_file = ", ini_lines)]
  expect_false(grepl("(Browse", mask_line, fixed = TRUE))
  expect_false(grepl("(Browse", source_line, fixed = TRUE))
  expect_false(grepl("(Browse", ground_line, fixed = TRUE))
})

test_that("SS_optim covers the Julia optimization branch", {
  bindir <- skip_if_julia_unavailable()
  example <- make_julia_example()
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  jl_inputs <- ResistanceGA2::jl.prep(
    n.Pops = 5,
    response = example$gd,
    CS_Point.File = example$pts,
    JULIA_HOME = bindir,
    run_test = FALSE,
    silent = TRUE
  )
  ga_inputs <- ResistanceGA2::GA.prep(
    raster = raster_orig[["cont_orig"]],
    Results.dir = tempfile(pattern = "ss-optim-jl-"),
    pop.size = 10,
    maxiter = 1,
    run = 1,
    seed = 1,
    monitor = FALSE,
    quiet = TRUE
  )

  ss_out <- suppressMessages(
    suppressWarnings(
      ResistanceGA2::SS_optim(
        jl.inputs = jl_inputs,
        GA.inputs = ga_inputs,
        dist_mod = FALSE,
        null_mod = FALSE,
        diagnostic_plots = FALSE
      )
    )
  )

  expect_s3_class(ss_out, "resga_ss_optim")
  expect_s3_class(ss_out$AICc, "data.frame")
  expect_true("cont_orig" %in% ss_out$AICc$Surface)
})

test_that("MS_optim covers the Julia multisurface branch", {
  bindir <- skip_if_julia_unavailable()
  example <- make_julia_example()
  raster_orig <- unwrap_julia_raster(get_julia_pkg_data("raster_orig"))

  jl_inputs <- ResistanceGA2::jl.prep(
    n.Pops = 5,
    response = example$gd,
    CS_Point.File = example$pts,
    JULIA_HOME = bindir,
    run_test = FALSE,
    silent = TRUE
  )
  ga_inputs <- ResistanceGA2::GA.prep(
    raster = raster_orig[[c("cat_orig", "cont_orig")]],
    Results.dir = tempfile(pattern = "ms-optim-jl-"),
    pop.size = 10,
    maxiter = 1,
    run = 1,
    seed = 1,
    monitor = FALSE,
    quiet = TRUE
  )

  ms_out <- suppressMessages(
    suppressWarnings(
      ResistanceGA2::MS_optim(
        jl.inputs = jl_inputs,
        GA.inputs = ga_inputs,
        diagnostic_plots = FALSE
      )
    )
  )

  expect_s3_class(ms_out, "resga_ms_optim")
  expect_s3_class(ms_out$AICc.tab, "data.frame")
  expect_true(all(c("AICc", "LL", "R2m") %in% names(ms_out$AICc.tab)))
  expect_true(nrow(ms_out$percent.contribution) >= 2L)
})
