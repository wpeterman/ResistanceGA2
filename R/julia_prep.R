#' Prepare inputs for running Circuitscape via Julia
#'
#' Creates all inputs required by the optimization functions when using
#' Circuitscape run through Julia (via \pkg{JuliaConnectoR}).
#'
#' @param n.Pops The number of populations being assessed.
#' @param response Vector of pairwise genetic distances (lower half of pairwise
#'   matrix). If using \code{pairs_to_include}, provide the full lower-half
#'   vector; it will be trimmed automatically.
#' @param CS_Point.File A \code{\link[terra]{SpatVector}} of sample point
#'   locations.
#' @param covariates Data frame of additional covariates for the MLPE model.
#' @param formula R formula for the fixed effects of the MLPE model (e.g.,
#'   \code{response ~ covariate}). The \code{response} term uses the values in
#'   \code{response}; covariate names must match \code{covariates} columns.
#' @param JULIA_HOME Path to the Julia \code{bin} directory. If \code{NULL},
#'   \code{JULIA_BINDIR} must already identify that directory.
#' @param Neighbor.Connect Connectivity scheme for Circuitscape: 4 or 8
#'   (Default = 8).
#' @param pairs_to_include Integer vector of 1 (keep) or 0 (drop) for each
#'   pairwise observation. Use \code{\link{graph_to_keep}} to derive this from
#'   a pruned population graph, adjacency matrix, or edge list. Default =
#'   \code{NULL} (use all pairs).
#' @param pop2ind Integer vector giving the number of sampled individuals per
#'   population. Default = \code{NULL}.
#' @param nb Maximum distance (in coordinate units) for treating locations as
#'   the same neighborhood. Default = \code{NULL}.
#' @param parallel Logical. Run Circuitscape in parallel? Default = \code{FALSE}.
#' @param cores Number of cores for parallel processing (only used when
#'   \code{parallel = TRUE}).
#' @param cholmod Logical. Use the CHOLMOD direct solver? Default = \code{TRUE}.
#'   Cannot be used with single precision (\code{precision = TRUE}).
#' @param precision Logical. Use experimental single-precision mode?
#'   Default = \code{FALSE}.
#' @param run_test Logical. Test the Julia/Circuitscape connection before
#'   continuing? Default = \code{TRUE}.
#' @param write.files Directory path. If provided, the \code{.ini} and
#'   \code{.asc} files used in each Circuitscape run are saved there. If the
#'   directory does not exist, it will be created automatically.
#' @param write.criteria Minimum run time (seconds) threshold for writing files
#'   when \code{write.files} is set. If \code{NULL}, all runs are written.
#' @param silent Logical. Suppress Circuitscape progress output?
#'   Default = \code{TRUE}.
#' @param scratch Scratch directory for temporary files when the default
#'   \code{tempdir()} is not writable.
#' @param rm.files Logical. Remove temporary files after each Julia run?
#'   Default = \code{TRUE}.
#'
#' @return A named list used as \code{jl.inputs}. It contains retained and full
#'   pair identifiers (\code{ID} and \code{ID.all}), MLPE design matrices,
#'   response and covariate data, fitted-model formula, sample points,
#'   connectivity and solver settings, Julia location, file controls, pair
#'   inclusion metadata, and population-to-individual mapping. The object can be
#'   passed directly to [Run_CS.jl()], [SS_optim()], or [MS_optim()].
#'
#' @details
#' Julia and Circuitscape.jl must be installed in the selected Julia
#' environment (see \url{https://github.com/Circuitscape/Circuitscape.jl}).
#'
#' Set \code{JULIA_HOME} to the \code{bin/} subdirectory of your Julia
#' installation (e.g., \code{"/usr/local/julia/bin"}).
#'
#' The CHOLMOD solver (\code{cholmod = TRUE}) uses a direct Cholesky
#' decomposition that can be much faster than the default algebraic multigrid
#' solver for moderate problem sizes, but may consume large amounts of memory
#' for very large problems. It cannot be used with single precision.
#'
#' Point locations are supplied as a \code{SpatVector} and written to a
#' temporary Circuitscape point file internally.
#'
#' The requested Circuitscape parallel settings are stored in the returned
#' object. They control Circuitscape execution and are separate from GA fitness
#' parallelism in [GA.prep()] and bootstrap parallelism in [Resist.boot()].
#'
#' @seealso [Run_CS.jl()], [Run_CS.ini()], [GA.prep()]
#'
#' @export
#' @author Bill Peterman <Peterman.73@@osu.edu>
#'
#' @examples
#' \dontrun{
#' pts <- terra::vect(sample_pops[[1]], type = "points")
#'
#' jl.inputs <- jl.prep(
#'   n.Pops = nrow(sample_pops[[1]]),
#'   response = lower(Dc_list[[1]]),
#'   CS_Point.File = pts,
#'   JULIA_HOME = Sys.getenv("JULIA_BINDIR"),
#'   run_test = FALSE
#' )
#' }
jl.prep <- function(n.Pops,
                    response         = NULL,
                    CS_Point.File,
                    covariates       = NULL,
                    formula          = NULL,
                    JULIA_HOME       = NULL,
                    Neighbor.Connect = 8,
                    pairs_to_include = NULL,
                    pop2ind          = NULL,
                    nb               = NULL,
                    parallel         = FALSE,
                    cores            = NULL,
                    cholmod          = TRUE,
                    precision        = FALSE,
                    run_test         = TRUE,
                    write.files      = NULL,
                    write.criteria   = NULL,
                    silent           = TRUE,
                    scratch          = NULL,
                    rm.files         = TRUE) {

  # Input validation ----------------------------------------------------------

  if (!is.null(covariates) && !is.data.frame(covariates)) {
    stop("'covariates' must be a data frame.")
  }
  if (!is.null(response)) {
    .jl_validate_workflow_lengths(response = response,
                                  covariates = covariates,
                                  n.Pops = n.Pops,
                                  pop2ind = pop2ind)
  }
  cs_points <- .validate_spatvector_points(CS_Point.File, arg = "CS_Point.File")

  if (!is.null(write.files)) {
    write.files <- paste0(
      sub("[/\\\\]+$", "", normalizePath(write.files, winslash = "/", mustWork = FALSE)),
      "/"
    )
    if (!dir.exists(write.files)) {
      dir.create(write.files, recursive = TRUE, showWarnings = FALSE)
      if (!dir.exists(write.files)) {
        stop("Failed to create 'write.files' directory: ", write.files)
      }
      message("Created 'write.files' directory: ", write.files)
    }
  }

  # Julia setup ---------------------------------------------------------------
  old_julia_bindir <- .rga_env_snapshot("JULIA_BINDIR")
  on.exit(.rga_restore_envvar("JULIA_BINDIR", old_julia_bindir), add = TRUE)

  if (!is.null(JULIA_HOME)) {
    JULIA_HOME <- .rga_set_julia_bindir(JULIA_HOME)
  } else {
    JULIA_HOME <- Sys.getenv("JULIA_BINDIR", unset = NA_character_)
    if (is.na(JULIA_HOME) || !nzchar(JULIA_HOME)) {
      stop(
        "`JULIA_HOME` was not supplied and `JULIA_BINDIR` is not set.\n",
        "Supply the path to the Julia `bin` directory with `JULIA_HOME`, ",
        "or configure JuliaConnectoR before calling `jl.prep()`.",
        call. = FALSE
      )
    }
  }
  JULIA_HOME <- normalizePath(JULIA_HOME, winslash = "/", mustWork = TRUE)

  # Check Circuitscape.jl is installed
  .rga_ensure_circuitscape("checking `jl.prep()` inputs")

  # Solver and precision ------------------------------------------------------
  if (isTRUE(precision)) {
    precision <- "single"
  } else {
    precision <- "None"
  }

  if (isTRUE(cholmod) && precision == "single") {
    stop(
      "CHOLMOD solver requires double precision. ",
      "Set either `cholmod = FALSE` or `precision = FALSE`."
    )
  }

  solver <- if (isTRUE(cholmod)) "cholmod" else NULL

  # Determine temp directory --------------------------------------------------
  if (Sys.info()[["sysname"]] == "Windows") {
    td <- paste0(normalizePath(tempdir(), winslash = "/"), "/")
  } else {
    td <- paste0(normalizePath(tempdir()), "/")
  }
  if (!is.null(scratch)) {
    td <- paste0(normalizePath(scratch), "/")
  }

  # Parse CS_Point.File -------------------------------------------------------
  cs_coords <- .point_coords(cs_points, arg = "CS_Point.File")
  if (n.Pops != nrow(cs_coords)) {
    stop("'n.Pops' (", n.Pops, ") does not equal the number of sample locations (",
         nrow(cs_coords), ").")
  }
  site      <- seq_len(nrow(cs_points))
  cs.txt    <- data.frame(site, cs_coords)
  write.table(cs.txt,
              file      = paste0(td, "sample_pts.txt"),
              col.names = FALSE,
              row.names = FALSE)
  CS_Point.File <- paste0(td, "sample_pts.txt")

  # Test run ------------------------------------------------------------------
  if (isTRUE(run_test)) {
    message("Testing Circuitscape via Julia...")

    test_pts <- ResistanceGA2::samples[1:5, ]
    write.table(test_pts,
                file      = paste0(td, "samples.txt"),
                quote     = FALSE,
                sep       = "\t",
                row.names = FALSE,
                col.names = FALSE)

    temp.ini  <- tempfile(pattern = "", tmpdir = td, fileext = ".ini")
    tmp.name  <- sub("\\.ini$", "", basename(temp.ini))

    test_surface <- ResistanceGA2::resistance_surfaces
    if (inherits(test_surface, "PackedSpatRaster")) {
      test_surface <- terra::unwrap(test_surface)
    }

    terra::writeRaster(
      x         = terra::subset(test_surface, "continuous"),
      filename  = paste0(td, tmp.name, ".asc"),
      overwrite = TRUE
    )

    write.CS_4.0(
      BATCH          = temp.ini,
      OUT            = paste0("output_file = ", td, tmp.name, ".out"),
      HABITAT        = paste0("habitat_file = ", td, tmp.name, ".asc"),
      LOCATION.FILE  = paste0("point_file = ", td, "samples.txt"),
      PARALLELIZE    = FALSE,
      CORES          = NULL,
      solver         = "cholmod",
      precision      = "None",
      silent         = silent
    )

    wd  <- getwd()
    invisible(capture.output(
      out <- JuliaConnectoR::juliaCall("compute", normalizePath(temp.ini))[-1, -1],
      type = "message"
    ))
    if (getwd() != wd) setwd(wd)

    if (nrow(out) == 5L) {
      message("Test passed.")
    } else {
      stop("Circuitscape Julia test failed.")
    }

    if (isTRUE(rm.files)) {
      del <- list.files(td, pattern = tmp.name, full.names = TRUE)
      invisible(sapply(del, unlink, force = TRUE))
    }
  }

  # ID / ZZ matrices ----------------------------------------------------------
  if (!is.null(nb)) {
    ID <- To.From.ID(sampled_pops = n.Pops,
                     pop_n        = pop2ind,
                     spLoc        = cs_points,
                     nb           = nb)
  } else {
    ID <- To.From.ID(sampled_pops = n.Pops,
                     pop_n        = pop2ind,
                     spLoc        = NULL,
                     nb           = nb)
  }

  suppressWarnings(ZZ <- ZZ.mat(ID))

  # Pairs to include ----------------------------------------------------------
  pairs_to_include.file <- NULL
  keep <- if (is.null(pairs_to_include)) {
    rep(1L, nrow(ID))
  } else {
    as.integer(.mlpe_normalize_keep(pairs_to_include,
                                    n = nrow(ID),
                                    arg = "pairs_to_include"))
  }

  response.all   <- response
  covariates.all <- covariates

  if (!is.null(response.all)) {
    response.all <- .jl_prepare_workflow_response(response.all, pop2ind = pop2ind)
    covariates.all <- .jl_prepare_workflow_covariates(covariates.all,
                                                      n.Pops = n.Pops,
                                                      pop2ind = pop2ind)
  }

  pair_data <- .jl_workflow_pair_data(response = response.all,
                                      covariates = covariates.all,
                                      ID = ID,
                                      keep = keep)
  ID.keep         <- .jl_workflow_kept_id(ID = ID,
                                          keep = keep,
                                          pair_data = pair_data)
  ZZ.keep         <- .jl_subset_workflow_ZZ(ZZ, keep = keep)
  response.keep   <- .jl_workflow_kept_response(pair_data = pair_data)
  covariates.keep <- .jl_workflow_kept_covariates(covariates = covariates.all,
                                                  keep = keep,
                                                  pair_data = pair_data)
  df              <- .jl_build_workflow_df(pair_data = pair_data,
                                           ID = ID.keep)
  fmla            <- .jl_workflow_formula(formula = formula,
                                          data = df,
                                          ID = ID.keep)

  if (!is.null(pairs_to_include)) {
    keep.id <- .jl_pairs_to_include_df(ID.keep)
    write.table(keep.id,
                file      = paste0(td, "include_pairs.txt"),
                col.names = TRUE,
                row.names = FALSE,
                quote     = FALSE)
    pairs_to_include.file <- paste0(td, "include_pairs.txt")
  }

  # Check slope ---------------------------------------------------------------
  if (!is.null(df) && !is.null(cs_coords)) {
    slope.df <- data.frame(
      gd = df$gd,
      cd = .jl_site_distance_vector(cs_coords,
                                    pop2ind = pop2ind,
                                    keep = keep)
    )
    m <- lm(gd ~ cd, data = slope.df)
    if (coef(m)[2] < 0) {
      warning(
        "Genetic distance decreases with Euclidean distance. ",
        "This is likely to result in a failed optimization.\n",
        "Consider subtracting your values from 1 to reverse the relationship."
      )
    }
  }

  # Return --------------------------------------------------------------------
  list(
    ID                    = ID.keep,
    ZZ                    = ZZ.keep,
    df                    = df,
    response              = response.keep,
    covariates            = covariates.keep,
    formula               = fmla,
    CS_Point.File         = CS_Point.File,
    Neighbor.Connect      = Neighbor.Connect,
    n.Pops                = n.Pops,
    pairs_to_include      = pairs_to_include.file,
    pop2ind               = pop2ind,
    nb                    = nb,
    parallel              = parallel,
    cores                 = cores,
    solver                = solver,
    precision             = precision,
    JULIA_HOME            = JULIA_HOME,
    write.files           = write.files,
    write.criteria        = write.criteria,
    silent                = silent,
    scratch               = scratch,
    keep                  = keep,
    response.all          = response.all,
    ID.all                = ID,
    ZZ.all                = ZZ,
    covariates.all        = covariates.all,
    rm.files              = rm.files,
    opt.input             = "jl"
  )
}


.jl_validate_workflow_lengths <- function(response,
                                          covariates = NULL,
                                          n.Pops,
                                          pop2ind = NULL) {
  response_n <- if (is.null(pop2ind)) {
    choose(n.Pops, 2L)
  } else {
    choose(sum(pop2ind), 2L)
  }

  if (length(response) != response_n) {
    stop("'response' must have length ", response_n, ".")
  }

  if (is.null(covariates)) {
    return(invisible(TRUE))
  }

  covariate_n <- choose(n.Pops, 2L)
  if (nrow(covariates) != covariate_n) {
    stop("'covariates' must have ", covariate_n, " rows.")
  }

  invisible(TRUE)
}


.jl_prepare_workflow_response <- function(response, pop2ind = NULL) {
  if (is.null(response) || is.null(pop2ind)) {
    return(response)
  }

  response[expand.keep(pop2ind) == 1]
}


.jl_prepare_workflow_covariates <- function(covariates,
                                            n.Pops,
                                            pop2ind = NULL) {
  if (is.null(covariates) || is.null(pop2ind)) {
    return(covariates)
  }

  gd.mat <- matrix(0, n.Pops, n.Pops)
  cov.list <- lapply(seq_len(ncol(covariates)), function(i) {
    mat <- gd.mat
    mat[lower.tri(mat)] <- covariates[, i]
    expand.mat(mat, pop2ind)
  })

  names(cov.list) <- names(covariates)
  as.data.frame(cov.list, stringsAsFactors = FALSE)
}


.jl_subset_workflow_covariates <- function(covariates, keep) {
  if (is.null(covariates)) {
    return(NULL)
  }

  out <- covariates[keep == 1L, , drop = FALSE]
  rownames(out) <- NULL
  out
}


.jl_workflow_pair_data <- function(response,
                                   covariates,
                                   ID,
                                   keep) {
  if (is.null(response)) {
    return(NULL)
  }

  args <- c(list(response = response,
                 pairs = ID,
                 keep = keep),
            if (is.null(covariates)) list() else as.list(covariates))
  do.call(mlpe_data, args)
}


.jl_workflow_kept_id <- function(ID,
                                 keep,
                                 pair_data = NULL) {
  if (!is.null(pair_data)) {
    return(pair_data[, names(ID), drop = FALSE])
  }

  ID[keep == 1L, , drop = FALSE]
}


.jl_workflow_kept_response <- function(pair_data = NULL) {
  if (is.null(pair_data)) {
    return(NULL)
  }

  pair_data$response
}


.jl_workflow_kept_covariates <- function(covariates,
                                         keep,
                                         pair_data = NULL) {
  if (is.null(covariates)) {
    return(NULL)
  }

  if (is.null(pair_data)) {
    return(.jl_subset_workflow_covariates(covariates, keep = keep))
  }

  pair_data[, names(covariates), drop = FALSE]
}


.jl_legacy_workflow_terms <- function(ID) {
  out <- list()

  if (all(c("pop1.ind", "pop2.ind", "pop1.pop", "pop2.pop", "pop") %in% names(ID))) {
    out$pop <- ID$pop
    out$grp <- ID$pop1.pop

    if ("cor.grp" %in% names(ID)) {
      out$cor.grp <- ID$cor.grp
    }

    return(out)
  }

  if (all(c("pop1", "pop2") %in% names(ID))) {
    out$pop <- ID$pop1

    if ("cor.grp" %in% names(ID)) {
      out$cor.grp <- ID$cor.grp
    }
  }

  out
}


.jl_build_workflow_df <- function(pair_data,
                                  ID) {
  if (is.null(pair_data)) {
    return(NULL)
  }

  covariate_names <- setdiff(names(pair_data), c(names(ID), "response"))
  df <- data.frame(gd = pair_data$response, stringsAsFactors = FALSE)

  if (length(covariate_names) > 0L) {
    df <- cbind(df, pair_data[, covariate_names, drop = FALSE])
  }

  legacy_terms <- .jl_legacy_workflow_terms(ID)
  for (nm in names(legacy_terms)) {
    df[[nm]] <- legacy_terms[[nm]]
  }

  .mlpe_attach_workflow_pairs(df, ID)
}


.jl_workflow_formula <- function(formula = NULL,
                                 data = NULL,
                                 ID = NULL) {
  pair_data <- data
  if (is.null(pair_data)) {
    pair_data <- .mlpe_attach_workflow_pairs(
      data.frame(.jl_row = seq_len(nrow(ID))),
      ID
    )
  }
  pair_terms <- attr(pair_data, "mlpe_pairs", exact = TRUE)

  if (is.null(formula)) {
    return(
      .mlpe_formula_from_data(pair_data,
                              response = "gd",
                              predictor = "cd",
                              fallback = gd ~ cd + (1 | pop))
    )
  }

  rhs <- c(".", "cd")
  if (is.list(pair_terms) && length(pair_terms) > 0L) {
    rhs <- c(rhs, sprintf("(1 | %s)", names(pair_terms)))
  }

  update(formula, as.formula(paste("gd ~", paste(rhs, collapse = " + "))))
}


.jl_subset_workflow_ZZ <- function(ZZ, keep) {
  if (all(keep == 1L)) {
    return(ZZ)
  }

  ZZ.keep <- ZZ[, keep == 1L, drop = FALSE]
  keep_rows <- Matrix::rowSums(ZZ.keep != 0) > 0
  Matrix::drop0(ZZ.keep[keep_rows, , drop = FALSE])
}


.jl_pairs_to_include_df <- function(ID) {
  if (all(c("pop1.ind", "pop2.ind") %in% names(ID))) {
    keep.id <- ID[, c("pop1.ind", "pop2.ind"), drop = FALSE]
  } else {
    keep.id <- ID[, c("pop1", "pop2"), drop = FALSE]
  }

  names(keep.id) <- c("mode", "include")
  keep.id
}


.jl_site_distance_vector <- function(cs_coords,
                                     pop2ind = NULL,
                                     keep) {
  cd.mat <- as.matrix(stats::dist(cs_coords))
  cd <- if (is.null(pop2ind)) lower(cd.mat) else expand.mat(cd.mat, pop2ind)
  cd[keep == 1L]
}

# Null-coalescing operator (unexported helper)
`%||%` <- function(a, b) if (!is.null(a)) a else b
