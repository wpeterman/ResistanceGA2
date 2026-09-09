#' Diagnose an MLPE resistance-distance model
#'
#' Fits a mixed-effects model with pairwise effects (MLPE) to an optimized
#' resistance-distance predictor and saves a four-panel diagnostic figure.
#'
#' @param resistance.mat A square resistance-distance matrix, a
#'   lower-triangle distance vector, a \code{dist} object, or the path to a
#'   Circuitscape resistance-output table.
#' @param genetic.dist Numeric vector of pairwise genetic distances in the same
#'   lower-triangle order as \code{resistance.mat}. This is commonly
#'   \code{gdist.inputs$response} or \code{jl.inputs$response}.
#' @param XLAB Character string used for the resistance-distance axis label.
#' @param YLAB Character string used for the response axis label.
#' @param plot.dir Directory in which to write the TIFF figure. The directory is
#'   created when necessary.
#' @param type Surface type, either \code{"continuous"} or
#'   \code{"categorical"}. The value is retained in the returned object and for
#'   compatibility with optimization workflows. Effective resistance is
#'   continuous for either surface type, so both use the same diagnostic panels.
#' @param name Output-file stem. A stem is derived from a Circuitscape file name
#'   when possible; otherwise \code{name} is required.
#' @param ID Optional pair-identifier data frame from [gdist.prep()] or
#'   [jl.prep()]. When omitted, identifiers are constructed from the inferred
#'   population count.
#' @param ZZ Optional sparse MLPE design matrix from [gdist.prep()] or
#'   [jl.prep()]. This argument is retained for compatibility with legacy
#'   workflows. Current pair-identifier metadata is used when available.
#'
#' @return Invisibly returns a list with the fitted \code{model}, the model
#'   \code{data}, normalized output \code{file} path, and surface \code{type}.
#'   The saved TIFF contains observed response against resistance distance,
#'   residuals against marginal fitted values, a residual histogram, and a
#'   residual normal quantile plot.
#'
#' @details The response panel includes an ordinary least-squares line as a
#'   visual trend guide only. Inference should come from the fitted MLPE model,
#'   which accounts for the nonindependence of pairwise observations. Strong
#'   curvature, changing residual spread, or marked departures in the quantile
#'   plot indicate that the fitted mean or variance structure may be inadequate.
#'   These plots assess in-sample fit and do not demonstrate transferability to
#'   new populations or landscapes.
#'
#' @export
#' @author Bill Peterman <Peterman.73@@osu.edu>
#' @seealso [plot.resga_ss_optim()], [plot.resga_ms_optim()], [MLPE.lmm()]
#' @examples
#' \dontrun{
#' set.seed(4)
#' xy <- matrix(stats::runif(12), ncol = 2)
#' genetic <- lower(as.matrix(stats::dist(xy)))
#' resistance <- lower(as.matrix(stats::dist(cbind(xy[, 1], xy[, 2]^2))))
#'
#' diagnostics <- Diagnostic.Plots(
#'   resistance.mat = resistance,
#'   genetic.dist = genetic,
#'   plot.dir = tempdir(),
#'   type = "continuous",
#'   name = "example"
#' )
#' diagnostics$model
#' }
Diagnostic.Plots <- function(resistance.mat,
                             genetic.dist,
                             XLAB = "Estimated resistance",
                             YLAB = "Genetic distance",
                             plot.dir,
                             type = c("categorical", "continuous"),
                             name = NULL,
                             ID = NULL,
                             ZZ = NULL) {
  type <- match.arg(type)

  if (missing(plot.dir) || length(plot.dir) != 1L || is.na(plot.dir) ||
      !nzchar(plot.dir)) {
    stop("'plot.dir' must be a single, nonempty directory path.", call. = FALSE)
  }
  if (!dir.exists(plot.dir)) {
    dir.create(plot.dir, recursive = TRUE)
  }
  if (!dir.exists(plot.dir)) {
    stop("Could not create 'plot.dir': ", plot.dir, call. = FALSE)
  }

  from_file <- is.character(resistance.mat) && length(resistance.mat) == 1L
  if (from_file) {
    if (!file.exists(resistance.mat)) {
      stop("Resistance-distance file does not exist: ", resistance.mat,
           call. = FALSE)
    }
    raw <- utils::read.table(resistance.mat, check.names = FALSE)
    if (nrow(raw) < 2L || ncol(raw) < 2L) {
      stop("The resistance-distance file does not contain a square matrix.",
           call. = FALSE)
    }
    resistance_matrix <- as.matrix(raw[-1, -1, drop = FALSE])
    storage.mode(resistance_matrix) <- "double"
    if (nrow(resistance_matrix) != ncol(resistance_matrix)) {
      stop("The resistance-distance file does not contain a square matrix.",
           call. = FALSE)
    }
    n_pop <- nrow(resistance_matrix)
    resistance <- lower(resistance_matrix)
    if (is.null(name)) {
      name <- sub("_resistances\\.out$", "", basename(resistance.mat),
                  ignore.case = TRUE)
      name <- tools::file_path_sans_ext(name)
    }
  } else if (inherits(resistance.mat, "dist")) {
    n_pop <- attr(resistance.mat, "Size")
    resistance <- as.numeric(resistance.mat)
  } else if (is.matrix(resistance.mat) || is.data.frame(resistance.mat)) {
    resistance_matrix <- as.matrix(resistance.mat)
    if (!is.numeric(resistance_matrix) ||
        nrow(resistance_matrix) != ncol(resistance_matrix)) {
      stop("A matrix input must be numeric and square.", call. = FALSE)
    }
    n_pop <- nrow(resistance_matrix)
    resistance <- lower(resistance_matrix)
  } else if (is.numeric(resistance.mat) && length(resistance.mat) > 1L) {
    resistance <- as.numeric(resistance.mat)
    n_pop <- (1 + sqrt(1 + 8 * length(resistance))) / 2
    if (!isTRUE(all.equal(n_pop, round(n_pop)))) {
      stop("The resistance vector length does not represent a matrix lower triangle.",
           call. = FALSE)
    }
    n_pop <- as.integer(round(n_pop))
  } else {
    stop(
      "'resistance.mat' must be a distance vector, square matrix, 'dist' object, ",
      "or file path.",
      call. = FALSE
    )
  }

  if (is.null(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    stop("'name' is required unless it can be derived from a file path.",
         call. = FALSE)
  }

  genetic.dist <- as.numeric(genetic.dist)
  expected_pairs <- n_pop * (n_pop - 1) / 2
  if (length(resistance) != expected_pairs ||
      length(genetic.dist) != expected_pairs) {
    stop(
      "Resistance and genetic distances must each contain ", expected_pairs,
      " lower-triangle values for ", n_pop, " populations.",
      call. = FALSE
    )
  }

  if (is.null(ID)) {
    ID <- To.From.ID(n_pop)
  }
  if (!is.data.frame(ID) || nrow(ID) != expected_pairs) {
    stop("'ID' must contain one row for every pairwise observation.",
         call. = FALSE)
  }

  keep <- resistance != -1 & genetic.dist != -1 &
    is.finite(resistance) & is.finite(genetic.dist)
  if (sum(keep) < 3L) {
    stop("At least three finite pairwise observations are required.",
         call. = FALSE)
  }
  resistance <- resistance[keep]
  genetic.dist <- genetic.dist[keep]
  ID <- droplevels(ID[keep, , drop = FALSE])

  scaled_resistance <- scale(resistance, center = TRUE, scale = TRUE)
  if (any(!is.finite(scaled_resistance))) {
    stop("Resistance distances must have nonzero finite variance.",
         call. = FALSE)
  }

  dat <- data.frame(
    pop1 = ID$pop1,
    pop2 = ID$pop2,
    cd = as.numeric(scaled_resistance),
    gd = genetic.dist
  )
  dat <- .mlpe_attach_workflow_pairs(dat, ID)
  formula <- .mlpe_formula_from_data(
    data = dat,
    response = "gd",
    predictor = "cd",
    fallback = gd ~ cd + (1 | pop1)
  )
  model <- .rga_fit_mlpe(
    formula = formula,
    data = dat,
    REML = TRUE,
    ZZ = ZZ
  )

  output_file <- normalizePath(
    file.path(plot.dir, paste0(name, "_DiagnosticPlots.tif")),
    winslash = "/",
    mustWork = FALSE
  )
  grDevices::tiff(
    filename = output_file,
    width = 279,
    height = 215,
    units = "mm",
    compression = "lzw",
    bg = "white",
    res = 300
  )
  plot_device <- grDevices::dev.cur()
  on.exit({
    if (plot_device %in% grDevices::dev.list()) {
      grDevices::dev.off(plot_device)
    }
  }, add = TRUE)

  graphics::par(
    mfrow = c(2, 2),
    oma = c(0, 0, 0, 0),
    mar = c(4, 4, 2, 1) + 0.1
  )
  graphics::plot(
    resistance,
    genetic.dist,
    xlab = XLAB,
    ylab = YLAB,
    main = "Response relationship",
    pch = 16,
    col = grDevices::adjustcolor("steelblue4", alpha.f = 0.55)
  )
  graphics::abline(stats::lm(genetic.dist ~ resistance),
                   lty = 2, col = "gray40")

  marginal_fitted <- stats::predict(model, re.form = NA)
  model_residuals <- stats::residuals(model)
  graphics::plot(
    marginal_fitted,
    model_residuals,
    xlab = "Marginal fitted response",
    ylab = "Residuals",
    main = "Residual pattern",
    pch = 16,
    col = grDevices::adjustcolor("steelblue4", alpha.f = 0.55)
  )
  graphics::abline(h = 0, lty = 2, col = "gray40")
  graphics::hist(model_residuals, xlab = "Residuals", main = "Residual distribution")
  stats::qqnorm(model_residuals, main = "Residual normal quantiles")
  stats::qqline(model_residuals, col = "gray40")
  grDevices::dev.off(plot_device)

  invisible(list(
    model = model,
    data = dat,
    file = output_file,
    type = type
  ))
}
