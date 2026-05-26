#' Recommend Commute-Distance Settings
#'
#' Recommend \code{gdistance} commute-distance settings for optimization
#' workflows based on raster size, number of populations, and whether a
#' selected-pair workflow is being used.
#'
#' @param raster A \code{\link[terra]{SpatRaster}} used for commute-distance
#'   calculations.
#' @param n.Pops Integer number of populations or sample locations.
#' @param keep Optional 1/0 or logical keep vector from a
#'   \code{\link[ResistanceGA2]{gdist.prep}} selected-pair workflow.
#' @param pairs_to_include Optional 1/0 or logical keep vector from a
#'   \code{\link[ResistanceGA2]{jl.prep}} selected-pair workflow. Supply either
#'   \code{keep} or \code{pairs_to_include}, not both.
#'
#' @return A named list containing the recommended
#'   \code{commute.approx}/\code{approx.factor} settings, the inferred benchmark
#'   workload band, and a short rationale.
#'
#' @details
#' This helper is intentionally lightweight: it does not change package
#' defaults, and it does not run any benchmarks itself. Instead, it maps a new
#' workflow onto the benchmark regimes already represented under
#' \code{inst/benchmarks/}:
#'
#' \itemize{
#'   \item \code{benchmark_gdistance_vs_julia.R} compares exact
#'   \code{gdistance::commuteDistance()} runs with Julia/Circuitscape on
#'   50, 100, and 250 cell-edge rasters using 20 populations.
#'   \item \code{benchmark_gdistance_approx.R} compares aggregate
#'   approximations on a 1000 cell-edge raster using 100 populations and
#'   aggregation factors 2 and 4.
#' }
#'
#' The recommendation path is:
#'
#' \enumerate{
#'   \item Workflows at or below the 250 x 250 / 20-population benchmark are
#'   treated as \code{"small"} and keep exact \code{gdistance} settings
#'   (\code{commute.approx = "none"}).
#'   \item Workflows between the exact and large aggregate benchmark regimes are
#'   treated as \code{"intermediate"} and use
#'   \code{commute.approx = "aggregate"} with \code{approx.factor = 2}.
#'   \item Workflows at or above the 1000 x 1000 / 100-population benchmark are
#'   treated as \code{"large"} and use \code{approx.factor = 4}.
#'   \item Selected-pair workflows shift the recommendation one band toward more
#'   exact settings because the package already reduces commute work when only a
#'   subset of pairs is retained.
#' }
#'
#' When an aggregate approximation is recommended, rerun the final best surface
#' once without approximation for final reporting.
#'
#' @examples
#' r <- terra::rast(
#'   nrows = 250, ncols = 250,
#'   xmin = 0, xmax = 250,
#'   ymin = 0, ymax = 250
#' )
#'
#' recommend_commute_settings(r, n.Pops = 20)
#'
#' keep <- c(rep(1L, 25), rep(0L, 20))
#' recommend_commute_settings(r, n.Pops = 10, keep = keep)
#'
#' @seealso \code{\link[ResistanceGA2]{gdist.prep}},
#'   \code{\link[ResistanceGA2]{jl.prep}}
#' @export
recommend_commute_settings <- function(raster,
                                       n.Pops,
                                       keep = NULL,
                                       pairs_to_include = NULL) {
  if (length(n.Pops) != 1L || is.na(n.Pops) || n.Pops < 2L) {
    stop("'n.Pops' must be a single integer greater than or equal to 2.")
  }
  n.Pops <- as.integer(n.Pops)

  dims <- .commute_recommendation_dims(raster)
  selected_pairs <- .commute_recommendation_selected_pairs(
    keep = keep,
    pairs_to_include = pairs_to_include
  )
  base_band <- .commute_recommendation_band(dims = dims, n.Pops = n.Pops)
  band <- .commute_recommendation_adjust_band(
    band = base_band,
    selected_pairs = selected_pairs
  )
  settings <- .commute_recommendation_settings(band)

  list(
    method = "commuteDistance",
    commute.approx = settings$commute.approx,
    approx.factor = settings$approx.factor,
    approx.scale = TRUE,
    rerun_exact = !identical(settings$commute.approx, "none"),
    selected_pairs = selected_pairs,
    raster_nrow = dims$nrow,
    raster_ncol = dims$ncol,
    raster_cells = dims$ncell,
    n.Pops = n.Pops,
    benchmark_band = band,
    benchmark_band_base = base_band,
    benchmark_scripts = c(
      "inst/benchmarks/benchmark_gdistance_vs_julia.R",
      "inst/benchmarks/benchmark_gdistance_approx.R"
    ),
    rationale = .commute_recommendation_reason(
      dims = dims,
      n.Pops = n.Pops,
      base_band = base_band,
      band = band,
      selected_pairs = selected_pairs,
      settings = settings
    )
  )
}


.commute_recommendation_dims <- function(raster) {
  raster <- .rga_materialize_raster(raster)

  if (!inherits(raster, "SpatRaster")) {
    stop("'raster' must be a terra SpatRaster.")
  }

  list(
    nrow = terra::nrow(raster),
    ncol = terra::ncol(raster),
    ncell = terra::ncell(raster)
  )
}


.commute_recommendation_selected_pairs <- function(keep = NULL,
                                                   pairs_to_include = NULL) {
  if (!is.null(keep) && !is.null(pairs_to_include)) {
    stop("Supply either 'keep' or 'pairs_to_include', not both.")
  }

  pair_keep <- keep
  arg <- "keep"

  if (is.null(pair_keep)) {
    pair_keep <- pairs_to_include
    arg <- "pairs_to_include"
  }

  if (is.null(pair_keep)) {
    return(FALSE)
  }

  pair_keep <- .mlpe_normalize_keep(pair_keep, length(pair_keep), arg = arg)
  any(!pair_keep)
}


.commute_recommendation_band <- function(dims, n.Pops) {
  max_dim <- max(dims$nrow, dims$ncol)
  small_raster <- dims$ncell <= (250L * 250L) && max_dim <= 250L
  large_raster <- dims$ncell >= (1000L * 1000L) || max_dim >= 1000L

  if (small_raster && n.Pops <= 20L) {
    return("small")
  }

  if (large_raster || n.Pops >= 100L) {
    return("large")
  }

  "intermediate"
}


.commute_recommendation_adjust_band <- function(band, selected_pairs) {
  if (!isTRUE(selected_pairs)) {
    return(band)
  }

  switch(band,
         small = "small",
         intermediate = "small",
         large = "intermediate")
}


.commute_recommendation_settings <- function(band) {
  switch(band,
         small = list(commute.approx = "none", approx.factor = 1L),
         intermediate = list(commute.approx = "aggregate", approx.factor = 2L),
         large = list(commute.approx = "aggregate", approx.factor = 4L))
}


.commute_recommendation_reason <- function(dims,
                                           n.Pops,
                                           base_band,
                                           band,
                                           selected_pairs,
                                           settings) {
  parts <- c(
    paste0(
      "Raster size ", dims$nrow, " x ", dims$ncol, " (",
      format(dims$ncell, big.mark = ","), " cells) with ", n.Pops,
      " populations maps to the '", base_band, "' benchmark band."
    )
  )

  if (isTRUE(selected_pairs) && !identical(base_band, band)) {
    parts <- c(
      parts,
      paste0(
        "Selected pairs shift the recommendation one band toward more exact settings, yielding '",
        band, "'."
      )
    )
  } else if (isTRUE(selected_pairs)) {
    parts <- c(parts, "Selected pairs are already reflected, but the workflow remains in the smallest benchmark band.")
  }

  parts <- c(
    parts,
    if (identical(settings$commute.approx, "none")) {
      "Recommendation: keep exact gdistance commute distances."
    } else {
      paste0(
        "Recommendation: use commute.approx = 'aggregate' with approx.factor = ",
        settings$approx.factor,
        " during optimization, then rerun the final best surface exactly once without approximation."
      )
    }
  )

  paste(parts, collapse = " ")
}
