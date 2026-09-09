#' Prepare data for optimization using \code{gdistance}
#'
#' Creates a necessary input for optimizing resistance surfaces based on
#' pairwise cost distances, implemented using the \code{gdistance} library.
#'
#' @param n.Pops The number of populations that are being assessed.
#' @param response Vector of pairwise genetic distances (lower half of pairwise
#'   matrix).
#' @param samples A \code{\link[terra]{SpatVector}} of sample point locations.
#' @param covariates Data frame of additional covariates to include in the MLPE
#'   model during optimization.
#' @param formula If covariates are included in the model, specify the R formula
#'   for the fixed effects portion of the MLPE model (e.g.,
#'   \code{response ~ covariate}). The \code{response} term will use the values
#'   supplied to the \code{response} parameter; covariate names must match
#'   column names in \code{covariates}.
#' @param transitionFunction Function to calculate the \code{gdistance}
#'   TransitionLayer. See \code{\link[gdistance]{transition}}.
#'   Default = \code{function(x) 1 / mean(x)}.
#' @param directions Directions in which cells are connected (4, 8, 16, or
#'   other). Default = 8.
#' @param longlat Logical. If \code{TRUE}, a \code{\link[gdistance]{geoCorrection}}
#'   will be applied to the transition matrix. Default = \code{FALSE}.
#' @param method Pairwise distance method: \code{'commuteDistance'} (default,
#'   equivalent to Circuitscape resistance distance) or \code{'costDistance'}
#'   (least-cost path distance). See \code{\link[gdistance]{costDistance}} and
#'   \code{\link[gdistance]{commuteDistance}}.
#' @param min.max_dist Optional two-element vector \code{c(min, max)}
#'   specifying the inclusive Euclidean distance range for pairwise
#'   comparisons. Pairs outside this range are omitted through the same
#'   selected-pair workflow used by \code{keep}.
#' @param keep Optional vector of length equal to the number of pairwise
#'   observations, with 1 to keep an observation and 0 to drop it. Use
#'   \code{\link{graph_to_keep}} to derive this from a pruned population graph,
#'   adjacency matrix, or edge list. Can be used in conjunction with, or in
#'   place of, \code{min.max_dist}.
#' @param commute.approx Approximation backend for iterative
#'   \code{commuteDistance} optimization runs. \code{"none"} (default) keeps
#'   exact \pkg{gdistance} output. \code{"aggregate"} first coarsens the
#'   resistance raster before calculating commute distances.
#' @param approx.factor Integer aggregation factor used when
#'   \code{commute.approx = "aggregate"}. Default = 4.
#' @param approx.scale Logical. If \code{TRUE}, multiply aggregate
#'   approximation distances by \code{approx.factor^2} to keep values closer to
#'   the full-resolution scale. Default = \code{TRUE}.
#'
#' @return A named list used as \code{gdist.inputs}. It contains the response,
#'   point locations, optional covariates and expanded MLPE formula, transition
#'   and correction settings, pair identifiers (\code{ID}), MLPE design matrix
#'   (\code{ZZ}), retained-pair indicator (\code{keep}), population count,
#'   distance method, commute-approximation settings, and model data
#'   (\code{df}). The object can be passed directly to [Run_gdistance()],
#'   [SS_optim()], or [MS_optim()].
#'
#' @details
#' Sample locations must be supplied as a point \code{SpatVector}. When
#' \code{\link{Run_gdistance}} is called, the resistance surface is converted
#' internally to the raster class required by \pkg{gdistance}.
#'
#' Use \code{\link{recommend_commute_settings}} if you want a quick
#' benchmark-based suggestion for \code{commute.approx} and
#' \code{approx.factor} before calling \code{gdist.prep()}.
#'
#' Use \code{\link{graph_to_keep}} if you want to restrict optimization to a
#' graph-pruned subset of population pairs.
#'
#' A covariate formula is expanded to include the resistance-distance predictor
#' and MLPE pair effect. Covariates therefore adjust the resistance association;
#' they do not become part of the resistance surface itself.
#'
#' @seealso [Run_gdistance()], [GA.prep()], [recommend_commute_settings()]
#'
#' @export
#' @author Bill Peterman <Peterman.73@@osu.edu>
#'
#' @examples
#' pts <- terra::vect(sample_pops[[1]], type = "points")
#'
#' commute_plan <- recommend_commute_settings(
#'   raster = terra::subset(resistance_surfaces, "continuous"),
#'   n.Pops = nrow(sample_pops[[1]])
#' )
#'
#' gdist.inputs <- gdist.prep(
#'   n.Pops = nrow(sample_pops[[1]]),
#'   response = lower(Dc_list[[1]]),
#'   samples = pts,
#'   method = "commuteDistance",
#'   commute.approx = commute_plan$commute.approx,
#'   approx.factor = commute_plan$approx.factor
#' )
#'
#' head(gdist.inputs$df)

gdist.prep <-
  function(n.Pops,
           response = NULL,
           samples,
           covariates = NULL,
           formula = NULL,
           transitionFunction = function(x) 1 / mean(x),
           directions = 8,
           longlat = FALSE,
           method = 'commuteDistance',
           min.max_dist = NULL,
           keep = NULL,
           commute.approx = c("none", "aggregate"),
           approx.factor = 4L,
           approx.scale = TRUE) {

    if (method != 'commuteDistance') {
      method <- 'costDistance'
    }
    commute.approx <- match.arg(commute.approx)
    approx.factor <- as.integer(approx.factor)
    if (length(approx.factor) != 1L || is.na(approx.factor) || approx.factor < 1L) {
      stop("'approx.factor' must be a single positive integer.")
    }

    if (!is.null(response)) {
      if (!is.vector(response)) {
        stop("'response' must be a single-column vector of pairwise genetic distances.")
      }
    }

    # Validate covariates
    if (!is.null(covariates) && !is.data.frame(covariates)) {
      stop("'covariates' must be a data frame.")
    }
    if (!is.null(covariates) && !is.null(response) &&
        nrow(covariates) != length(response)) {
      stop("'response' and 'covariates' must have the same number of observations.")
    }

    sp <- .point_coords(samples, arg = "samples")

    if (n.Pops != nrow(sp)) {
      stop("'n.Pops' (", n.Pops, ") does not equal the number of sample locations (",
           nrow(sp), ").")
    }

    # Build ID / ZZ matrices --------------------------------------------------
    ID <- To.From.ID(n.Pops)

    if (!is.null(min.max_dist)) {
      if (!is.numeric(min.max_dist) || length(min.max_dist) != 2L ||
          any(is.na(min.max_dist))) {
        stop("'min.max_dist' must be a numeric vector of length 2.")
      }
      if (min.max_dist[1] > min.max_dist[2]) {
        stop("'min.max_dist' minimum must be less than or equal to its maximum.")
      }

      d <- lower(as.matrix(stats::dist(sp)))
      dist.keep <- as.integer(d >= min.max_dist[1] & d <= min.max_dist[2])
      keep <- if (is.null(keep)) {
        dist.keep
      } else {
        as.integer(.mlpe_normalize_keep(keep, nrow(ID), arg = "keep") & dist.keep == 1L)
      }
    } else if (!is.null(keep)) {
      keep <- as.integer(.mlpe_normalize_keep(keep, nrow(ID), arg = "keep"))
    }

    ZZ <- if (is.null(keep)) ZZ.mat(ID) else ZZ.mat(ID, keep)

    # Build data frame and formula --------------------------------------------
    df <- NULL
    if (!is.null(response)) {
      if (!is.null(covariates)) {
        df <- data.frame(gd = response, covariates, pop = ID$pop1)
      } else {
        df <- data.frame(gd = response, pop = ID$pop1)
      }

      if (!is.null(formula)) {
        formula <- update(formula, gd ~ . + cd + (1 | pop))
      } else {
        formula <- gd ~ cd + (1 | pop)
      }

      # Warn if genetic distance decreases with Euclidean distance
      m <- lm(gd ~ c(dist(sp)), data = df)
      if (coef(m)[2] < 0) {
        warning(
          "Genetic distance decreases with Euclidean distance. ",
          "This is likely to result in a failed optimization.\n",
          "Check your measure carefully and consider subtracting values from 1 ",
          "to reverse the relationship."
        )
      }

      df <- .mlpe_attach_workflow_pairs(df, ID)
    }

    ret <- list(
      response           = response,
      samples            = sp,
      covariates         = covariates,
      formula            = formula,
      transitionFunction = transitionFunction,
      directions         = directions,
      ID                 = ID,
      ZZ                 = ZZ,
      keep               = keep,
      n.Pops             = n.Pops,
      longlat            = longlat,
      method             = method,
      commute.approx     = commute.approx,
      approx.factor      = approx.factor,
      approx.scale       = isTRUE(approx.scale),
      df                 = df
    )

    return(ret)
  }
