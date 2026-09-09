#' Calculate pairwise spatial heterogeneity in effective population size
#'
#' Calculates the pairwise \code{di} and \code{dhm} covariates described by
#' Prunier et al. (2017) from site-level effective population sizes.
#'
#' @param n.samples Positive integer giving the number of sampled populations.
#' @param pop.size Positive numeric vector of effective population sizes, ordered
#'   to match the populations used in all other pairwise inputs.
#' @param output Output representation: \code{"df"} returns lower-triangle
#'   vectors and \code{"matrix"} returns square matrices.
#' @return With \code{output = "df"}, a data frame with \code{choose(n.samples,
#'   2)} rows and columns \code{dhm} and \code{di}, in [lower()] order. With
#'   \code{output = "matrix"}, a named list of two \code{n.samples} square
#'   matrices whose lower triangles contain those values.
#'
#' @details For populations \eqn{i} and \eqn{j}, the function calculates
#'   \eqn{d_{hm} = -2N_iN_j/(N_i + N_j)} and
#'   \eqn{d_i = (N_i + N_j)/(N_iN_j)}. These are demographic covariates. Their
#'   coefficients in an MLPE model describe conditional associations and should
#'   not be interpreted as causal effects without an appropriate study design.
#' @author Bill Peterman <Peterman.73@@osu.edu>
#' @references Prunier, J. G., V. Dubut, L. Chikhi, and S. Blanchet.
#'   2017. Contribution of spatial heterogeneity in effective population sizes
#'   to the variance in pairwise measures of genetic differentiation. Methods
#'   in Ecology and Evolution 8:1866-1877.
#'   \doi{10.1111/2041-210X.12820}
#' 
#' @export
#' @seealso [site_pairwise_diff()], [mlpe_data()], [mlpe()]
#'
#' @examples
#' Ne <- rep(c(5, 25, 100), each = 3)
#' SHNe(n.samples = length(Ne), pop.size = Ne)
#'
#' # Return as list of matrices
#' SHNe(n.samples = length(Ne), pop.size = Ne, output = "matrix")
SHNe <- function(n.samples, 
                 pop.size, 
                 output = c("df", "matrix")) {
  if (length(n.samples) != 1L || is.na(n.samples) || !is.numeric(n.samples) ||
      n.samples < 2L || n.samples != floor(n.samples)) {
    stop("'n.samples' must be a single integer greater than or equal to 2.")
  }
  n.samples <- as.integer(n.samples)
  if (!is.numeric(pop.size) || !is.null(dim(pop.size)) ||
      length(pop.size) != n.samples ||
      anyNA(pop.size) || any(!is.finite(pop.size)) || any(pop.size <= 0)) {
    stop("'pop.size' must contain one positive finite value per population.")
  }
  output <- match.arg(output)

  di <- dhm <- matrix(0, n.samples, n.samples)
  
  for(i in 1:n.samples){
    for(j in 1:n.samples) {
      if (j <= i) {
        next
      } #else {
      dhm[j,i] <- -((2 * pop.size[i] * pop.size[j]) / (pop.size[i] + pop.size[j]))
      di[j,i] <- ((pop.size[i] + pop.size[j]) / (pop.size[i] * pop.size[j]))
      # }
    } # Close j
  } # Close i
  
  if(output == "df") {
    out  <- data.frame(dhm = lower(dhm),
                       di = lower(di))
  } else {
    out <- list(dhm = dhm,
                di = di)
  }
  return(out)
} # End function
