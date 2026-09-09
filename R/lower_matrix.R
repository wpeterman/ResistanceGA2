#' Extract the lower triangle of a square matrix
#'
#' Returns matrix entries below the diagonal in the column-major order used by
#' ResistanceGA2 pairwise responses, predictors, and keep vectors.
#'
#' @param matrix Square matrix. Dimension names are permitted but are not
#'   retained in the output.
#' @return A vector of length \code{choose(nrow(matrix), 2)} containing entries
#'   for pairs \code{(2,1), (3,1), ..., (n,n - 1)}. This is the same ordering as
#'   \code{matrix[lower.tri(matrix)]} and [To.From.ID()].
#'
#' @details Pairwise vectors supplied to the same analysis must all be created
#'   with the same population order. A warning is issued for a vector or a
#'   nonsquare input.
#'
#' @seealso [To.From.ID()], [mlpe_data()]

#' @export
#' @author Bill Peterman <Peterman.73@@osu.edu>
#' 
#' @examples
#' m <- matrix(1:16, nrow = 4)
#' lower(m)   # returns 6-element vector

lower <- function(matrix) {
  if (is.vector(matrix) == TRUE ||
      dim(matrix)[1] != dim(matrix)[2]) {
    warning("Must provide square distance matrix with no column or row names")
  }
  lm <- matrix[lower.tri(matrix)]
  return(lm)
}
