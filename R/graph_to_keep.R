#' Convert graph topology to a pair-selection keep vector
#'
#' Translate a pruned population graph, adjacency matrix, or edge list into the
#' integer keep vector used by \code{\link{gdist.prep}} and
#' \code{\link{jl.prep}} to retain only a subset of pairwise observations.
#'
#' @param graph Graph-like object describing which population pairs should be
#'   retained. Supported inputs are:
#'   \itemize{
#'   \item a square adjacency/incidence matrix;
#'   \item a two-column edge list supplied as a data frame;
#'   \item an \code{igraph} or \code{popgraph} object, when \pkg{igraph} is
#'   available.
#'   }
#' @param sampled_pops Integer number of sampled populations. Required when it
#'   cannot be inferred from \code{graph} or \code{labels}.
#' @param pop_n Optional integer vector giving the number of sampled
#'   individuals per population. When supplied, the returned keep vector is
#'   expanded to the individual-pair scale used by
#'   \code{jl.prep(pop2ind = ...)}.
#' @param labels Optional character vector giving population labels in the same
#'   order as the genetic distance matrix and sample coordinates supplied to
#'   \code{gdist.prep()} or \code{jl.prep()}. Use this when graph vertices are
#'   named.
#'
#' @return Integer vector of 1s and 0s aligned to \code{\link{lower}} /
#'   \code{\link{To.From.ID}} ordering. Pass this to \code{gdist.prep(keep = )}
#'   or \code{jl.prep(pairs_to_include = )}.
#'
#' @details
#' \code{ResistanceGA2} assumes pairwise distances are symmetric, so directed
#' graph inputs are treated as undirected. For square matrices without
#' dimnames, row order is assumed to already match the order of populations in
#' your pairwise genetic distance data.
#'
#' This helper is intended to bridge graph-based pruning workflows from tools
#' such as \pkg{popgraph} or \pkg{graph4lg} into \code{ResistanceGA2} without
#' requiring those packages as hard dependencies.
#'
#' @examples
#' adj <- matrix(
#'   c(0, 1, 0,
#'     1, 0, 1,
#'     0, 1, 0),
#'   nrow = 3,
#'   byrow = TRUE,
#'   dimnames = list(c("A", "B", "C"), c("A", "B", "C"))
#' )
#'
#' keep <- graph_to_keep(adj, labels = c("A", "B", "C"))
#' keep
#'
#' graph_to_keep(adj, labels = c("A", "B", "C"), pop_n = c(1L, 2L, 1L))
#'
#' @export
graph_to_keep <- function(graph,
                          sampled_pops = NULL,
                          pop_n = NULL,
                          labels = NULL) {
  adjacency_info <- .graph_to_keep_adjacency(
    graph = graph,
    sampled_pops = sampled_pops,
    labels = labels
  )

  sampled_pops <- adjacency_info$sampled_pops
  adjacency <- adjacency_info$adjacency

  if (is.null(pop_n)) {
    id <- To.From.ID(sampled_pops = sampled_pops)
    from <- as.integer(as.character(id$pop1))
    to <- as.integer(as.character(id$pop2))
  } else {
    pop_n <- as.integer(pop_n)
    if (length(pop_n) != sampled_pops || anyNA(pop_n) || any(pop_n < 1L)) {
      stop("'pop_n' must be a positive integer vector of length 'sampled_pops'.")
    }

    id <- To.From.ID(sampled_pops = sampled_pops, pop_n = pop_n)
    from <- as.integer(as.character(id$pop1.pop))
    to <- as.integer(as.character(id$pop2.pop))
  }

  as.integer(adjacency[cbind(from, to)])
}


.graph_to_keep_adjacency <- function(graph,
                                     sampled_pops = NULL,
                                     labels = NULL) {
  if (inherits(graph, "igraph") || inherits(graph, "popgraph")) {
    return(.graph_to_keep_from_igraph(graph, sampled_pops = sampled_pops, labels = labels))
  }

  if (is.data.frame(graph)) {
    return(.graph_to_keep_from_edge_list(graph, sampled_pops = sampled_pops, labels = labels))
  }

  if (!is.matrix(graph)) {
    stop(
      "'graph' must be a square matrix, a two-column edge list, or an ",
      "igraph/popgraph object."
    )
  }

  if (nrow(graph) == ncol(graph)) {
    return(.graph_to_keep_from_matrix(graph, sampled_pops = sampled_pops, labels = labels))
  }

  if (ncol(graph) == 2L) {
    return(.graph_to_keep_from_edge_list(
      as.data.frame(graph, stringsAsFactors = FALSE),
      sampled_pops = sampled_pops,
      labels = labels
    ))
  }

  stop(
    "'graph' matrices must be square adjacency matrices or two-column edge lists."
  )
}


.graph_to_keep_from_matrix <- function(graph,
                                       sampled_pops = NULL,
                                       labels = NULL) {
  if (nrow(graph) != ncol(graph)) {
    stop("Matrix 'graph' inputs must be square adjacency matrices.")
  }

  row_labels <- rownames(graph)
  col_labels <- colnames(graph)
  if (xor(is.null(row_labels), is.null(col_labels))) {
    stop("Graph matrix row and column names must either both be present or both be absent.")
  }

  if (!is.null(row_labels) && !identical(as.character(row_labels), as.character(col_labels))) {
    stop("Graph matrix row and column names must be identical.")
  }

  if (is.null(sampled_pops)) {
    if (!is.null(labels)) {
      sampled_pops <- length(labels)
    } else {
      sampled_pops <- nrow(graph)
    }
  }

  if (nrow(graph) != sampled_pops) {
    stop("Square graph matrices must have dimensions 'sampled_pops' x 'sampled_pops'.")
  }

  adjacency <- graph != 0
  adjacency <- adjacency | t(adjacency)
  diag(adjacency) <- FALSE

  if (!is.null(labels)) {
    labels <- .graph_to_keep_validate_labels(labels, sampled_pops)
    if (!is.null(row_labels)) {
      idx <- match(labels, as.character(row_labels))
      if (anyNA(idx)) {
        stop("Not all 'labels' were found in the graph matrix dimnames.")
      }
      adjacency <- adjacency[idx, idx, drop = FALSE]
    }
  }

  list(adjacency = adjacency, sampled_pops = sampled_pops)
}


.graph_to_keep_from_edge_list <- function(graph,
                                          sampled_pops = NULL,
                                          labels = NULL) {
  if (ncol(graph) < 2L) {
    stop("Edge-list 'graph' inputs must have at least two columns.")
  }

  edges <- graph[, 1:2, drop = FALSE]
  names(edges) <- c("from", "to")

  if (is.null(labels)) {
    if (is.null(sampled_pops)) {
      stop("Supply 'labels' or 'sampled_pops' when 'graph' is an edge list.")
    }
    labels <- as.character(seq_len(sampled_pops))
  }

  if (is.null(sampled_pops)) {
    sampled_pops <- length(labels)
  }
  labels <- .graph_to_keep_validate_labels(labels, sampled_pops)

  from <- match(as.character(edges$from), labels)
  to <- match(as.character(edges$to), labels)
  if (anyNA(from) || anyNA(to)) {
    stop("Edge-list vertices do not match the supplied population 'labels'.")
  }

  adjacency <- matrix(FALSE, nrow = sampled_pops, ncol = sampled_pops)
  adjacency[cbind(from, to)] <- TRUE
  adjacency[cbind(to, from)] <- TRUE
  diag(adjacency) <- FALSE

  list(adjacency = adjacency, sampled_pops = sampled_pops)
}


.graph_to_keep_from_igraph <- function(graph,
                                       sampled_pops = NULL,
                                       labels = NULL) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop(
      "The 'igraph' package must be installed to use graph_to_keep() with ",
      "igraph/popgraph objects."
    )
  }

  as_data_frame <- utils::getFromNamespace("as_data_frame", "igraph")
  vertices <- as_data_frame(graph, what = "vertices")
  vertex_labels <- if ("name" %in% names(vertices)) {
    as.character(vertices$name)
  } else {
    as.character(seq_len(nrow(vertices)))
  }

  if (is.null(labels)) {
    labels <- vertex_labels
  }
  if (is.null(sampled_pops)) {
    sampled_pops <- length(labels)
  }

  edges <- as_data_frame(graph, what = "edges")
  .graph_to_keep_from_edge_list(
    graph = edges[, 1:2, drop = FALSE],
    sampled_pops = sampled_pops,
    labels = labels
  )
}


.graph_to_keep_validate_labels <- function(labels, sampled_pops) {
  labels <- as.character(labels)

  if (length(labels) != sampled_pops) {
    stop("'labels' must have length equal to 'sampled_pops'.")
  }
  if (anyNA(labels) || any(labels == "")) {
    stop("'labels' cannot contain missing or empty values.")
  }
  if (anyDuplicated(labels)) {
    stop("'labels' must be unique.")
  }

  labels
}
