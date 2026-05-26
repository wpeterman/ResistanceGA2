test_that("graph_to_keep returns expected keep vector for adjacency matrices", {
  adj <- matrix(
    c(0, 1, 0, 0,
      1, 0, 1, 1,
      0, 1, 0, 0,
      0, 1, 0, 0),
    nrow = 4,
    byrow = TRUE
  )

  keep <- ResistanceGA2::graph_to_keep(adj, sampled_pops = 4)
  id <- ResistanceGA2::To.From.ID(4)

  expected <- as.integer(
    (as.character(id$pop1) == "1" & as.character(id$pop2) == "2") |
      (as.character(id$pop1) == "2" & as.character(id$pop2) == "3") |
      (as.character(id$pop1) == "2" & as.character(id$pop2) == "4")
  )

  expect_identical(keep, expected)
})

test_that("graph_to_keep respects graph labels and expands across pop_n", {
  edges <- data.frame(
    from = c("A", "B"),
    to = c("B", "C"),
    stringsAsFactors = FALSE
  )

  keep <- ResistanceGA2::graph_to_keep(
    graph = edges,
    labels = c("A", "B", "C"),
    pop_n = c(2L, 1L, 2L)
  )

  id <- ResistanceGA2::To.From.ID(sampled_pops = 3, pop_n = c(2L, 1L, 2L))
  pair_labels <- paste(as.character(id$pop1.pop), as.character(id$pop2.pop), sep = "-")
  expected <- as.integer(pair_labels %in% c("1-2", "2-3"))

  expect_identical(keep, expected)
})

test_that("graph_to_keep accepts igraph objects when igraph is installed", {
  testthat::skip_if_not_installed("igraph")

  g <- igraph::graph_from_edgelist(
    matrix(c("A", "B",
             "B", "C"),
           byrow = TRUE,
           ncol = 2),
    directed = TRUE
  )

  keep <- ResistanceGA2::graph_to_keep(g, labels = c("A", "B", "C"))
  id <- ResistanceGA2::To.From.ID(3)
  expected <- as.integer(
    paste(as.character(id$pop1), as.character(id$pop2), sep = "-") %in%
      c("1-2", "2-3")
  )

  expect_identical(keep, expected)
})

test_that("graph_to_keep integrates with gdist.prep keep filtering", {
  pts <- terra::vect(
    matrix(c(0, 0,
             1, 0,
             2, 0,
             3, 0), ncol = 2, byrow = TRUE),
    type = "points"
  )
  response <- ResistanceGA2::lower(as.matrix(stats::dist(matrix(c(
    0, 0,
    1, 0,
    2, 0,
    3, 0
  ), ncol = 2, byrow = TRUE))))
  edges <- data.frame(from = c("1", "2"), to = c("2", "4"))
  keep <- ResistanceGA2::graph_to_keep(edges, sampled_pops = 4)

  gdist_inputs <- ResistanceGA2::gdist.prep(
    n.Pops = 4,
    response = response,
    samples = pts,
    method = "costDistance",
    keep = keep
  )

  expect_identical(gdist_inputs$keep, keep)
  expect_equal(nrow(gdist_inputs$df), length(response))
  expect_equal(ncol(gdist_inputs$ZZ), sum(keep))
})
