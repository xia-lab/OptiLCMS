suppressPackageStartupMessages(library(OptiLCMS))

local({
  pair <- function(mz1, mz2, precursor1 = 300, precursor2 = 300) {
    OptiLCMS:::netid_ms2_pair(mz1, c(10, 50, 100), mz2, c(10, 50, 100),
                              precursor1, precursor2, 10e-6, 1e-3)
  }
  mz <- c(100, 150, 200)
  stopifnot(
    isTRUE(all.equal(pair(mz, mz), c(1, 1))),
    isTRUE(all.equal(pair(mz, mz + 17), c(0, 0))),
    # same neutral losses, no shared fragments
    isTRUE(all.equal(pair(mz, mz + 17, 300, 317), c(0, 1)))
  )

  rt <- seq(45, 75, 0.2)
  early <- as.numeric(rt < 60)
  nodes_rt <- list(list(rt), list(rt), list(rt), list(rt + 500))
  nodes_int <- list(list(early), list(early), list(1 - early), list(early))
  score <- OptiLCMS:::netid_chromatogram_similarity(
    nodes_rt, nodes_int, c(1L, 1L, 1L), c(2L, 3L, 4L), c(1, 1, 1), c(1, 1, 1),
    15, 151)
  stopifnot(isTRUE(all.equal(score, c(1, 0, NA))))

  distances <- matrix(c(0, 2, 3, 0), 2)
  OptiLCMS:::netid_zero_to_inf(distances)
  stopifnot(identical(distances, matrix(c(Inf, 2, 3, Inf), 2)))
})

local({
  set.seed(1)
  graph <- igraph::graph_from_data_frame(
    data.frame(from = sample(30, 45, TRUE), to = sample(30, 45, TRUE)),
    vertices = data.frame(name = 1:30))
  sources <- as.character(c(25:30, 1:8))
  targets <- as.character(c(3, 7, 9:24))   # 3 and 7 are also sources
  full <- igraph::distances(graph, v = sources, to = targets, mode = "all")
  full[full == 0] <- Inf
  reduced <- OptiLCMS:::nearest_distance_rows(graph, sources, targets,
                                              chunk = 3, mode = "all")
  nearest <- function(m) apply(m, 2, function(d) {
    if (min(d) < Inf) rownames(m)[which.min(d)] else NA_character_
  })
  stopifnot(identical(nearest(reduced), nearest(full)),
            all(c("3", "7") %in% rownames(reduced)))

  round_trip <- igraph::graph_from_data_frame(
    igraph::as_data_frame(graph, "edges"),
    vertices = igraph::as_data_frame(graph, "vertices"), directed = FALSE)
  stopifnot(identical(OptiLCMS:::undirected_edges(graph),
                      igraph::as_data_frame(round_trip, "edges")))
})
