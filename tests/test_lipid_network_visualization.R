if (!requireNamespace("visNetwork", quietly = TRUE)) {
  message("Skipping network visualization tests: visNetwork is not installed.")
} else {
  source_file <- NULL
  for (candidate in c("R/lipidnet_utils.R", "../R/lipidnet_utils.R")) {
    if (file.exists(candidate)) {
      source_file <- candidate
      break
    }
  }
  if (!is.null(source_file)) {
    source(source_file)
  } else {
    ns <- asNamespace("OptiLCMS")
    VisualizeLipidsNetWork <- get("VisualizeLipidsNetWork", ns)
    .netid_derived_network <- get(".netid_derived_network", ns)
    .netid_similarity_edges <- get(".netid_similarity_edges", ns)
  }
  file <- tempfile(fileext = ".qs2")
  vertices <- data.frame(name = c("1", "2"), class = c("Metabolite", "Artifact"),
                         path = c("A < B", "second"), formula = c("C2H4", "C3H6"))
  graph <- igraph::graph_from_data_frame(data.frame(from = "1", to = "2",
                                                      category = "Biotransform"),
                                         directed = TRUE, vertices = vertices)
  qs2::qs_save(graph, file)
  widget <- VisualizeLipidsNetWork(file)
  stopifnot(inherits(widget, "visNetwork"),
            identical(widget$x$nodes$label, c("1", "2")),
            grepl("A &lt; B", widget$x$nodes$title[1], fixed = TRUE),
            widget$x$edges$arrows[1] == "to",
            isTRUE(widget$x$options$physics$enabled),
            identical(widget$x$options$edges$smooth, FALSE))
  fixed_widget <- VisualizeLipidsNetWork(file, physics = FALSE)
  stopifnot(identical(fixed_widget$x$options$physics$enabled, FALSE),
            all(is.finite(fixed_widget$x$nodes$x)),
            all(is.finite(fixed_widget$x$nodes$y)),
            identical(fixed_widget$x$options$interaction$hideEdgesOnDrag, TRUE))
  custom_widget <- VisualizeLipidsNetWork(file, width = "1200px", node_size = 8)
  stopifnot(identical(custom_widget$width, "1200px"),
            identical(custom_widget$x$options$nodes$shape, "dot"),
            identical(custom_widget$x$options$nodes$size, 8),
            isTRUE(custom_widget$x$options$physics$enabled),
            is.null(widget$x$options$nodes$size))
  percent_widget <- VisualizeLipidsNetWork(file, width = "100%", node_size = 5)
  stopifnot(identical(percent_widget$width, "100%"))
  for (size in list(0, -1, NA_real_, Inf, "large", c(1, 2))) {
    stopifnot(inherits(try(VisualizeLipidsNetWork(file, node_size = size),
                           silent = TRUE), "try-error"))
  }
  for (algorithm in c("leiden", "louvain")) {
    clustered <- VisualizeLipidsNetWork(file, clustering = algorithm)
    stopifnot(nrow(clustered$x$nodes) == 2,
              all(grepl("Cluster:", clustered$x$nodes$title, fixed = TRUE)),
              nrow(clustered$x$edges) == 1)
  }
  for (layout in c("drl", "graphopt", "fr", "circle", "grid", "cluster")) {
    result <- VisualizeLipidsNetWork(file, layout = layout, clustering = "leiden",
                                    node_size = 8)
    stopifnot(identical(result$x$options$physics$enabled, FALSE),
              all(is.finite(result$x$nodes$x)),
              all(is.finite(result$x$nodes$y)),
              nrow(result$x$edges) == igraph::ecount(graph))
  }
  atlas <- VisualizeLipidsNetWork(file, layout = "forceatlas2")
  stopifnot(isTRUE(atlas$x$options$physics$enabled),
            identical(atlas$x$options$physics$solver, "forceAtlas2Based"),
            identical(atlas$x$options$physics$forceAtlas2Based$avoidOverlap, 1),
            !("x" %in% names(atlas$x$nodes)))
  for (args in list(list(layout = "cluster"), list(layout = "grid", physics = TRUE),
                    list(layout = "forceatlas2", physics = FALSE),
                    list(layout = "invalid"))) {
    stopifnot(inherits(try(do.call(VisualizeLipidsNetWork, c(list(network_file = file), args)),
                           silent = TRUE), "try-error"))
  }
  grid <- VisualizeLipidsNetWork(file, layout = "grid", node_size = 8)
  stopifnot(abs(grid$x$nodes$x[1] - grid$x$nodes$x[2]) >= 26)
  html <- tempfile(fileext = ".html")
  htmlwidgets::saveWidget(widget, html, selfcontained = FALSE)
  stopifnot(file.exists(html))
  unlink(c(file, html))
  # htmlwidgets also writes dependencies in a companion directory.
  unlink(sub("\\.html$", "_files", html), recursive = TRUE)

  file <- tempfile(fileext = ".qs2")
  qs2::qs_save(igraph::make_empty_graph(), file)
  stopifnot(inherits(try(VisualizeLipidsNetWork(file), silent = TRUE), "try-error"))
  qs2::qs_save(list(not = "a graph"), file)
  stopifnot(inherits(try(VisualizeLipidsNetWork(file), silent = TRUE), "try-error"))
  unlink(file)

  set.seed(42)
  file <- tempfile(fileext = ".qs2")
  large_graph <- igraph::sample_gnp(6500, 3 / 6500)
  qs2::qs_save(large_graph, file)
  large_widget <- VisualizeLipidsNetWork(file)
  stopifnot(nrow(large_widget$x$nodes) == 6500,
            nrow(large_widget$x$edges) == igraph::ecount(large_graph),
            identical(large_widget$x$options$physics$enabled, FALSE),
            all(is.finite(large_widget$x$nodes$x)),
            all(is.finite(large_widget$x$nodes$y)))
  large_grid <- VisualizeLipidsNetWork(file, layout = "grid", node_size = 8)
  stopifnot(nrow(large_grid$x$nodes) == 6500,
            nrow(unique(large_grid$x$nodes[, c("x", "y")])) == 6500,
            identical(large_grid$x$options$physics$enabled, FALSE))
  force_widget <- VisualizeLipidsNetWork(file, physics = TRUE)
  stopifnot(isTRUE(force_widget$x$options$physics$enabled),
            !("x" %in% names(force_widget$x$nodes)))
  unlink(file)

  set.seed(123)
  graph <- igraph::make_ring(8)
  igraph::V(graph)$name <- paste0("feature", seq_len(8))
  ids <- igraph::V(graph)$name
  samples <- matrix(rnorm(160), nrow = 20, dimnames = list(NULL, ids))
  sim1 <- abs(stats::cor(samples))
  sim2 <- abs(stats::cor(samples^2))
  file <- tempfile(fileext = ".qs2")
  qs2::qs_save(graph, file)
  grouped <- VisualizeLipidsNetWork(file, clustering = "louvain", layout = "cluster")
  membership <- sub(".*Cluster: </b>", "", grouped$x$nodes$title)
  cell_size <- (ceiling(sqrt(max(table(membership)))) + 2) * 60
  cells <- paste(floor(grouped$x$nodes$x / cell_size),
                 floor(grouped$x$nodes$y / cell_size))
  stopifnot(length(unique(cells)) == length(unique(membership)),
            all(vapply(split(cells, membership), function(x) length(unique(x)) == 1L, logical(1))))
  if (requireNamespace("WGCNA", quietly = TRUE)) {
    wgcna <- VisualizeLipidsNetWork(file, network_method = "WGCNA",
                                   measurements = samples[, rev(ids)], neighbors = 2,
                                   clustering = "leiden")
    stopifnot(sum(!wgcna$x$edges$dashes) == 8,
              sum(wgcna$x$edges$dashes) > 0,
              all(grepl("WGCNA", wgcna$x$edges$title[wgcna$x$edges$dashes])),
              all(grepl("Cluster:", wgcna$x$nodes$title, fixed = TRUE)))
    derived <- .netid_derived_network(graph, "WGCNA", samples, NULL, 2, 1, 3)
    expected <- .netid_similarity_edges(abs(stats::cor(samples)), 2)
    stopifnot(isTRUE(all.equal(derived, expected, tolerance = 1e-10)))
    stopifnot(inherits(try(VisualizeLipidsNetWork(file, network_method = "WGCNA",
                                                   measurements = samples[, -1]),
                           silent = TRUE), "try-error"))
  }
  if (requireNamespace("SNFtool", quietly = TRUE)) {
    snf <- VisualizeLipidsNetWork(file, network_method = "SNF",
                                 similarities = list(sim1, sim2[rev(ids), rev(ids)]),
                                 snf_neighbors = 3, neighbors = 2, clustering = "louvain")
    stopifnot(sum(!snf$x$edges$dashes) == 8,
              sum(snf$x$edges$dashes) > 0,
              all(grepl("SNF", snf$x$edges$title[snf$x$edges$dashes])))
    bad <- sim1
    bad[1, 2] <- 0.123
    stopifnot(inherits(try(VisualizeLipidsNetWork(file, network_method = "SNF",
                                                   similarities = list(bad, sim2),
                                                   snf_neighbors = 3),
                           silent = TRUE), "try-error"),
              inherits(try(VisualizeLipidsNetWork(file, network_method = "SNF",
                                                   similarities = list(sim1, sim2),
                                                   snf_neighbors = 8),
                           silent = TRUE), "try-error"))
  }
  stopifnot(identical(igraph::as_edgelist(qs2::qs_read(file)),
                      igraph::as_edgelist(graph)))
  unlink(file)
}
