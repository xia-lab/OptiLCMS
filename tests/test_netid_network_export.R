if (requireNamespace("OptiLCMS", quietly = TRUE) &&
    exists(".save_netid_network", envir = asNamespace("OptiLCMS"), inherits = FALSE)) {
  ns <- asNamespace("OptiLCMS")
  save_network <- get(".save_netid_network", envir = ns)
} else {
  r_dir <- NULL
  for (candidate in c("R", "../R", "../../R")) {
    if (file.exists(file.path(candidate, "lipidnet_utils.R"))) {
      r_dir <- candidate
      break
    }
  }
  if (is.null(r_dir)) stop("Cannot find R source directory")
  source(file.path(r_dir, "Spectra_Utils.R"))
  source(file.path(r_dir, "lipidnet_utils.R"))
  save_network <- .save_netid_network
}

vertices <- data.frame(name = c("20", "10"), class = c("Metabolite", "Artifact"))
edges <- data.frame(from = "20", to = "10", category = "Biotransform")
graph <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
nodes <- data.frame(ilp_node_id = c(10, 20), path = c("second", "first"))
file <- tempfile(fileext = ".qs2")
save_network(list(g_all_valid = graph), list(ilp_nodes = nodes), file)
restored <- qs2::qs_read(file)
stopifnot(
  igraph::is_igraph(restored),
  identical(igraph::vertex_attr(restored, "name"), c("20", "10")),
  identical(igraph::vertex_attr(restored, "path"), c("first", "second")),
  identical(igraph::vertex_attr(restored, "class"), vertices$class),
  identical(igraph::edge_attr(restored, "category"), "Biotransform"),
  igraph::is_directed(restored) == FALSE,
  is.null(igraph::vertex_attr(graph, "path"))
)
unlink(file)

stopifnot(is.null(save_network(list(), list(), NULL)))
warning_seen <- FALSE
withCallingHandlers(
  save_network(list(), list(), file),
  warning = function(w) {
    warning_seen <<- TRUE
    invokeRestart("muffleWarning")
  }
)
stopifnot(warning_seen, !file.exists(file))
bad_nodes <- data.frame(ilp_node_id = c(10, 10), path = c("a", "b"))
error <- try(save_network(list(g_all_valid = graph), list(ilp_nodes = bad_nodes), file),
             silent = TRUE)
stopifnot(inherits(error, "try-error"), !file.exists(file))
