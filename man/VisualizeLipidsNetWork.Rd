\name{VisualizeLipidsNetWork}
\alias{VisualizeLipidsNetWork}
\title{Interactively visualize a saved NetID lipid network}
\usage{
VisualizeLipidsNetWork(network_file = "NetID_network.qs2", physics = NULL,
  height = "700px", width = NULL, node_size = NULL, clustering = NULL,
  network_method = NULL, measurements = NULL, similarities = NULL,
  neighbors = 10L, wgcna_power = 1, snf_neighbors = 20L, layout = "auto")
}
\arguments{
\item{network_file}{Path to a qs2 file containing an igraph object produced by
\code{PerformExpNetAnalysis()}.}
\item{physics}{Whether to use the browser's force-directed layout. The default
\code{NULL} enables it for up to 2,000 vertices and disables it for larger
networks, which use a precomputed igraph DrL layout, when \code{layout = "auto"}.
Explicit precomputed layouts require \code{FALSE} or \code{NULL};
\code{"forceatlas2"} requires \code{TRUE} or \code{NULL}.}
\item{height}{Widget height, such as \code{"700px"}.}
\item{width}{Widget width, such as \code{"100\%"}, \code{"1200px"}, or a
numeric pixel value. \code{NULL} uses the default widget width. This does not
resize the RStudio Viewer pane itself.}
\item{node_size}{Optional positive numeric radius of the dot-shaped nodes in
network units; \code{NULL} retains the existing default size.}
\item{clustering}{Optional \code{"leiden"} or \code{"louvain"} community
detection. Uses the unweighted undirected union of original and derived edges;
cluster colors replace class colors.}
\item{network_method}{Optional \code{"WGCNA"} or \code{"SNF"} network overlay.
Original NetID edges remain unchanged. The saved graph is not modified.}
\item{measurements}{For WGCNA, a finite numeric sample-by-feature matrix with at
least three samples and unique column names matching graph vertex names.
WGCNA uses unsigned Pearson correlation.}
\item{similarities}{For SNF, at least two symmetric numeric feature-by-feature
similarity matrices with values between zero and one and row and column names
matching graph vertex names. Distance is \code{1 - similarity}.}
\item{neighbors}{Number of strongest positive derived neighbors to select per
vertex before symmetrizing; defaults to 10.}
\item{wgcna_power}{WGCNA unsigned adjacency soft-threshold power, default 1.
Choose and validate it for the dataset.}
\item{snf_neighbors}{SNF affinity and fusion neighborhood size, default 20;
must be smaller than the number of vertices. SNF uses sigma 0.5 and 20
iterations.}
\item{layout}{Choose \code{"auto"} (existing behavior), \code{"drl"},
\code{"graphopt"}, \code{"fr"} (Fruchterman-Reingold), \code{"circle"},
\code{"grid"}, \code{"cluster"}, or \code{"forceatlas2"}. Grid positions
reduce node overlap; cluster positions place each detected community in a
separate grid and require \code{clustering}. Grid spacing accounts for
\code{node_size}, but labels can still overlap. ForceAtlas2 uses interactive
browser physics with overlap avoidance. Other explicit layouts are precomputed
and disable physics. Graphopt and ForceAtlas2 can be slow on large networks.}
}
\value{A visNetwork htmlwidget, suitable for displaying in RStudio or saving
with \code{htmlwidgets::saveWidget()}.}
\description{
Drag nodes, zoom, hover for annotations and select a node to highlight its
neighbors. Node labels are graph vertex IDs; colors indicate NetID class.
Large networks use a precomputed layout to improve responsiveness, but very
large or dense networks may still be slow to render. The optional
\code{visNetwork} package must be installed.
}
\details{
WGCNA and SNF create dense matrices and may require several GB of memory for
thousands of features. \code{WGCNA} or \code{SNFtool}, respectively, is
required only when selected. Both methods and clustering are disabled by
default. Derived edges are dashed and do not modify the qs2 file.
They represent statistical similarity, not confirmed chemical transformations.
Set a random seed before calling for reproducible layouts and clusters.
}
\examples{
\dontrun{
network <- VisualizeLipidsNetWork("NetID_network.qs2")
network
network <- VisualizeLipidsNetWork("NetID_network.qs2",
                                  width = "100\%", node_size = 8)
network <- VisualizeLipidsNetWork("NetID_network.qs2",
                                  clustering = "leiden", layout = "cluster")
# Matrix columns must be NetID graph vertex names (ilp_node_id).
network <- VisualizeLipidsNetWork("NetID_network.qs2",
  clustering = "leiden", network_method = "WGCNA",
  measurements = sample_by_feature_matrix, wgcna_power = 1)
}
}
