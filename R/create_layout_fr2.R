#' Fruchterman-Reingold coordinates via qgraph
#'
#' @param iterations Positive integer passed as \code{niter}.
#'   \code{NULL} keeps qgraph's automatic iteration limit.
#' @noRd
create_layout_fr2 <- function(
    graph_obj,
    node_add = NULL,
    r=NULL,
    scale = TRUE,
    anchor_dist = 10,
    orientation = c("up","down","left","right"),
    angle = 0,
    iterations = NULL
    ){

  orientation <- match.arg(orientation)
  base_angle <- switch(orientation,
                       up = 0, right = -pi/2, down = pi, left = pi/2)
  theta_shift <- base_angle + .normalize_angle(angle)


  node_df <- graph_obj %>%
    tidygraph::activate(nodes) %>%
    tidygraph::as_tibble()


  graph_obj %>%
    tidygraph::activate(edges) %>%
    tidygraph::as_tibble()

  # as igraph object
  igraph_obj <- tidygraph::as.igraph(graph_obj)

  # layout
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    stop("Package 'qgraph' is required for `layout = \"fr2\"`. ",
         "Install it with install.packages(\"qgraph\").", call. = FALSE)
  }
  e <- igraph::as_edgelist(igraph_obj, names=FALSE)

  ly <- qgraph::qgraph.layout.fruchtermanreingold(e,
                                                 vcount = igraph::vcount(igraph_obj),
                                                 niter = iterations) %>%
    as.data.frame() %>%
    purrr::set_names(c("x", "y"))



  if (theta_shift != 0) {
    Rm <- matrix(c(cos(theta_shift), -sin(theta_shift),
                   sin(theta_shift),  cos(theta_shift)), nrow = 2)
    xy <- as.matrix(ly[, c("x","y")])
    ly[, c("x","y")] <- t(Rm %*% t(xy))
  }


  return(ly)

}
