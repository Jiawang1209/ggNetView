#' Stress layout coordinates via ggraph
#'
#' @param iterations Positive integer passed as \code{niter}.
#'   \code{NULL} keeps the layout engine's default.
#' @noRd
create_layout_stress <- function(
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

  # layout
  ly <- if (is.null(iterations)) {
    ggraph::create_layout(graph_obj, layout = "stress")
  } else {
    ggraph::create_layout(graph_obj, layout = "stress", niter = iterations)
  }

  ly <- as.data.frame(ly) %>% dplyr::select(1,2)




  if (theta_shift != 0) {
    Rm <- matrix(c(cos(theta_shift), -sin(theta_shift),
                   sin(theta_shift),  cos(theta_shift)), nrow = 2)
    xy <- as.matrix(ly[, c("x","y")])
    ly[, c("x","y")] <- t(Rm %*% t(xy))
  }


  return(ly)
}
