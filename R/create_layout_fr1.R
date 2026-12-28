#' Fruchterman-Reingold coordinates via igraph
#'
#' @param iterations Positive integer passed as \code{niter}. With
#'   \code{NULL}, use 1000 iterations per complete block of 1000 vertices,
#'   with a minimum of 1000 iterations.
#' @noRd
create_layout_fr1 <- function(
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

  if (!is.null(iterations)) {
    ly <- igraph::layout_with_fr(igraph_obj, niter = iterations) %>%
      as.data.frame() %>%
      purrr::set_names(c("x", "y"))
  } else if(nrow(node_df) <= 1000){
    ly <- igraph::layout_with_fr(igraph_obj, niter = 1000) %>%
    as.data.frame() %>%
    purrr::set_names(c("x", "y"))
  }else{
    ly <- igraph::layout_with_fr(igraph_obj, niter = (nrow(node_df) %/% 1000) * 1000) %>%
    as.data.frame() %>%
    purrr::set_names(c("x", "y"))
  }
  # layout
  


  # ly <- as.data.frame(ly) %>% dplyr::select(1,2)




  if (theta_shift != 0) {
    Rm <- matrix(c(cos(theta_shift), -sin(theta_shift),
                   sin(theta_shift),  cos(theta_shift)), nrow = 2)
    xy <- as.matrix(ly[, c("x","y")])
    ly[, c("x","y")] <- t(Rm %*% t(xy))
  }


  return(ly)
}
