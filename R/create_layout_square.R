#' @noRd
create_layout_square <- function(
    graph_obj,
    node_add = 7,
    r = 0.1,
    scale = TRUE,
    anchor_dist = 10,
    orientation = c("up","down","left","right"),
    angle = 0
    ){


  .ggnv_validate_node_add(node_add)
  orientation <- match.arg(orientation)
  base_angle <- switch(orientation,
                       up = 0, right = -pi/2, down = pi, left = pi/2)
  theta_shift <- base_angle + .normalize_angle(angle)


  node_df <- graph_obj %>%
    tidygraph::activate(nodes) %>%
    tibble::as_tibble()
  n <- nrow(node_df)


  ring_counts <- (function(n, node_add){
    counts <- 1
    total  <- 1
    i <- 2
    while (total < n) {
      add <- node_add * (i - 1)
      if (total + add <= n) {
        counts <- c(counts, add)
        total  <- total + add
      } else {
        counts <- c(counts, n - total)
        total  <- n
      }
      i <- i + 1
    }
    counts
  })(n, node_add)

  layout_df_info <- data.frame(
    number_circle = seq_along(ring_counts),
    number = ring_counts
  )


  square_param_to_xy <- function(u, a){
    u <- u %% 1
    s <- 0.25
    x <- numeric(length(u))
    y <- numeric(length(u))


    idx0 <- u < s
    t0 <- u[idx0] / s
    x[idx0] <- -a + 2*a*t0
    y[idx0] <-  a


    idx1 <- (u >= s) & (u < 2*s)
    t1 <- (u[idx1] - s) / s
    x[idx1] <-  a
    y[idx1] <-  a - 2*a*t1


    idx2 <- (u >= 2*s) & (u < 3*s)
    t2 <- (u[idx2] - 2*s) / s
    x[idx2] <-  a - 2*a*t2
    y[idx2] <- -a


    idx3 <- u >= 3*s
    t3 <- (u[idx3] - 3*s) / s
    x[idx3] <- -a
    y[idx3] <- -a + 2*a*t3

    data.frame(x = x, y = y)
  }


  ly <- data.frame(x = 0, y = 0)
  offset_accum <- 0

  for (index in seq_len(nrow(layout_df_info))[-1L]) {
    m <- layout_df_info$number[index]
    half_len <- (index - 1) * r

    offset_accum <- (offset_accum + 0.5/m) %% 1
    u <- ((0:(m-1)) / m + offset_accum) %% 1

    coords <- square_param_to_xy(u, a = half_len)
    ly <- dplyr::bind_rows(ly, coords)
  }



  if (theta_shift != 0) {
    Rm <- matrix(c(cos(theta_shift), -sin(theta_shift),
                   sin(theta_shift),  cos(theta_shift)), nrow = 2)
    xy <- as.matrix(ly[, c("x","y")])
    ly[, c("x","y")] <- t(Rm %*% t(xy))
  }

  return(ly)
}
