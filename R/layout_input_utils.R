# Ring builders need a positive increment to make progress. Shared signature
# placeholders on layouts that do not construct rings remain unconstrained.
.ggnv_validate_node_add <- function(node_add) {
  if (!is.numeric(node_add) || length(node_add) != 1L ||
      !is.finite(node_add) || node_add < 1 || node_add != floor(node_add)) {
    stop("`node_add` must be a single positive integer for this layout.", call. = FALSE)
  }
  invisible(NULL)
}
