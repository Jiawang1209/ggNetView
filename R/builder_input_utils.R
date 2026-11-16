# Align named sample columns, while retaining legacy positional pairing when
# either input has no sample names. Never silently pair two different ID sets.
.ggnv_align_double_samples <- function(mat1, mat2) {
  ids1 <- colnames(mat1)
  ids2 <- colnames(mat2)
  for (ids in list(ids1, ids2)) {
    if (!is.null(ids) && anyDuplicated(ids)) {
      stop("Duplicate sample IDs are not supported.", call. = FALSE)
    }
    if (!is.null(ids) && anyNA(ids)) {
      stop("Sample IDs must not be missing.", call. = FALSE)
    }
  }
  if (ncol(mat1) != ncol(mat2)) {
    stop("Sample counts must match between matrices.", call. = FALSE)
  }
  if (!is.null(ids1) && !is.null(ids2)) {
    if (!setequal(ids1, ids2)) {
      stop("Sample IDs must match between matrices.", call. = FALSE)
    }
    mat2 <- mat2[, match(ids1, ids2), drop = FALSE]
  }
  mat2
}
