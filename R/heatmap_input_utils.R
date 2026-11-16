# psych's square-test p matrix stores raw tests below the diagonal and
# adjusted tests above it. Select raw tests before choosing visual geometry.
.ggnv_raw_self_p <- function(p) {
  p <- as.matrix(p)
  p[upper.tri(p)] <- t(p)[upper.tri(p)]
  p
}

.ggnv_check_sample_ids <- function(ids, label) {
  if (anyNA(ids) || any(!nzchar(as.character(ids)))) {
    stop(label, ' sample IDs must not be missing or empty.', call. = FALSE)
  }
  if (anyDuplicated(ids)) {
    stop(label, ' sample IDs must be unique (duplicate IDs found).', call. = FALSE)
  }
  invisible(NULL)
}

.ggnv_align_samples <- function(environment, experiment) {
  explicit_ids <- function(x) {
    if (is.data.frame(x)) .row_names_info(x, type = 1L) > 0L else !is.null(rownames(x))
  }
  # Retain positional semantics for legacy calls with automatic/no row IDs.
  if (!explicit_ids(environment) || !explicit_ids(experiment)) return(experiment)
  en <- rownames(environment); ex <- rownames(experiment)
  .ggnv_check_sample_ids(en, 'Environment')
  .ggnv_check_sample_ids(ex, 'Experiment')
  if (length(en) != length(ex) || !setequal(en, ex)) {
    stop('Environment and Experiment must contain the same sample IDs.', call. = FALSE)
  }
  experiment[match(en, ex), , drop = FALSE]
}

.ggnv_validate_counts <- function(data) {
  if (!is.numeric(data)) stop('data must be a numeric matrix', call. = FALSE)
  if (nrow(data) < 2L || ncol(data) < 2L) {
    stop('data requires at least two samples (rows) and two taxa (columns).', call. = FALSE)
  }
  if (any(!is.finite(data))) {
    stop('data must contain only finite, non-missing values.', call. = FALSE)
  }
  if (any(data < 0)) stop('data contains negative values; counts must be nonnegative.', call. = FALSE)
  invisible(NULL)
}
