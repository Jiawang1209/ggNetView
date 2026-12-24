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

# Both blocks share one vertex namespace. Check the effective IDs (including
# automatically generated names) before igraph can combine distinct pairs.
.ggnv_check_double_features <- function(df1, df2) {
  ids <- c(names(df1), names(df2))
  conflicts <- unique(ids[duplicated(ids)])
  if (length(conflicts)) {
    stop("Duplicated feature IDs in mat1 and mat2: ", paste(conflicts, collapse = ", "),
         ". Use unique row names, e.g. prefix each block's IDs, and update ",
         "the first column of node_annotation if supplied.", call. = FALSE)
  }
  invisible(NULL)
}

# Keep original feature IDs and all sample columns, including "ID" and "sum".
# A centered feature may sum to zero even when its observations are nonzero.
.ggnv_drop_zero_features <- function(mat) {
  mat <- as.data.frame(mat)
  mat[rowSums(mat != 0) > 0L, , drop = FALSE]
}

# Keep generated node columns authoritative, retaining conflicting annotations
# under a deterministic suffix without losing pre-existing annotation names.
.ggnv_join_node_annotation <- function(graph_obj, node_annotation) {
  annotation <- as.data.frame(node_annotation)
  names(annotation)[1L] <- "name"
  node_names <- names(tidygraph::as_tibble(tidygraph::activate(graph_obj, nodes)))
  used <- union(node_names, names(annotation))
  conflicts <- which(names(annotation) %in% setdiff(node_names, "name"))
  for (i in conflicts) {
    base <- paste0(names(annotation)[i], "_annotation")
    candidate <- base
    suffix <- 2L
    while (candidate %in% used) {
      candidate <- paste0(base, "_", suffix)
      suffix <- suffix + 1L
    }
    names(annotation)[i] <- candidate
    used <- c(used, candidate)
  }
  tidygraph::left_join(tidygraph::activate(graph_obj, nodes), annotation, by = "name")
}

# Retain existing explicit igraph policies and the effective weight policy,
# while preserving previously unspecified metadata with a first-value fallback.
.ggnv_builder_edge_combination <- function() {
  combination <- igraph::igraph_opt("edge.attr.comb")
  if (is.null(combination)) return(list(weight = "ignore", "first"))
  if (!is.list(combination)) return(list(weight = combination, "first"))
  labels <- names(combination)
  if (is.null(labels)) labels <- rep("", length(combination))
  named <- !is.na(labels) & nzchar(labels)
  policies <- combination[named]
  if (!"weight" %in% names(policies)) {
    fallback <- combination[!named]
    policies$weight <- if (length(fallback)) fallback[[length(fallback)]] else "ignore"
  }
  c(policies, list("first"))
}
