# Select the same vertex IDs and degree leaders for network and density labels.
.ggnv_node_labels <- function(node_df, node_label, group_by) {
  if (is.null(node_label)) return(NULL)
  if (!is.character(node_label) || length(node_label) != 1 || is.na(node_label)) {
    stop("`node_label` must be NULL, 'ALL', or 'topN' (N is a positive integer, e.g. 'top7').")
  }
  node_label_clean <- toupper(trimws(node_label))
  is_all <- identical(node_label_clean, "ALL")
  is_top_n <- grepl("^TOP[1-9][0-9]*$", node_label_clean)
  if (!is_all && !is_top_n) {
    stop("`node_label` must be NULL, 'ALL', or 'topN' (N is a positive integer, e.g. 'top7').")
  }

  point_label_col <- if ("ID" %in% colnames(node_df)) {
    "ID"
  } else if ("name" %in% colnames(node_df)) {
    "name"
  } else {
    stop("`node_label` requires an `ID` or `name` column in the node table.")
  }

  if (is_all) {
    point_label_df <- node_df
  } else {
    if (!"Degree" %in% colnames(node_df)) {
      stop("`Degree` column is required in the node table for `node_label`.")
    }

    group_col <- if (group_by %in% colnames(node_df)) {
      group_by
    } else if ("Modularity" %in% colnames(node_df)) {
      "Modularity"
    } else {
      stop("No valid module column found for `node_label` grouping.")
    }

    top_n <- as.integer(sub("^TOP", "", node_label_clean))

    point_label_df <- node_df %>%
      dplyr::group_by(.data[[group_col]]) %>%
      dplyr::slice_max(order_by = Degree, n = top_n, with_ties = FALSE) %>%
      dplyr::ungroup()
  }
  list(data = point_label_df, column = point_label_col)
}

.ggnv_label_sizes <- function(data, node_label_size, node_label_size_range) {
  if (!is.character(node_label_size)) return(node_label_size)
  if (length(node_label_size) != 1L || is.na(node_label_size) ||
      !node_label_size %in% names(data)) {
    stop("`node_label_size` must name a numeric node column or be a fixed size.", call. = FALSE)
  }
  size <- data[[node_label_size]]
  if (!is.numeric(size) || !is.null(dim(size)) || any(!is.finite(size))) {
    stop("`node_label_size` requires a finite numeric node column.", call. = FALSE)
  }
  if (!is.numeric(node_label_size_range) || length(node_label_size_range) != 2L ||
      any(!is.finite(node_label_size_range)) || any(node_label_size_range < 0)) {
    stop("`node_label_size_range` must contain two finite non-negative sizes.", call. = FALSE)
  }
  scales::rescale(size, to = node_label_size_range)
}

# Size the entire vertex set before filtering to top-N labels. Suppressing
# text must never move a vertex or affect the corresponding density map.
.ggnv_node_label_layer <- function(node_df, node_label, group_by, size, size_range,
                                   family, check_overlap, ...) {
  labels <- .ggnv_node_labels(node_df, node_label, group_by)
  if (is.null(labels) || !nrow(labels$data)) return(NULL)
  sizes <- .ggnv_label_sizes(node_df, size, size_range)
  rows <- labels$data
  if (is.character(size)) {
    sizes <- sizes[match(rows$name, node_df$name)]
    if (check_overlap) {
      priority <- order(sizes, decreasing = TRUE)
      rows <- rows[priority, , drop = FALSE]
      sizes <- sizes[priority]
    }
  }
  label_col <- labels$column
  args <- list(
    data = rows, mapping = ggplot2::aes(x = x, y = y, label = .data[[label_col]]),
    size = sizes, check_overlap = check_overlap, show.legend = FALSE, ...
  )
  # An explicit empty family would override a later user-supplied theme.
  if (!is.null(family) && !identical(family, "")) args$family <- family
  do.call(ggplot2::geom_text, args)
}

# Anchor a title just above the uppermost member of each visible group.
.ggnv_above_labels <- function(d, by, pad, label, wrap) {
  group <- d[[by]]
  if (is.null(group)) stop("`group_by` must name a node column.", call. = FALSE)
  keep <- which(!is.na(group) & as.character(group) != "Others")
  rows <- split(keep, group[keep], drop = TRUE)
  tags <- d[vapply(rows, function(i) i[1L], integer(1)), by, drop = FALSE]
  if (!nrow(tags)) return(tags)
  tags$x <- vapply(rows, function(i) mean(d$x[i]), numeric(1))
  tags$y <- vapply(rows, function(i) max(d$y[i]), numeric(1))
  span <- vapply(rows, function(i) diff(range(d$y[i])), numeric(1))
  gap <- max(diff(range(d$x)), diff(range(d$y))) / 8
  tags$.ggnv_pad <- pad * pmax(span, gap)
  tags$y <- tags$y + tags$.ggnv_pad
  tags$.label_text <- label(tags[[by]])
  if (!is.null(wrap)) tags$.label_text <- stringr::str_wrap(tags$.label_text, width = wrap)
  if (!is.factor(tags[[by]]) && !is.character(tags[[by]])) {
    tags[[by]] <- factor(as.character(tags[[by]]), levels = .ggnv_class_order(group))
  }
  tags
}
