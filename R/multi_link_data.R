# Respect the requested comparison order: it determines the positions of
# unnamed link styles. Reversed pairs count as duplicates.
.ggnv_link_pairs <- function(groups, comparisons, requested) {
  empty <- matrix(character(), nrow = 2L, ncol = 0L)
  if (!isTRUE(comparisons) || length(groups) < 2L) return(empty)
  if (is.null(requested)) return(utils::combn(groups, 2L))
  if (!is.list(requested)) {
    stop("`comparisons_groups` must be a list, e.g. list(c('WT', 'OE'), c('WT', 'KO')).")
  }
  pairs <- list()
  seen <- character()
  for (pair in requested) {
    if (!is.character(pair) || length(pair) != 2L) {
      stop("Each element of `comparisons_groups` must be a character vector of length 2 (e.g. c('WT', 'OE')).")
    }
    if (!all(pair %in% groups)) {
      warning(sprintf("Skipping comparison c('%s', '%s'): group(s) not in data.", pair[1], pair[2]))
      next
    }
    key <- paste(sort(pair), collapse = "_")
    if (key %in% seen) {
      warning(sprintf("Skipping duplicate comparison c('%s', '%s').", pair[1], pair[2]))
      next
    }
    seen <- c(seen, key)
    pairs[[length(pairs) + 1L]] <- matrix(pair, nrow = 2L)
  }
  if (length(pairs)) do.call(cbind, pairs) else empty
}

# The significance test always sees the full graph, including nodes omitted
# from the plot. Keep the group IDs separate because they can contain "_".
.ggnv_link_tests <- function(membership, pairs, level, sig_by) {
  if (!ncol(pairs) || !level %in% c("module", "nodeinmodule", "module&node", "module&node2")) {
    return(tibble::tibble(
      modA = character(), modB = character(), overlap = integer(),
      sizeA = integer(), sizeB = integer(), overlap_coef = numeric(),
      pvalue = numeric(), FDR = numeric(), Group = character(),
      GroupA = character(), GroupB = character()
    ))
  }
  tests <- list()
  for (i in seq_len(ncol(pairs))) {
    a <- pairs[1L, i]
    b <- pairs[2L, i]
    key <- paste(a, "to", b, sep = "_")
    tests[[key]] <- compare_modules_by_overlap(
      dplyr::transmute(membership[[a]], name, Modularity, Group = !!a),
      dplyr::transmute(membership[[b]], name, Modularity, Group = !!b)
    ) %>% dplyr::mutate(Group = key, GroupA = a, GroupB = b)
  }
  do.call(rbind, tests) %>% dplyr::filter(.data[[sig_by]] < 0.05)
}

.ggnv_node_links <- function(nodes, a, b, mod_a = NULL, mod_b = NULL) {
  left <- nodes[[a]]
  right <- nodes[[b]]
  level <- "node"
  if (!is.null(mod_a)) {
    level <- "nodeinmodule"
    left <- dplyr::filter(left, as.character(Modularity) == !!as.character(mod_a))
    right <- dplyr::filter(right, as.character(Modularity) == !!as.character(mod_b))
  }
  dplyr::inner_join(dplyr::select(left, name, x, y), dplyr::select(right, name, x, y),
                    by = "name", suffix = c("_A", "_B")) %>%
    dplyr::transmute(link_level = level, group_a = a, group_b = b,
                     source = as.character(name), target = as.character(name),
                     x = x_A, y = y_A, xend = x_B, yend = y_B)
}

.ggnv_module_links <- function(matches, centers) {
  a <- centers[[unique(matches$GroupA)]]
  b <- centers[[unique(matches$GroupB)]]
  from <- match(as.character(matches$modA), a$Modularity)
  to <- match(as.character(matches$modB), b$Modularity)
  # Match the compact row names of the original joins; pair labels from
  # rbind() must not leak into the public table or the drawing layers.
  rownames(matches) <- NULL
  dplyr::transmute(matches, link_level = "module", group_a = GroupA, group_b = GroupB,
                   source = as.character(.data$modA), target = as.character(.data$modB),
                   x = a$x[from], y = a$y[from], xend = b$x[to], yend = b$y[to])
}

# Each batch corresponds to one style index. All node pairs consume an
# index, but node-in-module comparisons only count nonempty intersections.
.ggnv_link_batches <- function(graph_info, pairs, matches, level) {
  nodes <- lapply(graph_info, "[[", "ggplot_node_df")
  by_node <- by_module <- list()
  if (level %in% c("node", "module&node", "module&node2")) {
    by_node <- lapply(seq_len(ncol(pairs)), function(i) {
      .ggnv_node_links(nodes, pairs[1L, i], pairs[2L, i])
    })
  } else if (level == "nodeinmodule") {
    by_node <- lapply(seq_len(nrow(matches)), function(i) {
      .ggnv_node_links(nodes, matches$GroupA[i], matches$GroupB[i],
                       matches$modA[i], matches$modB[i])
    })
    by_node <- Filter(function(x) nrow(x) > 0L, by_node)
  }
  if (nrow(matches)) {
    groups <- unique(c(matches$GroupA, matches$GroupB))
    centers <- lapply(nodes[groups], function(d) {
      d %>%
        dplyr::group_by(Modularity = as.character(Modularity)) %>%
        dplyr::summarise(x = mean(x), y = mean(y), .groups = "drop")
    })
    # Historically module styles follow table()'s ordering of group pairs.
    by_module <- lapply(names(table(matches$Group)), function(key) {
      .ggnv_module_links(dplyr::filter(matches, Group == key), centers)
    })
  }
  list(node = by_node, module = by_module)
}

.ggnv_link_info <- function(batches) {
  empty <- tibble::tibble(
    link_level = character(), group_a = character(), group_b = character(),
    source = character(), target = character(), x = numeric(), y = numeric(),
    xend = numeric(), yend = numeric()
  )
  dplyr::bind_rows(c(list(empty), batches$node, batches$module))
}
