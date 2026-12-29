# Cache graph-specific quantities once, with or without shared nodes.
.ggnv_module_profile <- function(graph, module_col, hub_col) {
  ids <- as.character(igraph::vertex_attr(graph, "name"))
  module <- .ggnv_tracking_labels(graph, module_col, "module_col")
  labels <- unique(module)
  index <- match(module, labels)
  size <- tabulate(index, nbins = length(labels))
  edges <- igraph::as_edgelist(graph, names = FALSE)
  inside <- index[edges[, 1L]] == index[edges[, 2L]]
  internal <- edges[inside, , drop = FALSE]
  n_edges <- tabulate(index[internal[, 1L]], nbins = length(labels))
  possible <- as.double(size) * (size - 1)
  if (!igraph::is_directed(graph)) possible <- possible / 2
  density <- ifelse(possible > 0, n_edges / possible, NA_real_)
  if (is.null(hub_col)) {
    degree <- tabulate(internal, nbins = length(ids))
    hub <- degree > 0 & degree == stats::ave(degree, index, FUN = max)
  } else {
    hub <- if (length(ids)) .ggnv_position_column(graph, hub_col, "hub_col") else logical()
    if (!is.logical(hub)) stop("`hub_col` must contain TRUE or FALSE.", call. = FALSE)
  }
  hubs <- tabulate(index[hub], nbins = length(labels))
  list(nodes = data.frame(name = ids, Modularity = module, hub = hub),
       modules = data.frame(module = labels, n_nodes = size, n_edges = n_edges,
                            density = as.numeric(density), n_hubs = hubs))
}

# Test only labels represented in the common universe. Full module totals
# below still count vertices present in only one of the two graphs.
.ggnv_module_overlap <- function(a, b, common, min_overlap, min_shared, alpha, include_others) {
  x <- a$nodes[match(common, a$nodes$name), , drop = FALSE]
  y <- b$nodes[match(common, b$nodes$name), , drop = FALSE]
  if (length(common)) {
    out <- compare_modules_by_overlap(x, y)
    out$modA <- as.character(out$modA)
    out$modB <- as.character(out$modB)
  } else {
    out <- data.frame(modA = character(), modB = character(), overlap = integer(),
                      sizeA = integer(), sizeB = integer(), overlap_coef = numeric(),
                      pvalue = numeric(), FDR = numeric())
  }
  if (!include_others) {
    out <- out[out$modA != "Others" & out$modB != "Others", , drop = FALSE]
  }
  left <- a$modules[match(out$modA, a$modules$module), , drop = FALSE]
  right <- b$modules[match(out$modB, b$modules$module), , drop = FALSE]
  out$full_size_a <- left$n_nodes
  out$full_size_b <- right$n_nodes
  out$retention_a <- out$overlap / left$n_nodes
  out$retention_b <- out$overlap / right$n_nodes
  out$density_a <- left$density
  out$density_b <- right$density
  out$delta_density <- out$density_b - out$density_a
  out$hubs_a <- left$n_hubs
  out$hubs_b <- right$n_hubs
  both <- which(x$hub & y$hub)
  out$retained_hubs <- vapply(seq_len(nrow(out)), function(i) {
    sum(x$Modularity[both] == out$modA[i] & y$Modularity[both] == out$modB[i])
  }, integer(1))
  out$hub_retention <- out$retained_hubs / out$hubs_a
  out$hub_retention[out$hubs_a == 0L] <- NA_real_
  out$matched <- out$overlap >= min_shared & out$overlap_coef >= min_overlap
  if (!is.null(alpha)) out$matched <- out$matched & out$FDR <= alpha
  out
}

# A component of the bipartite module-match graph defines a single event.
# Offsetting B's indices keeps modules with identical labels distinct.
.ggnv_module_events <- function(a, b, common, overlap, include_others) {
  side <- function(profile, id) {
    d <- profile$modules
    d$side <- rep(id, nrow(d))
    members <- profile$nodes$Modularity[profile$nodes$name %in% common]
    d$n_shared <- tabulate(match(members, d$module), nbins = nrow(d))
    if (!include_others) d <- d[d$module != "Others", , drop = FALSE]
    d
  }
  left <- side(a, "A")
  right <- side(b, "B")
  d <- rbind(left, right)
  matched <- overlap[overlap$matched, , drop = FALSE]
  links <- cbind(match(matched$modA, left$module),
                 nrow(left) + match(matched$modB, right$module))
  g <- igraph::make_empty_graph(nrow(d), directed = FALSE)
  if (nrow(links)) g <- igraph::add_edges(g, as.vector(t(links)))
  components <- igraph::components(g)
  id <- components$membership
  na <- tabulate(id[d$side == "A"], nbins = components$no)[id]
  nb <- tabulate(id[d$side == "B"], nbins = components$no)[id]
  d$n_matches <- igraph::degree(g)
  d$event_id <- id
  d$status <- rep("unmatched", nrow(d))
  d$status[d$n_shared == 0L & d$side == "A"] <- "disappeared"
  d$status[d$n_shared == 0L & d$side == "B"] <- "emerged"
  d$status[na == 1L & nb == 1L] <- "preserved"
  d$status[na == 1L & nb > 1L] <- "split"
  d$status[na > 1L & nb == 1L] <- "merged"
  d$status[na > 1L & nb > 1L] <- "reorganized"
  d
}

#' Compare module membership, internal density and hubs between graphs
#'
#' Compare modules by overlapping node IDs, allowing different labels in each
#' network. Report one-to-one matches, splits, merges and reorganizations.
#'
#' @inheritParams get_node_role_transition
#' @param module_col Node attribute holding nonmissing module labels.
#' @param min_overlap Minimum overlap divided by the smaller module size
#'   within the shared node universe. Must be in `[0, 1]`.
#' @param min_shared Minimum positive number of shared members for a match.
#' @param alpha Optional maximum BH-adjusted one-sided hypergeometric P value
#'   for a match. The default uses the two overlap thresholds alone.
#' @param hub_col Optional logical node column identifying hubs. By default all
#'   nodes tied for highest positive within-module degree are hubs. Directed
#'   graphs count incoming and outgoing internal edges.
#' @param include_others Include modules labelled `"Others"` in reported
#'   matches and events. They always remain in the background for testing.
#'
#' @details
#' For each graph pair, the membership test uses the node intersection.
#' Modules without any shared nodes have no overlap test. BH correction
#' covers every tested module pair in that graph pair, including zero
#' overlaps. A match must pass every requested threshold.
#'
#' Each connected component of the bipartite match graph defines one event.
#' One-to-one, one-to-many, many-to-one and many-to-many matches are called
#' `preserved`, `split`, `merged` and `reorganized`, respectively.
#' Modules with no members in the other graph are `disappeared` (A) or
#' `emerged` (B). Other modules without a match are `unmatched`.
#' These are descriptive classifications. A membership match does not test
#' whether the internal edges or hubs have been conserved.
#'
#' @returns A list with:
#' * `summary`: counts of distinct events for each graph pair.
#' * `module_info`: one row per module and pair, with graph side, total and
#'   shared node counts, internal edges, density, hub count, match count,
#'   event ID (local to the graph pair) and status.
#' * `overlap`: tested module pairs. `sizeA` and `sizeB` count members in
#'   the shared universe. `retention_a` and `retention_b` divide the overlap
#'   by the respective full module sizes. Densities use all module members
#'   and unweighted edges, with `delta_density` equal to B minus A.
#'   Singleton density is undefined. `hub_retention` is the proportion of
#'   A's hubs that are also hubs of B in this pair, or `NA` if A has none.
#' * `settings`: graph pairs and selection criteria.
#' @seealso [get_node_role_transition()], [ggNetView_multi_link()]
#' @md
#' @export
#' @examples
#' data(ppi_example)
#' g <- build_graph_from_df(ppi_example$ppi)
#' sub <- igraph::delete_vertices(g, 1)
#' m <- get_module_preservation(list(full = g, subset = sub))
#' m$summary
#' head(m$overlap)
get_module_preservation <- function(graph_obj_list, reference = NULL,
                                    module_col = "Modularity", min_overlap = 0.5,
                                    min_shared = 1L, alpha = NULL, hub_col = NULL,
                                    comparisons = c("all", "adjacent"),
                                    include_others = FALSE) {
  comparisons <- match.arg(comparisons)
  graphs <- .ggnv_comparison_graphs(graph_obj_list)
  pairs <- .ggnv_tracking_pairs(names(graphs), reference, comparisons)
  .ggnv_layout_flag(include_others, "include_others")
  .ggnv_layout_number(min_overlap, "min_overlap")
  .ggnv_layout_number(min_shared, "min_shared", positive = TRUE)
  if (min_overlap > 1) stop("`min_overlap` must be at most 1.", call. = FALSE)
  if (min_shared != floor(min_shared)) {
    stop("`min_shared` must be a positive integer.", call. = FALSE)
  }
  if (!is.null(alpha)) {
    .ggnv_layout_number(alpha, "alpha")
    if (alpha > 1) stop("`alpha` must be at most 1.", call. = FALSE)
  }
  profiles <- lapply(graphs, .ggnv_module_profile, module_col = module_col, hub_col = hub_col)
  results <- lapply(seq_len(nrow(pairs)), function(i) {
    pair <- pairs[i, , drop = FALSE]
    a <- profiles[[pair$group_a]]
    b <- profiles[[pair$group_b]]
    common <- intersect(a$nodes$name, b$nodes$name)
    overlaps <- .ggnv_module_overlap(a, b, common, min_overlap, min_shared, alpha, include_others)
    modules <- .ggnv_module_events(a, b, common, overlaps, include_others)
    events <- modules$status[!duplicated(modules$event_id)]
    summary <- data.frame(pair, n_common = length(common),
                          preserved = sum(events == "preserved"),
                          split = sum(events == "split"), merged = sum(events == "merged"),
                          reorganized = sum(events == "reorganized"),
                          disappeared = sum(events == "disappeared"),
                          emerged = sum(events == "emerged"),
                          unmatched = sum(events == "unmatched"))
    tag <- function(d) data.frame(pair[rep(1L, nrow(d)), ], d, row.names = NULL)
    list(summary = summary, module_info = tag(modules), overlap = tag(overlaps))
  })
  collect <- function(key) dplyr::bind_rows(lapply(results, "[[", key))
  list(summary = collect("summary"), module_info = collect("module_info"),
       overlap = collect("overlap"),
       settings = list(pairs = pairs, reference = reference, comparisons = comparisons,
                       module_col = module_col, min_overlap = min_overlap, min_shared = min_shared,
                       alpha = alpha, hub_col = hub_col, include_others = include_others))
}
