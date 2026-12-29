#' Separate edge changes among shared nodes from node turnover
#'
#' Compare the observed connections of two or more networks by node name.
#' A gain or loss between shared nodes is classified as rewiring. A changed
#' edge involving an added or lost node is attributed to turnover. These
#' descriptions of filtered graphs do not test for differential associations.
#'
#' @inheritParams get_network_overlap
#'
#' @details
#' For each comparison from A to B let D be the number of edges in A plus
#' the number in B. The total Sorensen dissimilarity is the number of gained
#' and lost edges divided by D. The rewiring and turnover contributions use
#' the same denominator and sum to the total. In particular, the rewiring
#' contribution is not a dissimilarity normalized only over shared nodes.
#' All three quantities are missing when both graphs have no edges.
#'
#' Sign reversals are recorded separately on retained edges; they do not
#' increase the number of lost or gained edges. Directed graphs distinguish
#' incoming and outgoing connections to the same neighbour. Reversing a
#' single arc therefore loses one connection and gains one at each endpoint.
#'
#' @returns A list containing:
#' * `summary`: a row per pair with counts of retained, gained and lost
#'   edges, `signed_shared` (retained edges with both signs known),
#'   `sign_flips`, and `beta_total`, `beta_rewiring` and `beta_turnover`.
#' * `node_info`: one row per node and comparison. `status` is shared,
#'   gained or lost. `neighbor_jaccard` is the retained fraction of all
#'   incident connections seen in either network. `rewiring` is the
#'   fraction changed among connections with both endpoints shared.
#'   Both ratios are missing for absent nodes and for empty denominators.
#' * `edge_info`: endpoint IDs, signs, edge status (retained, gained or lost),
#'   `change` (retained, rewiring or turnover), and `sign_flip` (missing
#'   unless both signs are known) for each pairwise union.
#' * `settings`: group order, reference and directedness.
#'
#' @seealso [get_network_overlap()] for sign conventions and extracted graphs,
#'   [get_differential_network()] for testing differences using sample data.
#' @md
#' @export
#' @examples
#' a <- build_graph_from_df(data.frame(from = c("A", "B"), to = c("B", "C")))
#' b <- build_graph_from_df(data.frame(from = c("A", "C", "B"), to = c("B", "A", "D")))
#' x <- get_network_rewiring(list(CK = a, N = b))
#' x$summary
#' x$node_info
get_network_rewiring <- function(graph_obj_list, reference = NULL) {
  index <- .ggnv_overlap_index(graph_obj_list, reference)
  comparisons <- lapply(seq_len(nrow(index$pairs)), function(i) {
    .ggnv_rewiring_pair(index, index$pairs$group_a[i], index$pairs$group_b[i])
  })
  bind <- function(field) do.call(rbind, lapply(comparisons, "[[", field))
  list(summary = bind("summary"), node_info = bind("node_info"),
       edge_info = bind("edge_info"), settings = index$settings)
}

.ggnv_rewiring_pair <- function(index, a, b) {
  ids <- index$ids
  in_a <- unname(index$node_presence[, a])
  in_b <- unname(index$node_presence[, b])
  shared <- in_a & in_b
  from <- index$from
  to <- index$to
  eligible <- shared[from] & shared[to]
  ea <- index$edge_presence[, a]
  eb <- index$edge_presence[, b]
  kept <- ea & eb
  changed <- xor(ea, eb)
  gained <- eb & !ea
  lost <- ea & !eb
  flip <- index$edge_sign[, a] != index$edge_sign[, b]
  d <- sum(ea) + sum(eb)
  summary <- data.frame(
    group_a = a, group_b = b, shared_nodes = sum(shared),
    retained = sum(kept), gained = sum(gained), lost = sum(lost),
    signed_shared = sum(!is.na(flip)), sign_flips = sum(flip, na.rm = TRUE),
    beta_total = .ggnv_overlap_ratio(sum(changed), d),
    beta_rewiring = .ggnv_overlap_ratio(sum(changed & eligible), d),
    beta_turnover = .ggnv_overlap_ratio(sum(changed & !eligible), d)
  )
  # Count both ends once. For directed graphs this keeps reciprocal arcs
  # distinct and agrees with total degree, including for isolated vertices.
  incident <- function(mask) tabulate(c(from[mask], to[mask]), nbins = length(ids))
  retained <- incident(kept)
  plus <- incident(gained)
  minus <- incident(lost)
  rewired <- incident(changed & eligible)
  degree_a <- retained + minus
  degree_b <- retained + plus
  degree_a[!in_a] <- NA_integer_
  degree_b[!in_b] <- NA_integer_
  jaccard <- .ggnv_overlap_ratio(retained, retained + plus + minus)
  jaccard[!shared] <- NA_real_

  status <- function(left, right, common) {
    out <- rep(common, length(left))
    out[!left] <- "gained"
    out[!right] <- "lost"
    out
  }
  nodes <- data.frame(name = ids, status = status(in_a, in_b, "shared"),
                      degree_a = degree_a, degree_b = degree_b, retained = retained,
                      gained = plus, lost = minus, signed_shared = incident(!is.na(flip)),
                      sign_flips = incident(flip %in% TRUE), neighbor_jaccard = jaccard,
                      rewiring = .ggnv_overlap_ratio(rewired, retained + rewired))
  change <- rep("retained", length(kept))
  change[changed & eligible] <- "rewiring"
  change[changed & !eligible] <- "turnover"
  edges <- data.frame(from = ids[from], to = ids[to], status = status(ea, eb, "retained"),
                      sign_a = index$edge_sign[, a], sign_b = index$edge_sign[, b],
                      change = change, sign_flip = flip)
  label <- function(x, include) {
    d <- x[include, , drop = FALSE]
    data.frame(group_a = rep(a, nrow(d)), group_b = rep(b, nrow(d)), d, row.names = NULL)
  }
  list(summary = summary, node_info = label(nodes, in_a | in_b),
       edge_info = label(edges, ea | eb))
}
