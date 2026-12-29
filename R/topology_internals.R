#' Shared internal helpers for network topology
#'
#' Logic used identically by both \code{get_network_topology()} and
#' \code{get_network_topology_parallel()}. Kept in one place so fixes (e.g. NA
#' guards, cohesion definition) cannot drift between the serial and parallel
#' implementations.
#'
#' @keywords internal
#' @noRd
NULL

# Match build_graph_from_mat(): the magnitude cutoff is inclusive and the
# adjusted significance cutoff is strict, even when p.threshold is 1.
.ggnv_topology_correlations <- function(r, p, r.threshold, p.threshold) {
  diag(r) <- 0
  r[is.na(p) | is.na(r) | p >= p.threshold | abs(r) < r.threshold] <- 0
  r
}

# Fast-greedy needs undirected edges. Use the same strength projection for
# static topology and for every survivor graph in a perturbation curve.
.ggnv_community_graph <- function(ig) {
  if (!igraph::is_directed(ig)) return(ig)
  igraph::as_undirected(ig, mode = "collapse",
                        edge.attr.comb = list(weight = "sum", "ignore"))
}

#' Compute per-network cohesion (positive / negative).
#'
#' Mirrors the historical nested `.cohension_compute()`; `mat` (variables in
#' rows, samples in columns) is passed explicitly instead of being captured
#' from an enclosing scope.
#'
#' @param network.raw Numeric adjacency-like matrix (thresholded correlations).
#' @param mat The abundance matrix used to weight cohesion by mean relative
#'   abundance.
#' @return A list with `cohension_position` and `cohension_negative`.
#' @keywords internal
#' @noRd
.compute_cohension <- function(network.raw, mat) {
  # Thresholding can legitimately retain no correlations. Cohesion is
  # undefined in that case; preserve the unrelated static topology.
  if (is.null(network.raw) || length(network.raw) == 0L) {
    return(list(cohension_position = NA_real_, cohension_negative = NA_real_))
  }

  # Keep both sets of IDs as values. Passing them through tibble column
  # names would reject legal IDs such as "ASV", "..." or "..1". Preserve
  # the original row-major order for the subsequent means.
  long_table <- function(x, key, value) {
    x <- as.data.frame(x)
    out <- tibble::tibble(ASV = rep(rownames(x), each = ncol(x)),
                          id = rep(names(x), times = nrow(x)),
                          measurement = as.vector(t(x)))
    names(out)[2:3] <- c(key, value)
    out
  }

  ASV_Correlation <- long_table(network.raw, "ASV_to", "Correlation") %>%
    dplyr::filter(ASV != ASV_to) %>%
    dplyr::filter(Correlation != 0) %>%
    dplyr::group_by(ASV) %>%
    dplyr::mutate(r_pos_mean = mean(dplyr::if_else(Correlation > 0, Correlation, 0), na.rm = TRUE),
                  r_neg_mean = mean(dplyr::if_else(Correlation < 0, Correlation, 0), na.rm = TRUE),
                  t_total = mean(dplyr::if_else(Correlation < 0, abs(Correlation), abs(Correlation)), na.rm = TRUE)) %>%
    dplyr::ungroup()  %>%
    dplyr::distinct(ASV, .keep_all = TRUE) %>%
    dplyr::select(1, 4, 5, 6)

  relative_abundance_df <- long_table(mat, "Groups", "relative_abundance") %>%
    dplyr::group_by(ASV) %>%
    dplyr::summarise(mean_relative_abundance = mean(relative_abundance))

  ASV_cohensition <- ASV_Correlation %>%
    dplyr::left_join(relative_abundance_df, by = "ASV") %>%
    dplyr::mutate(positive_cohension = r_pos_mean * mean_relative_abundance,
                  negative_cohension = r_neg_mean * mean_relative_abundance,
                  total_cohension = t_total * mean_relative_abundance)

  # guard against `mean(numeric(0))` (which returns NaN with a warning)
  # when every per-ASV cohesion is exactly 0.
  .safe_mean <- function(x) if (length(x) == 0L) NA_real_ else mean(x)
  list(
    cohension_position = .safe_mean(ASV_cohensition$positive_cohension[ASV_cohensition$positive_cohension != 0]),
    cohension_negative = .safe_mean(ASV_cohensition$negative_cohension[ASV_cohensition$negative_cohension != 0])
  )
}
