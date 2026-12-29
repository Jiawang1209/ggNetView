# Create network topology in parallel

Generates a data frame containing network topology information from
either a pre-built graph object or directly from an adjacency matrix.

## Usage

``` r
get_network_topology_parallel(
  graph_obj = NULL,
  graph_obj_list = NULL,
  mat = NULL,
  graph_mat_list = NULL,
  transfrom.method = c("none", "scale", "center", "log2", "log10", "ln", "rrarefy",
    "rrarefy_relative"),
  r.threshold = 0.7,
  p.threshold = 0.05,
  method = c("WGCNA", "SpiecEasi", "SPARCC", "cor"),
  cor.method = c("pearson", "kendall", "spearman"),
  proc = c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"),
  SpiecEasi.method = c("mb", "glasso"),
  sparcc_R = 20,
  bootstrap = 100,
  parallel = FALSE,
  n_workers = NULL,
  seed = 1115
)
```

## Arguments

- graph_obj:

  An graph object from build_graph_from_mat or build_graph_from_df. The
  network object to be visualized.

- graph_obj_list:

  A list of graph objects. Optional alternative to `graph_obj`. Each
  element is analyzed separately.

- mat:

  Numeric Matrix (default = NULL) The matrix to build graph_obj

- graph_mat_list:

  A list of matrices corresponding to `graph_obj_list`. Optional. Each
  element is paired with the graph object at the same position and used
  for topology analysis separately.

- transfrom.method:

  Character. Data transformation methods applied before correlation
  analysis. Options include: "none" (raw data), "scale" (z-score
  standardization), "center" (mean centering only), "log2" (log2
  transfrom), "log10" (log10 transfrom), "ln" (natural transfrom ),
  "rrarefy" (random rarefaction using
  [`vegan::rrarefy`](https://vegandevs.github.io/vegan/reference/rarefy.html)),
  "rrarefy_relative" (rarefy then convert to relative abundance).

- r.threshold:

  Numeric. Correlation coefficient threshold; edges are kept only if
  \|r\| \>= r.threshold.

- p.threshold:

  Numeric. Significance threshold for correlations; edges are kept only
  if p \< p.threshold.

- method:

  Character. Relationship analysis methods. Options include: "WGCNA",
  "SpiecEasi", "SPARCC" and "cor".

- cor.method:

  Character. Correlation analysis method. Options include "pearson",
  "kendall", and "spearman".

- proc:

  Character. Correlation p-value adjustment methods. Options include:
  "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", and
  "none".

- SpiecEasi.method:

  Character. Inverse-covariance estimation method passed to SpiecEasi
  when `method = "SpiecEasi"`. One of `"mb"` (Meinshausen-Buehlmann,
  default) or `"glasso"`.

- sparcc_R:

  Integer. Number of bootstrap/permutation replicates for SparCC
  p-values (when `method = "SPARCC"`). Default 20.

- bootstrap:

  Numeric (default = 100). Number of bootstrap iterations for stability
  analysis Zero disables robustness and random-network simulations;
  unavailable estimates are returned as missing. Random graphs retain
  the target's directedness. Directed modularity uses an undirected
  projection with reciprocal strengths summed; other metrics retain
  their stated conventions.

- parallel:

  Logical (default = FALSE). Whether to enable parallel computation.

- n_workers:

  Integer (default = NULL) Number of parallel workers to use when
  `parallel = TRUE`

- seed:

  Integer (default = 1115). Random seed for reproducibility.

## Value

A list containing topology output and robustness output for a single
network. When `graph_obj_list` is provided, returns a named list of such
results.

## Details

Shortest-path summaries (distance, diameter, betweenness, closeness,
efficiency and efficiency-derived vulnerability/information centrality)
use unweighted paths for both target and random networks. Association
strengths are not treated as path lengths. Spectral and community
summaries retain their existing strength-weight conventions.

## Reproducibility note

For a given `seed`, this function returns bit-for-bit identical results
to the serial
[`get_network_topology`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md),
to itself with `parallel = FALSE`, and to itself for any number of
`n_workers`. Both functions draw the random-network baseline (the
`Random_nerwork` column) through
`future.apply::future_lapply(..., future.seed = TRUE)`, which assigns
each iteration its own L'Ecuyer-CMRG stream independently of the
backend, so `parallel` and `n_workers` are purely performance switches
and never change the numbers reported.

## Examples

``` r
if (FALSE) { # \dontrun{
data(ppi_example)
obj <- build_graph_from_df(
  df              = ppi_example$ppi,
  node_annotation = ppi_example$annotation
)
topo <- get_network_topology_parallel(
  graph_obj = obj,
  bootstrap = 20,
  parallel  = TRUE,
  n_workers = 2
)
head(topo$topology)
} # }
```
