# Structural perturbation ("virtual attack") of a network

Repeatedly removes nodes from a network – at random, by targeted attack
on a centrality, or by knocking out a named module / node set –
recomputes a panel of connectivity-sensitive topology metrics after each
removal, and returns the resulting *perturbation curve* together with a
single-number robustness index (trapezoidal attack-curve area). This is
the structural ("type 1") virtual-perturbation analysis: it asks how the
network falls apart as nodes are progressively lost.

## Usage

``` r
get_network_perturbation(
  graph_obj = NULL,
  strategy = c("random", "targeted", "module", "manual", "group"),
  centrality = c("degree", "strength", "betweenness", "closeness", "eigenvector", "ivi"),
  target = NULL,
  module_col = "Modularity",
  fractions = seq(0.05, 1, by = 0.05),
  decreasing = TRUE,
  bootstrap = 100,
  seed = 123,
  plot = TRUE,
  graph_obj_list = NULL,
  group_by = NULL,
  null_model = c("none", "random", "degree", "abundance"),
  abundance_col = NULL,
  match_bins = 5L,
  adaptive = FALSE,
  return_graph = FALSE,
  keep_isolates = TRUE,
  update_centrality = TRUE,
  recompute_modules = FALSE,
  exclude = c("Unassigned", "Unclassified", "Unknown", "Others")
)
```

## Arguments

- graph_obj:

  A `tbl_graph` from any `build_graph_from_*()` constructor.

- strategy:

  Character. One of `"random"`, `"targeted"`, `"module"`, `"manual"`,
  `"group"`.

- centrality:

  Character. Used when `strategy = "targeted"`. One of `"degree"`,
  `"strength"`, `"betweenness"`, `"closeness"`, `"eigenvector"`,
  `"ivi"`. Betweenness and closeness use unweighted paths; eigenvector
  uses raw edge strengths. `"strength"` uses the `weight` edge
  attribute; `"ivi"` requires the `influential` package.

- target:

  Character vector. The module label(s) (when `strategy = "module"`) or
  node `name`s (when `strategy = "manual"`) to remove. For a group scan
  choose one or more levels, or `"all"` (also the default when target is
  NULL).

- module_col:

  Character (default `"Modularity"`). Node column holding module labels,
  used when `strategy = "module"`.

- fractions:

  Numeric vector in `(0, 1]`. Removal fractions for `"random"` /
  `"targeted"`. Default `seq(0.05, 1, by = 0.05)`. Node counts are
  rounded from `n * fraction`; the curve retains the requested fraction
  coordinates, including when zero nodes are removed.

- decreasing:

  Logical (default `TRUE`). For `"targeted"`, remove the most-central
  nodes first (`TRUE`) or least-central first (`FALSE`).

- bootstrap:

  Integer (default `100`). Number of random repetitions for
  `strategy = "random"` or a null model.

- seed:

  Integer (default `123`). Seed for the random strategy, so results are
  reproducible.

- plot:

  Logical (default `TRUE`). Attach a ready-made attack-curve ggplot of
  `LCC_fraction` (only for `"random"` / `"targeted"`).

- graph_obj_list:

  A uniquely named list of tbl_graph objects instead of `graph_obj`.
  Group scans use the union of labels. An absent level has missing
  outcomes and status `"absent"`, never zero effect.

- group_by:

  Node column for `strategy = "group"`, such as `"Family"`. In contrast,
  `"module"` removes the union of all requested levels at once.

- null_model:

  Optional random reference for non-random removals. `"random"` matches
  count, `"degree"` matches counts at each exact original total degree,
  and `"abundance"` matches abundance strata.

- abundance_col:

  Numeric nonnegative node column for abundance matching.

- match_bins:

  Number of empirical quantile bins for abundance matching. Tied values
  stay together and repeated boundaries are collapsed.

- adaptive:

  For targeted attacks, rerank the remaining vertices after each
  deletion instead of ranking once. Ties retain vertex order.

- return_graph:

  Return survivor graphs and records of removals.

- keep_isolates:

  Keep isolates in survivor graphs and their metrics. If FALSE, after a
  nonempty removal also drop all isolates. Fractions count deliberately
  selected vertices only. Adaptive ranks use only deliberate deletions
  so that each strategy has the same deletion budget.

- update_centrality:

  Refresh Degree, Strength and legacy Segree (if present) on the
  returned graph. Other annotations are retained.

- recompute_modules:

  Replace the returned module attributes with a fast-greedy partition.
  Default FALSE retains the original annotations. The Modularity metric
  always uses a new fit when defined.

- exclude:

  Labels to omit from automatic group scans (case-insensitive). Explicit
  targets override this filter. Missing labels are never targeted.

## Value

A list with:

- `curve`: long data frame (`strategy`, `fraction`, `metric`, `value`,
  and for random `value_sd` / `value_se`).

- `robustness_index`: data frame with `R_index`, the trapezoidal area
  under the `LCC_fraction` curve over the sampled fraction range,
  including the initial fraction zero. Partial grids and module/manual
  before/after comparisons are integrated only up to their last observed
  fraction, without extrapolation or normalization. This fraction-aware
  area differs from the discrete Schneider sum and the historical
  equal-weight mean of sampled values.

- `plot`: ggplot of the LCC attack curve, or `NULL`.

Group scans, lists, null models, adaptive attacks, isolate filtering and
graph returns also include `settings` and a long `topology` table.
`relative_loss` divides loss by the absolute baseline (NA at zero).
Matched results include `null_mean`, `null_sd`, `n_null`, `SES` (loss
minus null mean divided by null SD, missing at zero SD), `p_value` and
`FDR`. With `return_graph = TRUE`, `graph` is a tbl_graph for one
snapshot or a list named by target or fraction for multiple snapshots,
nested by network for list input. For random curves the snapshot
represents the first draw at that fraction, while the curve summarizes
all draws. `removed_nodes` and `removed_edges` retain IDs and
annotations. Node `reason` distinguishes selected from isolated.

## Details

The random strategy is the multi-metric generalisation of the
node-removal robustness already computed inside
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md);
the targeted / module / manual strategies answer "which nodes (or whole
modules) hold the network together?".

## Strategies

- `"random"`:

  Remove a random subset at each fraction, repeated `bootstrap` times;
  mean / sd / se are reported. Seeded for reproducibility.

- `"targeted"`:

  Rank nodes by `centrality` and remove them in order (most-central
  first by default). The classic intentional attack – usually far more
  damaging than random failure.

- `"module"`:

  Knock out every node whose `module_col` label is in `target`; reported
  as a before/after comparison.

- `"group"`:

  Remove each level of `group_by` separately from the intact graph. Use
  this for taxonomic ranks and functional guilds.

- `"manual"`:

  Knock out the exact node `name`s given in `target`; reported as a
  before/after comparison.

## Metrics tracked after each removal

- `LCC_fraction`:

  Size of the largest connected component as a fraction of the
  *original* node count (the main attack curve).

- `N_components`:

  Number of connected components.

- `Natural_connectivity`:

  `log(mean(exp(eigenvalues(A))))`; a spectral robustness measure that
  varies smoothly and does not jump discretely the way component counts
  do. For directed input, `A` is the unweighted undirected union
  projection: either arc creates one undirected edge, so the statistic
  is invariant to node order.

- `Efficiency`:

  Mean of `1 / shortest-path-distance`, using unweighted paths
  consistently before and after removal.

- `Mean_degree`, `Density`, `Transitivity_global`, `Modularity`:

  Standard summaries recomputed on the survivor subgraph. For directed
  input, modularity uses the same undirected projection as
  [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md),
  summing the strengths of reciprocal edges.

## Matched references

Reference sets are drawn without replacement within each stratum, from
the entire vertex set, including the observed set. Equivalent strata
counts share the same draws within a graph. Loss is before minus after.
The two-sided Monte Carlo P value is twice the smaller inclusive tail
probability with a plus-one correction, capped at one. BH adjustment
pools tested rows in this call. These are within-graph reference tests,
not tests of treatment differences. A fixed knockout integrates over
only its observed interval. Compare losses rather than areas across
different removal fractions.

## References

Albert R, Jeong H, Barabasi AL (2000). "Error and attack tolerance of
complex networks." *Nature* 406:378-382. Schneider CM et al. (2011).
"Mitigation of malicious attacks on networks." *PNAS* 108(10):3838-3841.

## See also

[`get_node_influence()`](https://jiawang1209.github.io/ggNetView/reference/get_node_influence.md)
for abundance-influence propagation;
[`press_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/press_perturbation.md)
for the press-perturbation approximation;
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
for static network-level metrics.

## Examples

``` r
toy <- igraph::make_ring(8)
igraph::V(toy)$name <- letters[1:8]
igraph::V(toy)$Family <- rep(c("A", "B"), 4)
g <- tidygraph::as_tbl_graph(toy)
scan <- get_network_perturbation(g, "group", group_by = "Family",
  target = "all", null_model = "degree", bootstrap = 19, return_graph = TRUE)
scan$graph$A
#> # A tbl_graph: 4 nodes and 0 edges
#> #
#> # An unrooted forest with 4 trees
#> #
#> # Node Data: 4 × 4 (active)
#>   name  Family Degree Strength
#>   <chr> <chr>   <dbl>    <dbl>
#> 1 b     B           0        0
#> 2 d     B           0        0
#> 3 f     B           0        0
#> 4 h     B           0        0
#> #
#> # Edge Data: 0 × 2
#> # ℹ 2 variables: from <int>, to <int>
ggnetview_perturbation_heatmap(scan)

targeted <- get_network_perturbation(g, "targeted", adaptive = TRUE)
get_network_critical_point(targeted)
#>   network strategy   target       metric    method baseline cutoff
#> 1 network targeted targeted LCC_fraction threshold        1    0.5
#>   previous_fraction fraction value status
#> 1               0.3     0.35 0.375     ok
# \donttest{
data(ppi_example)
obj <- build_graph_from_df(
  df              = ppi_example$ppi,
  node_annotation = ppi_example$annotation
)
res <- get_network_perturbation(obj, strategy = "targeted",
                                centrality = "degree")
head(res$curve)
#>   strategy fraction               metric       value value_sd value_se
#> 1 targeted        0         LCC_fraction  0.02000000       NA       NA
#> 2 targeted        0         N_components 50.00000000       NA       NA
#> 3 targeted        0 Natural_connectivity  0.43378083       NA       NA
#> 4 targeted        0           Efficiency  0.01010101       NA       NA
#> 5 targeted        0          Mean_degree  1.00000000       NA       NA
#> 6 targeted        0              Density  0.01010101       NA       NA
res$robustness_index
#>   strategy R_index
#> 1 targeted   0.016
# }
```
