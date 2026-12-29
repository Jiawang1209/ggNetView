# Estimate network stability by resampling independent samples

Rebuild a correlation network on each draw of sample columns. Use the
same input and filters as for
[`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).
The full graph supplies reference degrees, ranks, modules and
correlations. Every draw repeats the transformation, estimation, P-value
adjustment, filtering and community detection. For a scan on fixed
samples, see
[`get_network_sensitivity()`](https://jiawang1209.github.io/ggNetView/reference/get_network_sensitivity.md).
For node removal, see
[`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md).

## Usage

``` r
get_network_stability(
  mat,
  transfrom.method = "none",
  r.threshold = 0.7,
  p.threshold = 0.05,
  method = "WGCNA",
  cor.method = "pearson",
  proc = "holm",
  module.method = "Fast_greedy",
  bootstrap = 100,
  replace = FALSE,
  fraction = if (replace) 1 else 0.8,
  seed = 1115,
  topology = FALSE,
  topology.bootstrap = 100,
  conf.level = 0.95
)
```

## Arguments

- mat:

  Numeric matrix or data frame with features in rows and samples in
  columns. Both dimensions need unique, non-empty names. Values must be
  finite. Estimating correlations needs at least three samples (five for
  `Hmisc`).

- transfrom.method:

  Character. Data transformation methods applied before correlation
  analysis. Options include: "none" (raw data), "scale" (z-score
  standardization), "center" (mean centering only), "log2" (log2
  transfrom), "log10" (log10 transfrom), "ln" (natural transfrom ),
  "rrarefy" (random rarefaction using
  [`vegan::rrarefy`](https://vegandevs.github.io/vegan/reference/rarefy.html)),
  "rrarefy_relative" (rarefy then convert to relative abundance).

- r.threshold:

  One absolute correlation cutoff in `[0, 1]`.

- p.threshold:

  Numeric. Significance threshold for correlations; edges are kept only
  if p \< p.threshold.

- method:

  Correlation backend, one of `"WGCNA"`, `"cor"` or `"Hmisc"`. With
  `"Hmisc"`, use Pearson or Spearman correlation.

- cor.method:

  Character. Correlation analysis method. Options include "pearson",
  "kendall", and "spearman".

- proc:

  Character. Correlation p-value adjustment methods. Options include:
  "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", and
  "none".

- module.method:

  Character. Network community detection (module identification) method.
  Options include "Fast_greedy", "Walktrap", "Edge_betweenness", and
  "Spinglass".

- bootstrap:

  Positive integer giving the number of draws.

- replace:

  If `FALSE` (default), subsample without replacement. Use `TRUE` for an
  ordinary sample bootstrap.

- fraction:

  Proportion of columns to draw, rounded down. Defaults to 0.8 for
  subsampling and 1 with replacement.

- seed:

  Integer (default = 1115). Random seed for reproducibility.

- topology:

  Compute the
  [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
  target statistics on the full network and every draw. Off by default
  to preserve cost and the original result structure.

- topology.bootstrap:

  Nonnegative integer. Inner node-removal simulations per removal
  fraction and weighting, as in the `bootstrap` argument of
  [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md).
  Zero skips these simulations and returns missing robustness and
  `Stability` values. Independent of the outer draw count.

- conf.level:

  Central fraction of finite topology values to report. These are
  empirical resampling ranges, not confidence intervals for population
  parameters.

## Value

A list with the following elements.

- `summary`: size, connectivity, module and hub statistics per draw.
  Empty graphs have zero nodes, edges, components and modules.

- `reference`: the same summary on all samples.

- `edge_info`: full-sample statistics for all input pairs. The fraction
  `selection_frequency = n_selected / n_valid` uses draws with a finite
  correlation and adjusted P-value. A constant feature or fewer than
  three distinct sample IDs gives no valid estimate. `sign_consistency`
  is the proportion of selected draws with the more frequent sign.
  `module_frequency = n_same_module / n_comparable` uses draws where
  both endpoints remain in the network. Membership is compared within
  each draw, independently of module numbering. A zero denominator gives
  `NA` for each of these fractions.

- `node_info`: reference degree, rank and module, presence frequency
  over all draws and median degree (absent nodes contribute zero).
  Degree ranks are conditional on presence. `rank_lower`, `rank_median`
  and `rank_upper` are the empirical 2.5th, 50th and 97.5th percentiles.
  Ties receive the smallest rank.

- `sample_index`: original column indices, one column per draw.

- `settings`: correlation, filtering and sampling arguments.

- With `topology = TRUE`, `topology` reports `Topology`,
  `Target_network`, `mean`, `sd`, `lower`, `upper` and `n_valid`.
  Summaries use only finite draws per metric. With fewer than two valid
  draws the spread and interval are missing. `topology_draws` has one
  row per replicate, aligned with `sample_index` and `summary`.

## Details

The graph and transformed abundances from each fit supply its topology.
Computation follows
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md),
including Fast-greedy modularity and the original `Stability` indicator
(mean of both robustness scores). The inner simulations start from the
specified seed, or from the state immediately after rarefaction when
used. Random graph comparisons are omitted. Computing all metrics,
especially repeated node deletion, can be expensive for large networks.

This procedure assumes independent columns. Repeated measurements or
blocked designs require resampling at the independent experimental unit.
Selection frequencies describe this analysis pipeline and do not test an
association. In particular, the filter on bootstrap draws treats
repeated columns as draws of the same observation.

The pair tables require storage quadratic in the number of features. No
per-draw pair tables are retained. Select the features of interest
before fitting large networks.

## See also

[`get_differential_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_topology.md),
[`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md)

## Examples

``` r
data(otu_rare_relative)
stable <- get_network_stability(
  mat = otu_rare_relative[1:30, ], r.threshold = 0.6,
  cor.method = "spearman", proc = "BH", bootstrap = 5, seed = 1115
)
head(stable$edge_info)
#>    from    to correlation    p_value p_adjusted selected n_valid n_selected
#> 1 ASV_1 ASV_2 -0.46336429 0.05278586  0.3512039    FALSE       5          0
#> 2 ASV_1 ASV_3  0.11874034 0.63887498  0.8633120    FALSE       5          0
#> 3 ASV_1 ASV_4  0.06088751 0.81032990  0.9630970    FALSE       5          0
#> 4 ASV_1 ASV_6 -0.27966976 0.26102648  0.5876846    FALSE       5          0
#> 5 ASV_1 ASV_8  0.38080495 0.11898434  0.4610757    FALSE       5          0
#> 6 ASV_1 ASV_7 -0.07946336 0.75395619  0.9397448    FALSE       5          0
#>   selection_frequency n_positive sign_consistency n_comparable n_same_module
#> 1                   0          0               NA            0             0
#> 2                   0          0               NA            0             0
#> 3                   0          0               NA            0             0
#> 4                   0          0               NA            0             0
#> 5                   0          0               NA            0             0
#> 6                   0          0               NA            0             0
#>   module_frequency
#> 1               NA
#> 2               NA
#> 3               NA
#> 4               NA
#> 5               NA
#> 6               NA
ggnetview_stability(stable)
```
