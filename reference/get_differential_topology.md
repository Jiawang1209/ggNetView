# Compare network topology across groups by permuting sample labels

Fit a network in each group and compare all target statistics from
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md).
Permute whole sample labels, keeping group sizes fixed. Each allocation
repeats preprocessing, association estimation, multiple testing, edge
selection, removal of isolates and topology analysis. For differences
between individual associations use
[`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md).

## Usage

``` r
get_differential_topology(
  mat,
  group_info,
  groups = NULL,
  transfrom.method = "none",
  r.threshold = 0.7,
  p.threshold = 0.05,
  method = "WGCNA",
  cor.method = "pearson",
  proc = "holm",
  module.method = "Fast_greedy",
  permutations = 999,
  topology.bootstrap = 100,
  topology.proc = "BH",
  topology.p.threshold = 0.05,
  seed = 1115,
  comparisons = NULL,
  block = NULL,
  paired = FALSE
)
```

## Arguments

- mat:

  Numeric matrix or data frame with uniquely named features in rows and
  samples in columns. Select a common feature set in advance.

- group_info:

  Data frame with unique `Sample` IDs and a `Group` column as in
  [`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md).
  Only samples listed in the selected groups are used. They are matched
  to `mat` by ID.

- groups:

  At least two group labels. Each contrast is the second group's
  statistic minus the first group's. If omitted, use the order of
  appearance in `group_info`. With more than two groups explicitly
  supply either `groups` or `comparisons`.

- transfrom.method:

  Transformation as in
  [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).
  Applied separately within each group for each allocation.

- r.threshold:

  Single absolute correlation cutoff for building all networks.

- p.threshold:

  Adjusted P value cutoff for selecting edges in each fit.

- method:

  Correlation backend, one of `"WGCNA"`, `"cor"` or `"Hmisc"`. With
  `"Hmisc"`, use Pearson or Spearman correlation.

- cor.method:

  Correlation method passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). Ranks for Spearman
  correlations are recomputed within each group at every draw.

- proc:

  Adjustment for edge P values **within each fitted network**.

- module.method:

  Character. Network community detection (module identification) method.
  Options include "Fast_greedy", "Walktrap", "Edge_betweenness", and
  "Spinglass".

- permutations:

  Positive number of random assignments. If this covers all possible
  assignments, enumerate each once, including the observed assignment.
  Otherwise sample independently with replacement and add one to both
  numerator and denominator of each permutation P value.

- topology.bootstrap:

  Nonnegative integer. Inner node-removal simulations per removal
  fraction and weighting, as in the `bootstrap` argument of
  [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md).
  Zero skips these simulations and returns missing robustness and
  `Stability` values. Independent of the outer draw count.

- topology.proc:

  Multiple-testing method for the permutation P values across topology
  metrics. The family includes all 24 target statistics, even if some
  are unavailable.

- topology.p.threshold:

  Adjusted topology P value cutoff for `significant`.

- seed:

  Integer seed. Each fit uses the same local seed for stochastic
  preprocessing and inner simulations, independently of label
  permutations.

- comparisons:

  With three or more selected groups, test the overall range and either
  all pairs (`"all"`, the default), just the pairs in a list such as
  `list(c("WT", "KO"), c("WT", "OE"))`, or no pairs (`"overall"`). In a
  list the order within each pair sets the direction.

- block:

  Optional name of a column of `group_info` identifying exchangeability
  blocks. Permutations preserve every block's group counts. Include this
  column explicitly for a restricted design.

- paired:

  If `TRUE`, require exactly one sample per selected group per block.
  Supply the subject ID column name to `block`. The test permutes
  condition labels within each subject.

## Value

For two groups, a list with a `topology` data frame in the original
metric order. `Topology` names the metric. `group1` and `group2` hold
its two observed values. `difference`, `p_value`, `p_adjusted`,
`significant` and `valid_permutations` give the comparison. The
remaining elements are `groups`, `sample_counts`, the matched
`group_info` and analysis `settings`.

With three or more groups the list contains `overall` (one test per
metric with the range in `statistic`), `estimates` (`value` by `Group`
and `Topology`), `comparisons` (ordered group pairs), `pairwise`
(corresponding two-group results for
[`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md)),
`groups`, `sample_counts`, `group_info` and `settings`. See
[`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md)
for the comparison options.

## Details

Use independent samples whose group labels are exchangeable under the
null, or supply `block` for exchangeability only within blocks. Use
`paired = TRUE` with a subject ID column in complete repeated designs.
The test preserves group counts in each block. It requires a connected
design with overlap for every requested pair. Trends, technical
replicates and nested sampling can violate within-block exchangeability.
Each group needs at least three samples (five for Hmisc). Different
cutoffs or preprocessing choices can change the result.

Each two-sided test compares the absolute observed difference with the
absolute differences after relabelling. If the permutation budget covers
all assignments, the exact tail includes the observed assignment. For
equal group sizes each complementary allocation contributes the same
absolute difference and is counted twice. Otherwise independent random
assignments are drawn with replacement and the P value is
`(exceedances + 1) / (valid_permutations + 1)`.

A metric is compared only where both groups give finite values.
Undefined observed differences and metrics with no usable permutations
have missing P values. Inspect the valid counts, particularly for sparse
networks. Node and edge counts are zero for empty graphs. As in
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md),
the two robustness metrics and their mean `Stability` depend on inner
node-removal simulations. Their budget is `topology.bootstrap`. Random
graph comparisons are omitted. Large networks can be expensive.

With three or more groups, use the overall range across all finite group
estimates. If any selected group's estimate is undefined, the
corresponding statistic is unavailable for that assignment. The
`topology.proc` adjustment is applied separately to the overall tests
and to all requested pairwise tests combined. Each pairwise test
permutes the two groups in that contrast only.

## See also

[`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md),
[`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md)

## Examples

``` r
data(otu_rare_relative)
data(otu_sample)
# Small budgets demonstrate the interface.
d <- get_differential_topology(
  otu_rare_relative[1:10, ], otu_sample, groups = c("WT", "KO"),
  r.threshold = 0.6, p.threshold = 0.05, proc = "none",
  cor.method = "spearman", permutations = 5, topology.bootstrap = 2
)
head(d$topology)
#>   Topology group1    group2  difference   p_value p_adjusted significant
#> 1     Node    5.0 7.0000000  2.00000000 0.5000000          1       FALSE
#> 2     Edge    4.0 8.0000000  4.00000000 0.3333333          1       FALSE
#> 3   Degree    1.6 2.2857143  0.68571429 0.5000000          1       FALSE
#> 4 Distance    1.0 1.2727273  0.27272727 0.5000000          1       FALSE
#> 5 Diameter    1.0 2.0000000  1.00000000 0.8333333          1       FALSE
#> 6  Density    0.4 0.3809524 -0.01904762 1.0000000          1       FALSE
#>   valid_permutations
#> 1                  5
#> 2                  5
#> 3                  5
#> 4                  5
#> 5                  5
#> 6                  5
ggnetview_differential(d, topology = c("Node", "Edge"))


multi <- get_differential_topology(
  otu_rare_relative[1:8, ], otu_sample, groups = c("WT", "KO", "OE"),
  comparisons = list(c("WT", "KO"), c("WT", "OE")),
  cor.method = "spearman", permutations = 3, topology.bootstrap = 0
)
head(multi$overall)
#>   Topology statistic p_value p_adjusted significant valid_permutations
#> 1     Node         2    0.25          1       FALSE                  3
#> 2     Edge         1    0.25          1       FALSE                  3
#> 3   Degree        NA      NA         NA          NA                  0
#> 4 Distance        NA      NA         NA          NA                  0
#> 5 Diameter        NA      NA         NA          NA                  0
#> 6  Density        NA      NA         NA          NA                  0
multi$comparisons
#>   group1 group2
#> 1     WT     KO
#> 2     WT     OE
```
