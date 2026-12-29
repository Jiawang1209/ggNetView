# Edge statistics, stability and group comparisons

This workflow starts with a single association network. Inspect its
retained edges, vary the correlation cutoff and refit it on resampled
columns. A second example compares two groups with known sample labels.
The final section reuses one set of coordinates across networks.

## Inspect the evidence for an edge

Use the Nature Water data included in ggNetView. Compute relative
abundance using the full sample totals, then select the 100 features
with the highest mean relative abundance. Keep features in rows and
samples in columns.

``` r

library(ggNetView)
library(ggplot2)
data(otu_NatureWater)
counts <- as.matrix(otu_NatureWater)
stopifnot(all(colSums(counts) > 0))
rel <- sweep(counts, 2, colSums(counts), "/")
water <- rel[order(rowMeans(rel), decreasing = TRUE)[1:100], , drop = FALSE]
dim(water)
#> [1]  100 1186
```

Use the usual matrix builder and set `keep_stats = TRUE`. This preserves
the `tbl_graph` return type. The additional edge attributes are
available to ggNetView and through
[`get_info_from_graph()`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md).

``` r

build_water <- function(cutoff) {
  build_graph_from_mat(
    mat = water, transfrom.method = "none", method = "WGCNA",
    cor.method = "spearman", proc = "BH", r.threshold = cutoff,
    p.threshold = 0.05, module.method = "Fast_greedy",
    keep_stats = TRUE, seed = 1115
  )
}
g35 <- build_water(0.35)
info <- get_info_from_graph(g35)
info$settings[c("tested_pairs", "isolates")]
#> $tested_pairs
#> [1] 4950
#> 
#> $isolates
#> [1] "ASV11"  "ASV23"  "ASV50"  "ASV60"  "ASV65"  "ASV79"  "ASV72"  "ASV80" 
#> [9] "ASV104"
head(info$edge_info)
#> # A tibble: 6 × 8
#>   from  to    weight correlation corr_direction  p_value p_adjusted n_obs
#>   <chr> <chr>  <dbl>       <dbl> <chr>             <dbl>      <dbl> <int>
#> 1 ASV1  ASV20  0.367       0.367 Positive       4.48e-39   8.60e-38  1186
#> 2 ASV28 ASV1   0.375       0.375 Positive       7.37e-41   1.54e-39  1186
#> 3 ASV47 ASV1   0.475       0.475 Positive       7.40e-68   6.21e-66  1186
#> 4 ASV1  ASV51  0.402       0.402 Positive       2.76e-47   8.42e-46  1186
#> 5 ASV56 ASV1   0.476       0.476 Positive       5.71e-68   4.87e-66  1186
#> 6 ASV1  ASV62  0.377       0.377 Positive       2.25e-41   4.89e-40  1186
```

`n_obs` counts matched samples. `p_value` is the raw P value and
`p_adjusted` accounts for the eligible pairs before filtering. In this
example the adjustment covers 4,950 unordered pairs, including pairs
that will be absent from the plot. For two or more matrices, set
`edge_scope = "all"` to also include within-matrix pairs. SPIEC-EASI has
no pairwise P values and reports them as missing.

## Vary a threshold

Keep the data and the significance filter fixed. Each row describes a
network after removing isolates and assigning communities. Examine
`node_info` to follow individual nodes. Community numbers are local to
each fit.

``` r

scan <- get_network_sensitivity(
  mat = water, method = "WGCNA", cor.method = "spearman", proc = "BH",
  r.threshold = c(0.30, 0.35, 0.40, 0.45), p.threshold = 0.05
)
scan$summary
#>   r.threshold nodes edges modules components highest_degree highest_nodes
#> 1        0.30    96   545       5          1             31         ASV17
#> 2        0.35    91   309       5          1             19         ASV17
#> 3        0.40    80   165       8          1             11         ASV19
#> 4        0.45    68    82      12          5              7         ASV19
#>   n_valid
#> 1    4950
#> 2    4950
#> 3    4950
#> 4    4950
ggnetview_stability(scan, metric = "edges")
```

![](network-comparison_files/figure-html/threshold-scan-1.png)

``` r

ggnetview_stability(scan, metric = "rank", top_n = 2)
```

![](network-comparison_files/figure-html/hub-ranks-1.png)

ASV17 and ASV19 both lose neighbours between 0.35 and 0.40. ASV17 loses
more, so the two switch places at the top of the degree ranking. These
cutoffs illustrate sensitivity for this dataset.

## Resample the columns

Now hold the threshold fixed. Each fit uses a new subset of the original
samples. The example treats columns as independent units. Clustered,
paired or repeated measurements require a design that respects those
units. The short run below illustrates the interface. Use enough draws
to check convergence for an analysis.

``` r

st <- get_network_stability(
  mat = water, r.threshold = 0.35, p.threshold = 0.05,
  method = "WGCNA", cor.method = "spearman", proc = "BH",
  bootstrap = 5, fraction = 0.8, replace = FALSE, seed = 1115
)
head(subset(st$edge_info, selected,
            select = c(from, to, n_valid, n_selected, selection_frequency,
                       sign_consistency, module_frequency)))
#>    from    to n_valid n_selected selection_frequency sign_consistency
#> 20 ASV1 ASV20       5          5                   1                1
#> 31 ASV1 ASV28       5          5                   1                1
#> 47 ASV1 ASV47       5          5                   1                1
#> 50 ASV1 ASV51       5          5                   1                1
#> 56 ASV1 ASV56       5          5                   1                1
#> 57 ASV1 ASV62       5          5                   1                1
#>    module_frequency
#> 20              0.6
#> 31              0.6
#> 47              1.0
#> 50              0.2
#> 56              1.0
#> 57              0.0
ggnetview_stability(st, metric = "edges")
```

![](network-comparison_files/figure-html/sample-stability-1.png)

With `replace = TRUE` the default draw size is the original sample size.
Selection frequency uses draws with a valid estimate. Sign consistency
uses selected draws. Module frequency measures how often the two nodes
share a community when both are present. Missing denominators give `NA`.
None of these frequencies is a P value. Use
`ggnetview_stability(st, metric = "rank")` for rank intervals
conditional on node presence.

## Compare two independent groups

Use `otu_sample` to match the columns of `otu_rare_relative` to their
groups. Choose features by pooled mean abundance before inspecting group
differences. The contrast is the second group minus the first.

``` r

data(otu_rare_relative)
data(otu_sample)
samples <- otu_sample$Sample[otu_sample$Group %in% c("WT", "KO")]
m <- as.matrix(otu_rare_relative[, samples, drop = FALSE])
m <- m[order(rowMeans(m), decreasing = TRUE)[1:20], , drop = FALSE]
d <- get_differential_network(
  mat = m, group_info = otu_sample, groups = c("WT", "KO"),
  cor.method = "spearman", proc = "BH", p.threshold = 0.05,
  permutations = 999, bootstrap = 199, seed = 1115
)
d$sample_counts
#> WT KO 
#>  6  6
d$settings[c("permutation_type", "permutations")]
#> $permutation_type
#> [1] "exact"
#> 
#> $permutations
#> [1] 924
sum(d$edge_info$significant, na.rm = TRUE)
#> [1] 0
ggnetview_differential(d, top_n = 3)
```

![](network-comparison_files/figure-html/differential-test-1.png)

The permutation test assumes that sample labels are exchangeable under
the null. There are six samples per group, so the requested budget
covers all 924 possible assignments. Among 190 pairs, none passes the
adjusted P value threshold. A large observed change can still have
substantial uncertainty. Examine the number of usable draws in
`valid_permutations` and `valid_bootstrap`, particularly with sparse
data.

``` r

ggnetview_differential(d, type = "interval", top_n = 8)
```

![](network-comparison_files/figure-html/differential-intervals-1.png)

The intervals are pointwise bootstrap summaries and do not adjust for
selecting the largest changes. The default network shows only
significant edges. To explore the largest observed changes regardless of
significance, make that choice explicit.

``` r

ggnetview_differential(
  d, type = "network", significant_only = FALSE, top_n = 20,
  node_label = "ALL", node_label_size = 3
) + theme(legend.position = "none")
```

![](network-comparison_files/figure-html/differential-exploratory-1.png)

## How much does the topology vary across samples?

Set `topology = TRUE` to retain the 24 target metrics from
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
for the reference graph and every draw. There are two independent repeat
counts. The outer `bootstrap` resamples sample columns. Inside each fit,
`topology.bootstrap` controls node removal at each fraction for both
weighting schemes. The row named `Stability` retains its original
meaning, the average of both robustness estimates. Use zero inner
simulations to skip those three values.

The example below uses small budgets to keep the tutorial quick.
Increase them for an analysis and check how the estimates change.

``` r

ts <- get_network_stability(
  mat = water, method = "WGCNA", cor.method = "spearman",
  r.threshold = 0.35, p.threshold = 0.05, proc = "BH",
  bootstrap = 5, fraction = 0.8, replace = FALSE,
  topology = TRUE, topology.bootstrap = 3, seed = 1115
)
measures <- c("Node", "Edge", "Density", "Modularity",
              "Network_efficiency", "Stability")
ts$topology[ts$topology$Topology %in% measures, ]
#>              Topology Target_network        mean          sd        lower
#> 1                Node    91.00000000  91.8000000 0.836660027  91.00000000
#> 2                Edge   309.00000000 322.4000000 9.659192513 309.40000000
#> 6             Density     0.07545788   0.0773536 0.001966613   0.07528932
#> 13         Modularity     0.43935363   0.4610305 0.010328651   0.44914557
#> 17 Network_efficiency     0.40133147   0.4024590 0.004898518   0.39745904
#> 24          Stability     0.42133700   0.4231553 0.002655844   0.42005524
#>           upper n_valid
#> 1   92.90000000       5
#> 2  334.00000000       5
#> 6    0.07988905       5
#> 13   0.47393527       5
#> 17   0.40898666       5
#> 24   0.42644908       5
ggnetview_stability(ts, metric = "topology", topology = measures)
```

![](network-comparison_files/figure-html/topology-stability-1.png)

The reference value uses all samples. The mean, standard deviation and
central range describe the finite resampled values of each metric. Check
`n_valid` before interpreting the range. Follow the same draw across
statistics with `ts$topology_draws` and recover its sample columns with
`ts$sample_index`. Random comparison graphs are unnecessary for this
calculation. To verify reference values, match the inner simulation
budget when calling the original function.

``` r

original <- get_network_topology(
  graph_obj = g35, mat = water, method = "WGCNA", cor.method = "spearman",
  r.threshold = 0.35, p.threshold = 0.05, proc = "BH",
  bootstrap = 3, seed = 1115
)
stopifnot(identical(ts$topology$Topology, original$topology$Topology))
all.equal(ts$topology$Target_network, original$topology$Target_network)
#> [1] TRUE
```

## Which whole-network properties differ between groups?

Use the same 20 features and sample metadata as in the WT and KO edge
example. For this exploratory demonstration each fit uses a raw edge P
value cutoff and the same correlation cutoff. The separate
`topology.proc` setting corrects the 24 tests of network statistics.

``` r

dt <- get_differential_topology(
  mat = m, group_info = otu_sample, groups = c("WT", "KO"),
  method = "WGCNA", cor.method = "spearman",
  r.threshold = 0.60, p.threshold = 0.05, proc = "none",
  permutations = 19, topology.bootstrap = 3,
  topology.proc = "BH", topology.p.threshold = 0.05, seed = 1115
)
dt$topology[dt$topology$Topology %in% measures, ]
#>              Topology     group1     group2   difference p_value p_adjusted
#> 1                Node 15.0000000 16.0000000  1.000000000    0.90          1
#> 2                Edge 27.0000000 26.0000000 -1.000000000    0.95          1
#> 6             Density  0.2571429  0.2166667 -0.040476190    0.45          1
#> 13         Modularity  0.4926339  0.5025722  0.009938230    1.00          1
#> 17 Network_efficiency  0.3507937  0.3597222  0.008928571    0.90          1
#> 24          Stability  0.2927778  0.2614583 -0.031319444    0.60          1
#>    significant valid_permutations
#> 1        FALSE                 19
#> 2        FALSE                 19
#> 6        FALSE                 19
#> 13       FALSE                 19
#> 17       FALSE                 19
#> 24       FALSE                 19
ggnetview_differential(dt, topology = measures)
```

![](network-comparison_files/figure-html/group-topology-1.png)

`group1` is WT and `group2` is KO. Each difference is KO minus WT. The
test permutes independent, exchangeable sample labels and rebuilds both
networks for each allocation. The small budget here illustrates the API.
Use `permutations = 999` for all 924 allocations in this example. A
metric can be undefined in some fits, for example negative cohesion when
no negative associations remain. Check `valid_permutations` for each
row. Selecting fewer panels in a plot leaves the tests unchanged.

## Keep positions fixed when a network changes

Choose a reference containing every node needed by the other panels. The
lower cutoff supplies this reference because the two networks use the
same samples and all other filters agree. Each plot retains its own
edges. A node removed by filtering leaves empty space.

``` r

g40 <- build_water(0.40)
ref <- ggNetView(
  g35, layout = "forceatlas2", iterations = 500, seed = 1115,
  node_fill = "#176F75", node_size_range = c(1.4, 5),
  prevent_overlap = TRUE, overlap_span_mm = 115,
  edge_alpha = 0.55, return_layout = TRUE
)
target <- ggNetView(
  g40, layout_reference = ref, node_fill = "#176F75",
  edge_alpha = 0.55, return_layout = TRUE
)
panel <- function(p, title) {
  p$plot + labs(title = title) + theme(legend.position = "none")
}
patchwork::wrap_plots(panel(ref, "Cutoff 0.35"), panel(target, "Cutoff 0.40"))
```

![](network-comparison_files/figure-html/reference-layout-1.png)

Match by ID, even if the rows are in different orders. A data frame with
`name`, `x` and `y` also works as a reference. The complete saved result
can additionally share the panel limits and point size scale. Use a
stable annotation and a named palette to compare colours across groups.

``` r

a <- ref$layout_data$graph_ly_final
b <- target$layout_data$graph_ly_final
i <- match(b$name, a$name)
stopifnot(!anyNA(i), identical(b$x, a$x[i]), identical(b$y, a$y[i]))
```

Pass the same reference to
[`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md),
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
or
[`ggnetview_density()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_density.md).
For density comparisons use the same bandwidth and grid. Each surface is
normalised to its own peak.
