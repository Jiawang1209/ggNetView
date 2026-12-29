# Plot differences in correlations or network topology between two groups

Inspect all estimable pairs in a scatter plot, view bootstrap intervals
for the largest changes, or draw a network with
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

## Usage

``` r
ggnetview_differential(
  x,
  type = c("scatter", "interval", "network"),
  top_n = NULL,
  significant_only = NULL,
  layout = NULL,
  ...,
  topology = NULL
)
```

## Arguments

- x:

  The result of
  [`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md)
  or
  [`get_differential_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_topology.md).
  For topology results, omit edge options and choose measures with
  `topology`. Panel headers show the permutation P value after the
  original adjustment and the number of valid permutations.

- type:

  `"scatter"` compares group correlations. Points above the diagonal
  have a larger correlation in the second group. A black ring marks
  pairs passing the adjusted P value threshold. `"interval"` requires
  bootstrap replicates. `"network"` maps the sign of the difference to
  edge colour and its magnitude to line width.

- top_n:

  Positive integer. Order pairs by absolute change. In a scatter plot
  label this many pairs (default none). In the other views show this
  many edges (default 12 for intervals and all for networks).

- significant_only:

  Restrict to pairs passing the adjusted P value threshold. Defaults to
  `TRUE` for networks and `FALSE` otherwise. Use `FALSE` for an
  exploratory network of nonzero changes. Changing this display option
  never alters the tested family or its P values.

- layout:

  Layout for the network view, as in
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).
  Defaults to `"circle"` unless `layout_reference` supplies fixed
  coordinates.

- ...:

  Additional
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  arguments for `type = "network"`, e.g. `node_label = "ALL"` or
  `edge_alpha = 0.6`.

- topology:

  Character vector of names from `x$topology$Topology` in display order,
  as in
  [`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md).
  Each panel has its own vertical scale. Selection leaves the original P
  values unchanged.

## Value

A ggplot. With `type = "network", return_layout = TRUE` the result
follows the
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
return convention.

## Examples

``` r
data(otu_rare_relative)
data(otu_sample)
d <- get_differential_network(
  otu_rare_relative[1:8, ], otu_sample, groups = c("WT", "KO"),
  cor.method = "spearman", permutations = 99, bootstrap = 99
)
ggnetview_differential(d, type = "interval", top_n = 5)

ggnetview_differential(d, type = "network", significant_only = FALSE,
                       top_n = 8, node_label = "ALL")
#> The max module in network is 2 we use the 2  modules for next analysis
```
