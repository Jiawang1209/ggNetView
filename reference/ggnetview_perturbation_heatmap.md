# Compare the effects of node removals across networks

Display the long topology table from
[`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md).
Columns are networks. Each row is an independent target removed from the
original graph. The default loss is the original value minus the
survivor value. Missing targets and undefined statistics are grey, never
zero.

## Usage

``` r
ggnetview_perturbation_heatmap(
  x,
  metric = "Natural_connectivity",
  value = c("loss", "relative_loss", "SES", "after", "before"),
  fraction = NULL,
  show_values = TRUE,
  digits = 2
)
```

## Arguments

- x:

  An extended perturbation result or its `topology` table.

- metric:

  Name of one of the eight perturbation metrics.

- value:

  One of `"loss"`, `"relative_loss"`, `"SES"`, `"after"` or `"before"`.
  SES requires a matched or random null model.

- fraction:

  Requested removal fraction. Required when multiple snapshots exist per
  target and network.

- show_values:

  Print rounded values in each tile.

- digits:

  Number of digits after the decimal point.

## Value

A ggplot object.

## Examples

``` r
g <- igraph::make_ring(8)
igraph::V(g)$name <- letters[1:8]
igraph::V(g)$guild <- rep(c("A", "B"), each = 4)
fit <- get_network_perturbation(tidygraph::as_tbl_graph(g), "group",
                                group_by = "guild")
ggnetview_perturbation_heatmap(fit, metric = "Efficiency")
```
