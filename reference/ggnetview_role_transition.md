# Visualize node role transitions between networks

Display counts in transition matrices or draw flows between pairs of
graphs. Absent nodes have a distinct label. Each panel compares a pair
in the order chosen by
[`get_node_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/get_node_role_transition.md).

## Usage

``` r
ggnetview_role_transition(
  x,
  type = c("heatmap", "flow"),
  color = "#146F83",
  role_colors = NULL,
  ncol = NULL
)
```

## Arguments

- x:

  Result of
  [`get_node_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/get_node_role_transition.md).

- type:

  `"heatmap"` shows counts, with original roles in rows and destination
  roles in columns. Blank cells indicate zero nodes. In `"flow"`, ribbon
  widths are fractions of the pair's node union. Ribbons use source
  colours, end bars show the role at each end.

- color:

  High colour for the heatmap.

- role_colors:

  Named colour overrides for the flow plot, or a vector in legend order.
  The default uses the Zi-Pi colour scheme when available.

- ncol:

  Optional number of panels per row.

## Value

A ggplot object.

## See also

[`ggnetview_zipi()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_zipi.md)

## Examples

``` r
data(ppi_example)
g <- build_graph_from_df(ppi_example$ppi)
r <- get_node_role_transition(list(full = g, subset = igraph::delete_vertices(g, 1)))
ggnetview_role_transition(r)

ggnetview_role_transition(r, type = "flow")
```
