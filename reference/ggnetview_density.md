# Draw a weighted density map at network node positions

Reuse coordinates from
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
or compute a layout once from a graph. Each node contributes a
two-dimensional Gaussian centred at its position. The sum is divided by
its largest value on the grid. Colours therefore show relative density
within this particular map. The result depends on the layout, weights
and bandwidth.

## Usage

``` r
ggnetview_density(
  graph_obj,
  layout = NULL,
  weight = NULL,
  bandwidth = NULL,
  grid_size = 256L,
  colors = NULL,
  show_legend = TRUE,
  node_label = NULL,
  node_label_size = 5,
  node_label_size_range = c(2.5, 6),
  node_label_color = "grey10",
  node_label_family = "",
  node_label_check_overlap = TRUE,
  group_by = "Modularity",
  return_layout = FALSE,
  ...,
  color = deprecated()
)
```

## Arguments

- graph_obj:

  A result from
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  with `return_layout = TRUE`, its `layout_data` component, or a
  `tbl_graph` from a package builder.

- layout:

  Layout name for a graph. Leave `NULL` for saved coordinates or when
  passing `layout_reference` through `...`. With a reference the
  bandwidth default and grid extent use the full reference coordinates.
  Only target nodes contribute to density. Each map has its own peak.

- weight:

  Optional name of a finite, non-negative numeric node column such as
  `"Degree"`, `"Strength"` or a frequency column. At least one weight
  must be positive. The default `NULL` gives every node equal weight.
  Zero-weight nodes keep their coordinates and can still be labelled.

- bandwidth:

  Positive standard deviation of each Gaussian in layout units. By
  default, one twentieth of the longer coordinate span, or one when all
  positions coincide. Larger values smooth the map more.

- grid_size:

  Number of grid points along each axis, an integer from 2 to 1024. Both
  axes extend three bandwidths beyond the node range.

- colors:

  Two or more colours from low to high density. The default blue-to-red
  palette gives extra contrast at low densities.

- show_legend:

  Whether to show the relative density colour bar.

- node_label:

  `NULL` for no labels, `"ALL"` for all nodes, or `"topN"` for the N
  highest-degree nodes per group, as in
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

- node_label_size:

  Fixed text size in mm or a numeric node column such as `"Degree"`.
  Larger mapped labels have priority when hiding overlaps.

- node_label_size_range:

  Two text sizes in mm for a mapped label size.

- node_label_color:

  Text colour.

- node_label_family:

  Font family for node labels.

- node_label_check_overlap:

  Hide overlapping text at draw time without moving any node. Set to
  `FALSE` to draw every selected label.

- group_by:

  Node column defining groups for `"topN"`. Also forwarded to
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  when computing a new layout.

- return_layout:

  If `TRUE`, also return the layout and density grid.

- ...:

  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  drawing arguments for optional overlays. A graph also accepts layout
  arguments such as `seed`, `layout_module`, `node_jitter` and
  `hide_others`. Saved coordinates skip layout.

- color:

  Deprecated alias for `node_color_values` and `edge_color_values`. Use
  `colors` for the density palette.

## Value

A ggplot object. With `return_layout = TRUE`, a list containing `plot`,
the `layout_data` used for this map (including a snapshot of the final
positions if available), and `density_data`, a data frame of grid
coordinates `x`, `y` and relative `density` between zero and one.

## Details

For a network and a density map with matching positions, pass the result
of `ggNetView(..., return_layout = TRUE)` directly to this function.
Network results and their `layout_data` retain grouping and node label
settings when available. Override those settings by name, or set
`node_label = NULL` to remove the labels. A new label selection uses
overlap checking by default unless the network explicitly set it.

Automatic overlap prevention moves points at draw time. Draw the network
before making the map to use its final positions, or specify a numeric
`overlap_span_mm` for reproducible separation.

By default only density and any selected text are shown. Specify node
aesthetics (e.g. `node_size` or `node_fill`) to overlay nodes. Use
`show_edges = TRUE` or supply an edge aesthetic to draw edges. Explicit
`show_edges = FALSE` takes precedence. Palettes apply to mapped colours.
Module titles and outlines use the same switches as
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

## Examples

``` r
ig <- igraph::make_graph("Zachary")
igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
g <- build_graph_from_igraph(ig, top_modules = 3)
net <- ggNetView(g, layout = "core_periphery", return_layout = TRUE)
ggnetview_density(net, weight = "Degree", node_label = "top3",
                  node_label_size = "Degree")

ggnetview_density(net, node_size = 2, edge_alpha = 0.2, network_outline = TRUE)

ggnetview_density(g, layout = "pack", layout_module = "order")
```
