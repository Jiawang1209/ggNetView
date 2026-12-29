# Layout Gallery

## Overview

`ggNetView` offers 68 layouts. Select one with
`ggNetView(layout = "...")`. Keep the `seed` fixed when comparing
settings. If you enable automatic node spacing, also keep the output
dimensions and point sizes fixed to reproduce the final positions.

Most examples use the same network. The [circular
dendrogram](#circular-dendrogram) uses a directed tree built from that
network’s module assignments.

``` r

library(ggNetView)
#> 
#>                                                ░██               ░██
#>                                                ░██
#>  ░████████  ░████████ ░████████   ░███████  ░████████ ░██    ░██ ░██ ░███████  ░██    ░██    ░██
#> ░██    ░██ ░██    ░██ ░██    ░██ ░██    ░██    ░██    ░██    ░██ ░██░██    ░██ ░██    ░██    ░██
#> ░██    ░██ ░██    ░██ ░██    ░██ ░█████████    ░██     ░██  ░██  ░██░█████████  ░██  ░████  ░██
#> ░██   ░███ ░██   ░███ ░██    ░██ ░██           ░██      ░██░██   ░██░██          ░██░██ ░██░██
#>  ░█████░██  ░█████░██ ░██    ░██  ░███████      ░████    ░███    ░██ ░███████     ░███   ░███
#>        ░██        ░██
#>  ░███████   ░███████
#> 
#>   Liu, Y., & Wang, C. (2026). ggNetView: An R package for reproducible
#>   biological network analysis and visualization.
#>   Methods in Ecology and Evolution, 17, 3405–3417.
#>   https://doi.org/10.1111/2041-210x.70446
#> 
#> Version: 0.5.0
#> 
#>   Authors:     Yue Liu, Chao Wang
#>   Maintainer:  Yue Liu <yueliu@iae.ac.cn>
#> 
#>   Manual:      https://jiawang1209.github.io/ggNetView-manual/
#>   GitHub:      https://github.com/Jiawang1209/ggNetView
#>   Bug Reports: https://github.com/Jiawang1209/ggNetView/issues
#> 
#>   Type citation('ggNetView') for the reference and BibTeX entry.
```

## Build a demo network

We reuse the bundled OTU data and build a small, well-connected network
with clear modules.

``` r

data(otu_rare_relative)
data(tax_tab)

mat <- as.matrix(otu_rare_relative)
mat <- mat[order(rowSums(mat), decreasing = TRUE)[seq_len(80)], ]
annot <- tax_tab[tax_tab$OTUID %in% rownames(mat), ]

g <- build_graph_from_mat(
  mat             = mat,
  method          = "cor",
  cor.method      = "spearman",
  proc            = "BH",
  r.threshold     = 0.6,
  p.threshold     = 0.05,
  module.method   = "Fast_greedy",
  node_annotation = annot,
  seed            = 1
)
#> The max module in network is 11 we use the 11  modules for next analysis
```

A small helper to keep the gallery code concise:

``` r

show_layout <- function(layout_name, ...) {
  ggNetView(
    g,
    layout    = layout_name,
    seed      = 1,
    node_size_range = c(2, 6),
    node_fill   = "Modularity",
    module_label     = FALSE,
    ...
  ) +
    ggplot2::ggtitle(layout_name)
}
```

------------------------------------------------------------------------

## 1. Force-directed layouts

Force-directed algorithms simulate physical forces (spring attraction,
node repulsion) to produce organic, readable networks. These are the
most common starting point.

### ForceAtlas2

The geometric `gephi` layout places nodes on rings. With `forceatlas2`,
edge attraction, degree-dependent repulsion and gravity determine the
coordinates. The final positions stay attached to the original vertices,
regardless of `layout_module`. All edges, including those connecting
different modules, participate with their absolute weights.

``` r

show_layout("forceatlas2", iterations = 800, gravity = 0.025,
            strong_gravity = TRUE, prevent_overlap = TRUE)
```

![ForceAtlas2 without module
attraction](layout-gallery_files/figure-html/force-fa2-1.png)

ForceAtlas2 without module attraction

``` r

show_layout("forceatlas2", iterations = 800, gravity = 0.025,
            strong_gravity = TRUE, module_strength = 0.5,
            prevent_overlap = TRUE)
```

![The same graph with module
attraction](layout-gallery_files/figure-html/force-fa2-groups-1.png)

The same graph with module attraction

Positive `module_strength` uses the existing group labels to draw nodes
towards their group centres. The resulting separation reflects those
labels and cannot independently confirm the presence of communities.
Nodes labelled `Others` have no shared spring. Try `linlog = TRUE` for
logarithmic attraction. The solver evaluates every pair of vertices, so
doubling the number of nodes roughly quadruples the work for repulsion
at each iteration.

### Other force-directed layouts

``` r

show_layout("fr")
```

![Fruchterman-Reingold
(fr)](layout-gallery_files/figure-html/force-fr-1.png)

Fruchterman-Reingold (fr)

``` r

show_layout("fr1")
```

![Fruchterman-Reingold variant 1
(fr1)](layout-gallery_files/figure-html/force-fr1-1.png)

Fruchterman-Reingold variant 1 (fr1)

``` r

show_layout("fr2")
```

![Fruchterman-Reingold variant 2
(fr2)](layout-gallery_files/figure-html/force-fr2-1.png)

Fruchterman-Reingold variant 2 (fr2)

``` r

show_layout("kk")
```

![Kamada-Kawai (kk)](layout-gallery_files/figure-html/force-kk-1.png)

Kamada-Kawai (kk)

``` r

show_layout("stress")
```

![Stress majorisation
(stress)](layout-gallery_files/figure-html/force-stress-1.png)

Stress majorisation (stress)

``` r

show_layout("nicely")
```

![igraph 'nicely' auto-selection
(nicely)](layout-gallery_files/figure-html/force-nicely-1.png)

igraph ‘nicely’ auto-selection (nicely)

``` r

show_layout("nicely1")
```

![nicely variant
(nicely1)](layout-gallery_files/figure-html/force-nicely1-1.png)

nicely variant (nicely1)

``` r

show_layout("lgl")
#> Warning in alg_fun(graph): LGL layout does not support disconnected graphs yet.
#> Source: layout/large_graph.c:179
```

![Large Graph Layout
(lgl)](layout-gallery_files/figure-html/force-lgl-1.png)

Large Graph Layout (lgl)

## 2. Geometric layouts

Simple, deterministic shapes useful when structure clarity matters more
than spatial clustering.

``` r

show_layout("gephi")
```

![Concentric rings
(gephi)](layout-gallery_files/figure-html/geom-gephi-1.png)

Concentric rings (gephi)

``` r

show_layout("pack")
```

![Nodes packed into a compact disk
(pack)](layout-gallery_files/figure-html/geom-pack-1.png)

Nodes packed into a compact disk (pack)

``` r

show_layout("circle")
```

![Circle (circle)](layout-gallery_files/figure-html/geom-circle-1.png)

Circle (circle)

``` r

show_layout("circle_outline")
```

![Circle outline
(circle_outline)](layout-gallery_files/figure-html/geom-circle-outline-1.png)

Circle outline (circle_outline)

``` r

show_layout("grid")
```

![Grid (grid)](layout-gallery_files/figure-html/geom-grid-1.png)

Grid (grid)

``` r

show_layout("star")
```

![Star (star)](layout-gallery_files/figure-html/geom-star-1.png)

Star (star)

``` r

show_layout("star_concentric")
```

![Star concentric
(star_concentric)](layout-gallery_files/figure-html/geom-star-concentric-1.png)

Star concentric (star_concentric)

``` r

show_layout("diamond")
```

![Diamond
(diamond)](layout-gallery_files/figure-html/geom-diamond-1.png)

Diamond (diamond)

``` r

show_layout("square")
```

![Square (square)](layout-gallery_files/figure-html/geom-square-1.png)

Square (square)

``` r

show_layout("square2")
```

![Square variant
(square2)](layout-gallery_files/figure-html/geom-square2-1.png)

Square variant (square2)

``` r

show_layout("rectangle")
```

![Rectangle
(rectangle)](layout-gallery_files/figure-html/geom-rectangle-1.png)

Rectangle (rectangle)

``` r

show_layout("rectangle_outline")
```

![Rectangle outline
(rectangle_outline)](layout-gallery_files/figure-html/geom-rectangle-outline-1.png)

Rectangle outline (rectangle_outline)

``` r

show_layout("petal")
```

![Petal (petal)](layout-gallery_files/figure-html/geom-petal-1.png)

Petal (petal)

``` r

show_layout("petal2")
```

![Petal variant
(petal2)](layout-gallery_files/figure-html/geom-petal2-1.png)

Petal variant (petal2)

``` r

show_layout("heart_centered")
```

![Heart
(heart_centered)](layout-gallery_files/figure-html/geom-heart-1.png)

Heart (heart_centered)

``` r

show_layout("randomly")
```

![Random
(randomly)](layout-gallery_files/figure-html/geom-randomly-1.png)

Random (randomly)

## 3. Hierarchical layouts

### Right-isometric layers

``` r

show_layout("rightiso_layers")
```

![Right-isometric layers
(rightiso_layers)](layout-gallery_files/figure-html/hier-rightiso-1.png)

Right-isometric layers (rightiso_layers)

### Circular dendrogram

Use `layout = "dendrogram"` when you want to follow a path from a root
to a leaf. Choose the example that matches your input.

#### Start with a parent–child table

Put the parent in `from` and the child in `to`. For a single tree, all
paths start at one root, each other node has exactly one parent and
there are no cycles. Give distinct nodes unique IDs, including nodes at
different levels.

``` r

branches <- data.frame(
  from = c("All", "All", "M1",   "M1",   "M2",   "M2"),
  to   = c("M1",  "M2",  "ASV1", "ASV2", "ASV3", "ASV4")
)
tree <- tidygraph::as_tbl_graph(branches, directed = TRUE)
stopifnot(igraph::is_tree(tree, mode = "out"))

ggNetView(
  tree, layout = "dendrogram", node_alpha = 0.2, edge_alpha = 0.55,
  node_color_values = c(Network = "#304358", All = "#304358",
                        M1 = "#10669E", M2 = "#B85814")
) + ggplot2::theme(legend.position = "none")
```

![A directed tree. Follow All to M1 to find ASV1 and
ASV2.](layout-gallery_files/figure-html/hier-parent-child-1.png)

A directed tree. Follow All to M1 to find ASV1 and ASV2.

For GO enrichment results with `ONTOLOGY`, `ID` and `Count` columns, use
`tree <- build_graph_from_enrichGO(results)` to construct the hierarchy,
then call `ggNetView(tree, layout = "dendrogram")`.

#### Start with an undirected network

Passing the correlation network `g` directly to the tree layout can give
the error “`graph` must be directed”. To see which ASVs belong to each
module, read `name` and `Modularity` from `g` and build a separate tree.
Adding arrows to correlations would give them a different meaning.

``` r

members <- get_graph_nodes(g)
stopifnot(!anyNA(members$Modularity), !anyDuplicated(members$name))
parent <- paste0("M", members$Modularity)
modules <- unique(parent)
branches <- rbind(
  data.frame(from = "All", to = modules),
  data.frame(from = parent, to = members$name)
)
vertices <- data.frame(
  name = c("All", modules, members$name),
  type = c("All", modules, parent)
)
module_tree <- tidygraph::tbl_graph(
  nodes = vertices, edges = branches, directed = TRUE, node_key = "name"
)
stopifnot(igraph::is_tree(module_tree, mode = "out"))

module_colors <- setNames(grDevices::hcl.colors(length(modules), "Dark 3"), modules)
ggNetView(
  module_tree, layout = "dendrogram",
  node_color_values = c(All = "#304358", module_colors),
  node_alpha = 0.22, edge_alpha = 0.46
) + ggplot2::theme(legend.position = "none")
```

![ASVs grouped by module. Each outer label is an ASV from the demo
network.](layout-gallery_files/figure-html/hier-module-tree-1.png)

ASVs grouped by module. Each outer label is an ASV from the demo
network.

The outer leaves are the original ASVs. Each inner branch joins a module
to its members. The optional `type` column assigns colours to nodes. The
tree uses node degree for point size here, so modules with more members
have larger points. The original correlations remain in `g`. Use
`ggNetView(g, layout = "gephi")` to display those edges.

## 4. Circular module layouts

These layouts arrange each module into a distinct geometric shape on a
circle, making module boundaries visually explicit. Each comes in a
standard version (module sizes proportional to node count) and an
**equal** version (all modules the same size).

Circular module layouts require `layout_module = "adjacent"` for best
results. They work best with networks that have well-defined,
moderately-sized modules.

``` r

# Standard (proportional) variants
show_layout("circular_modules_gephi_layout", layout_module = "adjacent")
show_layout("circular_modules_petal_layout", layout_module = "adjacent")
show_layout("circular_modules_petal2_layout", layout_module = "adjacent")
show_layout("circular_modules_diamond_layout", layout_module = "adjacent")
show_layout("circular_modules_star_layout", layout_module = "adjacent")
show_layout("circular_modules_star_concentric_layout", layout_module = "adjacent")
show_layout("circular_modules_square_layout", layout_module = "adjacent")
show_layout("circular_modules_square2_layout", layout_module = "adjacent")
show_layout("circular_modules_grid_layout", layout_module = "adjacent")
show_layout("circular_modules_heart_centered_layout", layout_module = "adjacent")

# Equal-sized module variants
show_layout("circular_modules_equal_gephi_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_petal_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_petal2_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_diamond_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_star_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_star_concentric_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_square_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_square2_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_grid_layout", layout_module = "adjacent")
show_layout("circular_modules_equal_heart_centered_layout", layout_module = "adjacent")
```

## 5. Multipartite layouts

Multipartite layouts separate nodes into two or more spatially distinct
groups. Use them when nodes have a categorical block attribute
(e.g. bacteria vs. fungi, or different experimental groups).

For the fixed block examples below, `layout_module` controls placement:

- `"random"` – modules distributed freely
- `"adjacent"` – modules positioned close together
- `"order"` – modules follow the block order (required for multipartite)

Most named block layouts require a matching number of modules. For
example, `tripartite_layout` needs three. For any number of columns, use
`multipartite_linear` as shown in section 9.

``` r

# Bipartite (2-block)
show_layout("bipartite_layout", layout_module = "order")
show_layout("bipartite_gephi_layout", layout_module = "order")

# Tripartite (3-block)
show_layout("tripartite_layout", layout_module = "order")
show_layout("tripartite_gephi_layout", layout_module = "order")
show_layout("tripartite_equal_gephi_layout", layout_module = "order")

# Quadripartite (4-block)
show_layout("quadripartite_gephi_layout", layout_module = "order")
show_layout("quadripartite_equal_gephi_layout", layout_module = "order")
show_layout("cross_quadripartite_gephi_layout", layout_module = "order")
show_layout("cross_quadripartite_equal_gephi_layout", layout_module = "order")

# Pentapartite (5-block)
show_layout("pentapartite_gephi_layout", layout_module = "order")
show_layout("pentapartite_equal_gephi_layout", layout_module = "order")
```

## 6. Consensus module layouts

Consensus layouts align modules from different networks into a shared
coordinate system. Useful for comparing network structures across
conditions.

``` r

show_layout("consensus_module_gephi")
show_layout("consensus_module_equal_gephi")
```

## 7. The `layout_module` parameter

With `layout = "gephi"`, compare random placement with adjacent
placement on the same concentric rings. The `"adjacent"` option keeps
nodes from the same module close together.

``` r

show_layout("gephi", layout_module = "random")
```

![layout_module =
'random'](layout-gallery_files/figure-html/lm-random-1.png)

layout_module = ‘random’

For this 57-node graph, use the 30 nearest neighbors of each position to
find enough connected positions for each module.

``` r

show_layout("gephi", layout_module = "adjacent", k_nn = 30)
#> Warning in .ggnv_assign_modules(graph_obj, positions, layout, layout_module, :
#> `layout_module = 'adjacent'` failed at k_nn = 30; retrying with k_nn = 50.
```

![Concentric rings with adjacent placement
(gephi)](layout-gallery_files/figure-html/lm-adjacent-1.png)

Concentric rings with adjacent placement (gephi)

Keep `layout_module = "adjacent"` and switch to `layout = "pack"`. This
layout uses the centers of tightly packed, equal-sized circles as node
positions. The graph and module colors stay the same.

``` r

show_layout("pack", layout_module = "adjacent", k_nn = 30)
```

![Packed disk with adjacent placement
(pack)](layout-gallery_files/figure-html/lm-pack-adjacent-1.png)

Packed disk with adjacent placement (pack)

## 8. Optional adjustments across layouts

``` r

show_layout("pack", layout_module = "adjacent", k_nn = 30,
            module_strength = 0.5, shrink = 0.9,
            node_jitter = TRUE, node_jitter_sd = 0.02,
            prevent_overlap = TRUE, overlap_padding = 0.15)
```

![Packed positions with module swaps and collision
handling](layout-gallery_files/figure-html/pack-controls-1.png)

Packed positions with module swaps and collision handling

- Start with the layout, then apply `module_strength`, `shrink`,
  `node_jitter` and finally `prevent_overlap`. Jitter is measured in
  layout units, so adjust its standard deviation for the scale of each
  layout.
- On geometric layouts such as `pack`, attraction exchanges positions to
  reduce within-group spread. With `shrink = 1`, no jitter and no
  collision adjustment, the set of geometric positions stays intact.
- Existing force layouts refine the assigned coordinates and penalize
  changes to edge vectors. Separate module regions contract locally. The
  strength is specific to the layout family.
- Overlap prevention uses the actual panel area on each redraw. You can
  save the same plot with
  [`ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html) at
  different sizes. The default gap is 0.1 mm. Smaller panels may need
  smaller points. The solver estimates circular footprints, so other
  shapes can still touch. Separation may move nodes off the original
  geometry.
- With `return_layout = TRUE`, automatic separation keeps the original
  coordinates after jitter in `layout_data`. If you need a single set of
  separated coordinates, specify a fixed estimate such as
  `overlap_span_mm = 105` for a network spanning 105 mm.
- `multirings` contracts each group along its own ring. Dendrograms
  contract sibling leaves along their arcs and jitter only leaves. GO
  trees use `type` if `Modularity` is absent. Both can move off their
  original radii during the final separation. Pie plots remain separate.
- Keep `module_strength = 0`, `prevent_overlap = FALSE` and
  `iterations = NULL` for the original behaviour.

## 9. Columns, centred modules and a shared density map

These layouts keep each computed position attached to its vertex.
`layout_module` does not reassign positions. To change the order of
columns or surrounding groups use
[`order_graph()`](https://jiawang1209.github.io/ggNetView/reference/order_graph.md)
or a factor in `group_by`. The graph’s module assignments stay intact.

### One column per group

Each column spans the same height. Use `scale = FALSE` for equal spacing
between neighbouring nodes instead. `node_order` sorts a node column
from top to bottom, with ties in vertex order. Without it the default
keeps vertex order. Use `layout_module = "order"` to put higher-degree
nodes first. The same option gives hubs the inner slots of their own
disc or orders them by angle within each radial band.

For these layouts `hide_others = TRUE` hides the nodes labelled `Others`
in the `group_by` column after placement. `drop_others = TRUE` removes
them before placement. Keep at least one group visible.

``` r

module_colours <- grDevices::hcl.colors(length(unique(get_graph_nodes(g)$Modularity)),
                                        palette = "Dark 3")
no_key <- ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_blank())
ggNetView(g, layout = "multipartite_linear", node_order = "name",
          anchor_dist = 2.4, r = 1, node_size_range = c(1.2, 4),
          node_fill_values = module_colours, node_stroke = .15,
          edge_curve = TRUE, edge_curvature = .18, edge_alpha = .3,
          module_label = "M", module_label_layout = "above",
          module_label_size = 3.5, module_label_pad = .10) + no_key
```

![Modules in columns, ordered by node
name](layout-gallery_files/figure-html/linear-columns-1.png)

Modules in columns, ordered by node name

### Keep one module at the centre

Select a group by name. The default chooses the largest group excluding
`Others` when possible. The other groups follow clockwise from the top.
Increasing `anchor_dist` spreads them apart. Reducing `inner_shrink`
tightens the clusters in place.

``` r

chosen <- as.character(get_graph_nodes(g)$Modularity[1])
ggNetView(g, layout = "circular_modules_centered", center_module = chosen,
          inner_shrink = .86, anchor_dist = 9, seed = 1,
          node_fill_values = module_colours, node_stroke = .15,
          node_size_range = c(1.5, 5), module_outline = TRUE,
          module_outline_method = "kde", module_outline_bandwidth = 5,
          module_outline_q = .99, module_outline_alpha = .15,
          module_outline_width = .3, edge_curve = TRUE, edge_alpha = .28,
          module_label = "M", module_label_layout = "above",
          module_label_pad = .38, module_label_size = 3) + no_key
```

![A selected module surrounded by the other
modules](layout-gallery_files/figure-html/centred-groups-1.png)

A selected module surrounded by the other modules

### Rank nodes and reuse the same coordinates

The `core_by` column controls radial rank. Tied scores share a radius.
Node colour still shows module membership. A high rank is a display
choice and does not establish membership in a statistical core.

``` r

net <- ggNetView(g, layout = "core_periphery", core_by = "Strength",
                 node_size = "Strength", node_size_range = c(1.5, 6),
                 node_label = "top1", node_label_size = "Strength",
                 node_label_size_range = c(2, 4), node_label_check_overlap = TRUE,
                 return_layout = TRUE)
net$plot + no_key
```

![Higher strength places a node closer to the
origin](layout-gallery_files/figure-html/radial-rank-1.png)

Higher strength places a node closer to the origin

Pass `net` directly to keep the node positions. The density colour scale
runs from zero to the grid maximum, set to one. Each node contributes in
proportion to `weight`. Omit it to count all nodes equally. `bandwidth`
is the Gaussian standard deviation in layout units. Changing it affects
the surface and leaves the coordinates unchanged. The saved network also
supplies the group and text settings. Pass `node_label = NULL` to omit
labels. Add network layers by specifying their usual options, for
example `edge_alpha = .15` or `module_outline = TRUE`. With automatic
overlap prevention, draw `net$plot` first to reuse its last displayed
positions. Set a numeric `overlap_span_mm` in the network call to make
them independent of the graphics device.

``` r

surface <- ggnetview_density(net, weight = "Strength", return_layout = TRUE)
stopifnot(identical(surface$layout_data, net$layout_data))
surface$plot + no_key
```

![Relative density weighted by strength on the same
layout](layout-gallery_files/figure-html/saved-density-1.png)

Relative density weighted by strength on the same layout

## Quick reference table

| Family | Layout string | Key feature |
|----|----|----|
| **Force-directed** | `forceatlas2` | Edge forces with optional module attraction |
|  | `fr`, `fr1`, `fr2` | Fruchterman-Reingold variants |
|  | `kk` | Kamada-Kawai spring model |
|  | `stress` | Stress majorisation |
|  | `nicely`, `nicely1` | igraph auto-selection |
|  | `lgl` | Large graph layout |
| **Grouped** | `multipartite_linear` | One column per group |
|  | `circular_modules_centered` | Selected central group and outer ring |
|  | `core_periphery` | Radius by vertex rank, angle by group |
| **Geometric** | `gephi` | Concentric rings |
|  | `pack` | Closely packed positions in a disk |
|  | `circle`, `circle_outline` | Circular |
|  | `grid` | Regular grid |
|  | `star`, `star_concentric` | Star / concentric rings |
|  | `diamond`, `diamond_outline` | Diamond shape |
|  | `square`, `square2`, `square_outline` | Square shapes |
|  | `rectangle`, `rectangle_outline` | Rectangle |
|  | `petal`, `petal2` | Petal / flower |
|  | `heart_centered` | Heart shape |
|  | `randomly` | Random placement |
| **Hierarchical** | [`dendrogram`](#circular-dendrogram) | Circular tree with edges from parents to children |
|  | `multirings` | Concentric rings |
|  | `rightiso_layers` | Right-isometric layers |
| **Circular modules** | `circular_modules_*_layout` | Module per petal/shape |
|  | `circular_modules_equal_*_layout` | Equal-sized variant |
| **Multipartite** | `bipartite_layout`, `bipartite_gephi_layout` | 2-block |
|  | `tripartite_*` | 3-block |
|  | `quadripartite_*`, `cross_quadripartite_*` | 4-block |
|  | `pentapartite_*` | 5-block |
| **Consensus** | `consensus_module_gephi` | Aligned multi-network |
|  | `consensus_module_equal_gephi` | Equal-sized variant |

## Tips for choosing a layout

1.  **Start with `"fr"` or `"gephi"`** for an overview of community
    structure.
2.  **Switch to `"circular_modules_*"`** when you want each module
    clearly separated.
3.  **Use multipartite layouts** when nodes have a meaningful block
    assignment (bacteria/fungi, treatment/control).
4.  **Use [`"dendrogram"`](#circular-dendrogram)** for a directed
    parent–child tree.
5.  **Use `layout_module = "adjacent"`** to keep nodes of the same
    module close together.
6.  **All layouts are deterministic** when `seed` is set – figures are
    reproducible across sessions.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggNetView_0.5.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] tidyselect_1.2.1    psych_2.6.9         viridisLite_0.4.3  
#>  [4] dplyr_1.2.1         farver_2.1.2        viridis_0.6.5      
#>  [7] S7_1.0.1            ggraph_2.2.2        fastmap_1.2.0      
#> [10] tweenr_2.0.3        digest_0.6.39       rpart_4.1.27       
#> [13] lifecycle_1.0.5     cluster_2.1.8.3     magrittr_2.0.5     
#> [16] compiler_4.6.2      rlang_1.3.0         Hmisc_5.3-2        
#> [19] sass_0.5.0          tools_4.6.2         igraph_2.3.4       
#> [22] yaml_2.3.12         data.table_1.18.6.1 FNN_1.1.4.1        
#> [25] knitr_1.53          labeling_0.4.3      graphlayouts_1.3.1 
#> [28] htmlwidgets_1.6.4   mnormt_2.1.2        plyr_1.8.9         
#> [31] RColorBrewer_1.1-3  abind_1.4-8         withr_3.0.3        
#> [34] foreign_0.8-92      purrr_1.3.0         desc_1.4.3         
#> [37] stats4_4.6.2        nnet_7.3-21         grid_4.6.2         
#> [40] polyclip_1.10-7     lavaan_0.7-4        colorspace_2.1-4   
#> [43] ggplot2_4.0.5       gtools_3.9.5        scales_1.4.0       
#> [46] MASS_7.3-66         cli_3.6.6           rmarkdown_2.33     
#> [49] ragg_1.6.0          generics_0.1.4      otel_0.3.0         
#> [52] rstudioapi_0.19.0   reshape2_1.4.5      pbapply_1.7-5      
#> [55] cachem_1.1.0        ggforce_0.6.0       stringr_1.6.0      
#> [58] parallel_4.6.2      base64enc_0.1-6     vctrs_0.7.4        
#> [61] Matrix_1.7-6        jsonlite_2.1.0      glasso_1.11        
#> [64] ggrepel_0.9.8       Formula_1.2-6       htmlTable_2.5.0    
#> [67] systemfonts_1.3.6   jpeg_0.1-12         ggnewscale_0.5.2   
#> [70] tidyr_1.3.2         jquerylib_0.1.4     qgraph_1.10.1      
#> [73] glue_1.8.1          pkgdown_2.2.1       stringi_1.8.9      
#> [76] gtable_0.3.6        quadprog_1.5-8      tibble_3.3.1       
#> [79] pillar_1.11.1       htmltools_0.5.9     R6_2.6.1           
#> [82] textshaping_1.1.0   tidygraph_1.3.1     pbivnorm_0.6.0     
#> [85] evaluate_1.0.5      lattice_0.23-1      png_0.1-9          
#> [88] backports_1.5.1     memoise_2.0.1       corpcor_1.6.10     
#> [91] bslib_0.12.0        fdrtool_1.2.18      Rcpp_1.1.2         
#> [94] gridExtra_2.3.1     nlme_3.1-171        checkmate_2.3.4    
#> [97] xfun_0.64           fs_2.1.0            pkgconfig_2.0.3
```
