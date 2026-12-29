# ForceAtlas2 network layout

Use `layout = "forceatlas2"` in
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
or
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
to position nodes using the edges of the network. The separate
`layout = "gephi"` option places nodes on concentric rings.

## How positions are computed

Each edge attracts both endpoints with the absolute value of its weight.
Unweighted edges have weight one. Edges joining different modules remain
active. Each node has mass equal to one plus its degree. Repulsion acts
between every pair of nodes, so the work per iteration grows
quadratically with the number of nodes. The solver adapts its step size
to the forces.

Coordinates stay attached to the vertices that generated them.
`layout_module`, `center`, `idx`, `k_nn` and `push_others_delta` do not
reassign these positions. Use the same `seed` when comparing settings.

## Choosing a layout

Use `"forceatlas2"` to explore how edges connect groups, `"pack"` to
fill a disk or `"gephi"` to display concentric rings. All three accept
`module_strength`, `shrink`, `node_jitter` and `prevent_overlap`. Only
ForceAtlas2 accepts non-default `gravity`, `strong_gravity`,
`scaling_ratio` and `linlog`. See
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
for the other layouts that allow an explicit `iterations` limit.

## Choosing settings

- Start with `module_strength = 0` to inspect the network without a pull
  towards known groups. Try `0.5` to bring members of each `group_by`
  category together. This extra attraction is a ggNetView extension.
  Apparent separation then reflects the supplied groups.

- `iterations` defaults to 1000 for this layout. Raising `scaling_ratio`
  (default 2) increases repulsion. `linlog = TRUE` weakens attraction
  over long edges by using logarithmic attraction.

- `gravity = 1` pulls nodes towards the origin. With
  `strong_gravity = TRUE`, the pull increases with distance. Try a
  smaller coefficient such as `gravity = 0.025` in this mode.

- After the simulation, `shrink` adjusts group spread and `node_jitter`
  adds random offsets. With `prevent_overlap = TRUE` the final
  separation adapts to the panel on each redraw without repeating the
  simulation. `overlap_padding` requests extra space between points in
  millimetres.

## References

Jacomy M, Venturini T, Heymann S, Bastian M (2014). ForceAtlas2, a
Continuous Graph Layout Algorithm for Handy Network Visualization
Designed for the Gephi Software.
[doi:10.1371/journal.pone.0098679](https://doi.org/10.1371/journal.pone.0098679)
.

## See also

[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
for node sizes, units and shared layout controls,
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
for positioning multiple networks.

## Examples

``` r
ig <- igraph::make_graph("Zachary")
igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
g <- build_graph_from_igraph(ig)
#> The max module in network is 3 we use the 3  modules for next analysis

# Compare the same network and starting positions with and without a group pull.
ggNetView(g, layout = "forceatlas2", seed = 1115, iterations = 300,
          gravity = 1, scaling_ratio = 2, linlog = FALSE,
          node_size_range = c(1, 5), prevent_overlap = TRUE)

ggNetView(g, layout = "forceatlas2", seed = 1115, iterations = 300,
          module_strength = 0.5, node_size_range = c(1, 5),
          prevent_overlap = TRUE)
```
