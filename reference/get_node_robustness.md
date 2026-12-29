# Leave-one-node-out structural robustness

Delete each selected vertex separately from the original network. A
positive delta denotes a decrease (before minus after) in that metric. A
negative `delta_components` therefore indicates an increase in
fragmentation. The largest component fraction always uses the original
number of vertices.

## Usage

``` r
get_node_robustness(graph_obj, target = NULL, keep_isolates = TRUE)
```

## Arguments

- graph_obj:

  A nonempty tbl_graph.

- target:

  Node names to evaluate. By default all nodes are evaluated.

- keep_isolates:

  Keep vertices left without edges, as in
  [`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md).

## Value

A list with `graph`, the original tbl_graph with eight node attributes
added or updated, `node_info` containing the evaluated rows, and
`topology`, a long table of before, after and loss values. Untested
vertices have missing deltas. The attributes are `delta_lcc`,
`delta_components`, `delta_connectivity` (natural connectivity),
`delta_efficiency`, `delta_degree`, `delta_density`,
`delta_transitivity` and `delta_modularity`.

## Details

Each deletion involves shortest paths and a dense eigenvalue
decomposition. Use `target` to restrict work on large graphs.

## Examples

``` r
g <- igraph::make_star(6, mode = "undirected")
igraph::V(g)$name <- letters[1:6]
result <- get_node_robustness(tidygraph::as_tbl_graph(g))
result$node_info
#>   name delta_lcc delta_components delta_connectivity delta_efficiency
#> 1    a 0.8333333               -4         0.80821148       0.66666667
#> 2    b 0.1666667                0         0.06395384      -0.03333333
#> 3    c 0.1666667                0         0.06395384      -0.03333333
#> 4    d 0.1666667                0         0.06395384      -0.03333333
#> 5    e 0.1666667                0         0.06395384      -0.03333333
#> 6    f 0.1666667                0         0.06395384      -0.03333333
#>   delta_degree delta_density delta_transitivity delta_modularity
#> 1   1.66666667    0.33333333                  0              NaN
#> 2   0.06666667   -0.06666667                  0          0.01125
#> 3   0.06666667   -0.06666667                  0          0.01125
#> 4   0.06666667   -0.06666667                  0          0.01125
#> 5   0.06666667   -0.06666667                  0          0.01125
#> 6   0.06666667   -0.06666667                  0          0.01125
```
