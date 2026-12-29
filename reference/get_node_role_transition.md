# Track node roles across networks

Match node names across graphs and compare their Zi-Pi roles or a custom
classification. Roles are computed separately on the full input graphs.
An absent node is distinct from an isolate.

## Usage

``` r
get_node_role_transition(
  graph_obj_list,
  reference = NULL,
  module_col = "Modularity",
  zi_threshold = 2.5,
  pi_threshold = 0.62,
  role_col = NULL,
  comparisons = c("all", "adjacent")
)
```

## Arguments

- graph_obj_list:

  A named list of at least two simple graphs with unique vertex names,
  as returned by the network builders.

- reference:

  Optional group name. Compare this graph with every other graph,
  keeping the reference as group A.

- module_col:

  Node column of nonmissing module labels used for Zi-Pi.

- zi_threshold, pi_threshold:

  Numeric cutoffs passed to
  [`ggnetview_zipi()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_zipi.md).

- role_col:

  Optional node column containing custom role labels. When supplied, no
  module assignment or Zi-Pi calculation is required.

- comparisons:

  With no reference, use all unordered pairs in input order (`"all"`) or
  only successive pairs (`"adjacent"`).

## Value

A list with `node_info` (per-graph scores), `transitions` (one row per
pair and node in its union), `counts` (observed role pairs with counts
and fractions of the union), and `settings`. A missing role denotes
absence from that graph. Status is `retained`, `changed`, `gained` or
`lost` from group A to B. Counts describe graph membership and do not
test for differential associations.

## Details

[`ggnetview_zipi()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_zipi.md)
uses nonzero finite entries in
[`get_graph_adjacency()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_adjacency.md).
For a directed network, Zi and Pi use outgoing adjacency. Pi is zero for
nodes with no outgoing neighbours. Modules of size one or constant
internal degree have Zi zero. Threshold ties enter the high category.
Custom classifications have missing `zi`, `pi` and `module` fields.

## See also

[`ggnetview_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_role_transition.md),
[`get_module_preservation()`](https://jiawang1209.github.io/ggNetView/reference/get_module_preservation.md)

## Examples

``` r
ig <- igraph::make_graph("Zachary")
igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
g <- build_graph_from_igraph(ig)
#> The max module in network is 3 we use the 3  modules for next analysis
sub <- igraph::delete_vertices(g, 1)
roles <- get_node_role_transition(list(full = g, subset = sub))
roles$counts
#>   group_a group_b      role_a      role_b   status  n   fraction
#> 1    full  subset  Connectors Peripherals  changed  1 0.02941176
#> 2    full  subset Module hubs        <NA>     lost  1 0.02941176
#> 3    full  subset Peripherals  Connectors  changed  1 0.02941176
#> 4    full  subset Peripherals Module hubs  changed  1 0.02941176
#> 5    full  subset Peripherals Peripherals retained 30 0.88235294
```
