# Compare network membership and extract shared and exclusive subnetworks

Align nodes by name and edges by endpoint IDs. The core is the strict
intersection across all supplied graphs. An exclusive edge appears in
exactly one graph, even if both endpoints occur in several networks.

## Usage

``` r
get_network_overlap(graph_obj_list, reference = NULL)
```

## Arguments

- graph_obj_list:

  Named list of at least two simple `tbl_graph` or `igraph` objects with
  unique, nonempty node `name` attributes. All must have the same
  directedness. Empty graphs and isolates are allowed.

- reference:

  Optional group name. Use it as `group_a` against each other group. By
  default compare all pairs in list order. This selection does not
  restrict the networks used to compute frequencies or the core.

## Value

A list containing:

- `node_info` and `edge_info`: one row for each node or edge in the
  union. `n_networks` counts occurrences, `frequency` is the fraction of
  networks, `core` marks the intersection, and `unique_to` identifies
  exclusive items. `sign_changed` is true for both signs present, false
  for two or more observations of the same known sign, and missing for
  insufficient signs.

- `node_presence`, `edge_presence` and `edge_sign`: matrices aligned to
  the corresponding table rows, with one column per group. Signs are -1
  or 1, and missing for absent edges and unknown signs.

- `core_graph` and `unique_graph`: a shared `tbl_graph` and a named list
  of exclusive subnetworks. Shared nodes include isolates. Each
  exclusive subnetwork includes the group's exclusive nodes plus the
  endpoints of its exclusive edges. Annotations, modules and edge
  attributes come from the source graph (the reference or first group
  for the core). Degree and absolute strength are recalculated on
  outgoing edges for directed graphs. Modules are not re-estimated.
  Unannotated graphs use the package's `Others` label for plotting.

- `similarity`: pairwise counts, Jaccard similarities (intersection over
  union, missing if the union is empty), `signed_shared` and
  `sign_flips`.

- `settings`: group order, reference and directedness.

## Details

A change in sign keeps the edge in the intersection. Directed arcs are
distinct. Signs use `corr_direction` (Positive or Negative), then a
numeric `correlation`. A numeric `weight` is interpreted as signed only
for graphs lacking both attributes. Zero and missing correlations have
unknown sign. Unweighted graphs without sign information still
contribute to overlap. Membership differences describe the supplied
graphs. To test correlations with sample data, use
[`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md).

## See also

[`get_network_rewiring()`](https://jiawang1209.github.io/ggNetView/reference/get_network_rewiring.md),
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md).

## Examples

``` r
a <- build_graph_from_df(data.frame(from = c("A", "B"), to = c("B", "C"),
                                    weight = c(0.8, -0.7)))
#> The max module in network is 2 we use the 2  modules for next analysis
b <- build_graph_from_df(data.frame(from = c("B", "B"), to = c("A", "D"),
                                    weight = c(-0.9, 0.6)))
#> The max module in network is 2 we use the 2  modules for next analysis
x <- get_network_overlap(list(CK = a, N = b), reference = "CK")
x$similarity
#>   group_a group_b nodes_a nodes_b shared_nodes edges_a edges_b shared_edges
#> 1      CK       N       3       3            2       2       2            1
#>   node_jaccard edge_jaccard signed_shared sign_flips
#> 1          0.5    0.3333333             1          1
x$edge_info
#>   from to n_networks frequency  core unique_to n_positive n_negative
#> 1    A  B          2       1.0  TRUE      <NA>          1          1
#> 2    B  C          1       0.5 FALSE        CK          0          1
#> 3    B  D          1       0.5 FALSE         N          1          0
#>   sign_changed
#> 1         TRUE
#> 2           NA
#> 3           NA
```
