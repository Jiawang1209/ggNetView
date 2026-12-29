# Separate edge changes among shared nodes from node turnover

Compare the observed connections of two or more networks by node name. A
gain or loss between shared nodes is classified as rewiring. A changed
edge involving an added or lost node is attributed to turnover. These
descriptions of filtered graphs do not test for differential
associations.

## Usage

``` r
get_network_rewiring(graph_obj_list, reference = NULL)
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

- `summary`: a row per pair with counts of retained, gained and lost
  edges, `signed_shared` (retained edges with both signs known),
  `sign_flips`, and `beta_total`, `beta_rewiring` and `beta_turnover`.

- `node_info`: one row per node and comparison. `status` is shared,
  gained or lost. `neighbor_jaccard` is the retained fraction of all
  incident connections seen in either network. `rewiring` is the
  fraction changed among connections with both endpoints shared. Both
  ratios are missing for absent nodes and for empty denominators.

- `edge_info`: endpoint IDs, signs, edge status (retained, gained or
  lost), `change` (retained, rewiring or turnover), and `sign_flip`
  (missing unless both signs are known) for each pairwise union.

- `settings`: group order, reference and directedness.

## Details

For each comparison from A to B let D be the number of edges in A plus
the number in B. The total Sorensen dissimilarity is the number of
gained and lost edges divided by D. The rewiring and turnover
contributions use the same denominator and sum to the total. In
particular, the rewiring contribution is not a dissimilarity normalized
only over shared nodes. All three quantities are missing when both
graphs have no edges.

Sign reversals are recorded separately on retained edges; they do not
increase the number of lost or gained edges. Directed graphs distinguish
incoming and outgoing connections to the same neighbour. Reversing a
single arc therefore loses one connection and gains one at each
endpoint.

## See also

[`get_network_overlap()`](https://jiawang1209.github.io/ggNetView/reference/get_network_overlap.md)
for sign conventions and extracted graphs,
[`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md)
for testing differences using sample data.

## Examples

``` r
a <- build_graph_from_df(data.frame(from = c("A", "B"), to = c("B", "C")))
#> The max module in network is 2 we use the 2  modules for next analysis
b <- build_graph_from_df(data.frame(from = c("A", "C", "B"), to = c("B", "A", "D")))
#> The max module in network is 2 we use the 2  modules for next analysis
x <- get_network_rewiring(list(CK = a, N = b))
x$summary
#>   group_a group_b shared_nodes retained gained lost signed_shared sign_flips
#> 1      CK       N            3        1      2    1             1          0
#>   beta_total beta_rewiring beta_turnover
#> 1        0.6           0.4           0.2
x$node_info
#>   group_a group_b name status degree_a degree_b retained gained lost
#> 1      CK       N    A shared        1        2        1      1    0
#> 2      CK       N    B shared        2        2        1      1    1
#> 3      CK       N    C shared        1        1        0      1    1
#> 4      CK       N    D gained       NA        1        0      1    0
#>   signed_shared sign_flips neighbor_jaccard rewiring
#> 1             1          0        0.5000000      0.5
#> 2             1          0        0.3333333      0.5
#> 3             0          0        0.0000000      1.0
#> 4             0          0               NA       NA
```
