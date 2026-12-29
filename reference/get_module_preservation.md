# Compare module membership, internal density and hubs between graphs

Compare modules by overlapping node IDs, allowing different labels in
each network. Report one-to-one matches, splits, merges and
reorganizations.

## Usage

``` r
get_module_preservation(
  graph_obj_list,
  reference = NULL,
  module_col = "Modularity",
  min_overlap = 0.5,
  min_shared = 1L,
  alpha = NULL,
  hub_col = NULL,
  comparisons = c("all", "adjacent"),
  include_others = FALSE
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

  Node attribute holding nonmissing module labels.

- min_overlap:

  Minimum overlap divided by the smaller module size within the shared
  node universe. Must be in `[0, 1]`.

- min_shared:

  Minimum positive number of shared members for a match.

- alpha:

  Optional maximum BH-adjusted one-sided hypergeometric P value for a
  match. The default uses the two overlap thresholds alone.

- hub_col:

  Optional logical node column identifying hubs. By default all nodes
  tied for highest positive within-module degree are hubs. Directed
  graphs count incoming and outgoing internal edges.

- comparisons:

  With no reference, use all unordered pairs in input order (`"all"`) or
  only successive pairs (`"adjacent"`).

- include_others:

  Include modules labelled `"Others"` in reported matches and events.
  They always remain in the background for testing.

## Value

A list with:

- `summary`: counts of distinct events for each graph pair.

- `module_info`: one row per module and pair, with graph side, total and
  shared node counts, internal edges, density, hub count, match count,
  event ID (local to the graph pair) and status.

- `overlap`: tested module pairs. `sizeA` and `sizeB` count members in
  the shared universe. `retention_a` and `retention_b` divide the
  overlap by the respective full module sizes. Densities use all module
  members and unweighted edges, with `delta_density` equal to B minus A.
  Singleton density is undefined. `hub_retention` is the proportion of
  A's hubs that are also hubs of B in this pair, or `NA` if A has none.

- `settings`: graph pairs and selection criteria.

## Details

For each graph pair, the membership test uses the node intersection.
Modules without any shared nodes have no overlap test. BH correction
covers every tested module pair in that graph pair, including zero
overlaps. A match must pass every requested threshold.

Each connected component of the bipartite match graph defines one event.
One-to-one, one-to-many, many-to-one and many-to-many matches are called
`preserved`, `split`, `merged` and `reorganized`, respectively. Modules
with no members in the other graph are `disappeared` (A) or `emerged`
(B). Other modules without a match are `unmatched`. These are
descriptive classifications. A membership match does not test whether
the internal edges or hubs have been conserved.

## See also

[`get_node_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/get_node_role_transition.md),
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)

## Examples

``` r
data(ppi_example)
g <- build_graph_from_df(ppi_example$ppi)
sub <- igraph::delete_vertices(g, 1)
m <- get_module_preservation(list(full = g, subset = sub))
m$summary
#>   group_a group_b n_common preserved split merged reorganized disappeared
#> 1    full  subset       99        15     0      0           0           0
#>   emerged unmatched
#> 1       0         0
head(m$overlap)
#>   group_a group_b modA modB overlap sizeA sizeB overlap_coef     pvalue
#> 1    full  subset    1    1       1     1     1            1 0.01010101
#> 2    full  subset   10    1       0     2     1            0 1.00000000
#> 3    full  subset   11    1       0     2     1            0 1.00000000
#> 4    full  subset   12    1       0     2     1            0 1.00000000
#> 5    full  subset   13    1       0     2     1            0 1.00000000
#> 6    full  subset   14    1       0     2     1            0 1.00000000
#>         FDR full_size_a full_size_b retention_a retention_b density_a density_b
#> 1 0.1616162           2           1         0.5           1         1        NA
#> 2 1.0000000           2           1         0.0           0         1        NA
#> 3 1.0000000           2           1         0.0           0         1        NA
#> 4 1.0000000           2           1         0.0           0         1        NA
#> 5 1.0000000           2           1         0.0           0         1        NA
#> 6 1.0000000           2           1         0.0           0         1        NA
#>   delta_density hubs_a hubs_b retained_hubs hub_retention matched
#> 1            NA      2      0             0             0    TRUE
#> 2            NA      2      0             0             0   FALSE
#> 3            NA      2      0             0             0   FALSE
#> 4            NA      2      0             0             0   FALSE
#> 5            NA      2      0             0             0   FALSE
#> 6            NA      2      0             0             0   FALSE
```
