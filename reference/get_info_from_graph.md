# Extract node and edge information from graph object

Extract node and edge information from graph object

## Usage

``` r
get_info_from_graph(graph_obj)
```

## Arguments

- graph_obj:

  An graph object from build_graph_from_mat or build_graph_from_df. The
  network object to be visualized.

## Value

A list containing `node_info` and `edge_info`. Matrix networks include
`matrix_source` on nodes and `p_value` and `p_adjusted` on edges when
present. For matrix builders called with `keep_stats = TRUE`, the edge
table also includes `n_obs`. The additional `settings` component records
the original method, transformation, adjustment, filters, sample size,
eligible pairs (`candidate_pairs`), pairs with finite raw p-values
(`tested_pairs`), and IDs removed as isolates after input preprocessing.
These describe the original construction even if the graph was
subsequently subset. For a differential graph from
[`get_differential_network`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md),
the edge table includes both correlations, their difference, uncertainty
and test results for retained edges.

## Examples

``` r
data(adjacency_matrix_example)
set.seed(1)
idx <- sample(ncol(adjacency_matrix_example), 80)
obj <- build_graph_from_adj_mat(adjacency_matrix_example[idx, idx])
#> The max module in network is 3 we use the 3  modules for next analysis
info <- get_info_from_graph(obj)
names(info)
#> [1] "node_info" "edge_info"
head(info$node_info)
#> # A tibble: 6 × 4
#>   name     Modularity Degree Strength
#>   <chr>    <ord>       <dbl>    <dbl>
#> 1 ASV_1029 1               1    0.808
#> 2 ASV_1655 1               1    0.808
#> 3 ASV_1848 2               1    0.809
#> 4 ASV_1120 2               1    0.809
#> 5 ASV_2230 3               1    0.857
#> 6 ASV_2437 3               1    0.857
head(info$edge_info)
#> # A tibble: 3 × 5
#>   from     to       weight correlation corr_direction
#>   <chr>    <chr>     <dbl>       <dbl> <chr>         
#> 1 ASV_1029 ASV_1655  0.808       0.808 Positive      
#> 2 ASV_1848 ASV_1120  0.809       0.809 Positive      
#> 3 ASV_2230 ASV_2437  0.857       0.857 Positive      
```
