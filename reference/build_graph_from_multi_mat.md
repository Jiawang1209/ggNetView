# Build a network from two or more feature matrices

Build a network from two or more feature matrices

## Usage

``` r
build_graph_from_multi_mat(
  mat1,
  mat2,
  ...,
  module.method = c("Fast_greedy", "Walktrap", "Edge_betweenness", "Spinglass"),
  node_annotation = NULL,
  directed = FALSE,
  top_modules = 15,
  seed = 1115,
  transfrom.method = "none",
  r.threshold = NULL,
  p.threshold = NULL,
  method = "cor",
  cor.method = "pearson",
  proc = "holm",
  SpiecEasi.method = "mb",
  sparcc_R = 20,
  edge_scope = "cross",
  keep_stats = FALSE
)
```

## Arguments

- mat1, mat2:

  Numeric matrices with features in rows and samples in columns.
  Features must have distinct IDs across all inputs. Only samples shared
  by all inputs are used, in the order of `mat1`.

- ...:

  More feature matrices, named or positional. Name all non-matrix
  arguments after `...` explicitly. Named extra matrices supply the
  corresponding `matrix_source` labels.

- module.method:

  Community detection algorithm. Choices are `"Fast_greedy"`,
  `"Walktrap"`, `"Edge_betweenness"` and `"Spinglass"`. Fast greedy uses
  an undirected projection. Spin glass is applied to each connected
  component separately.

- node_annotation:

  Optional data frame with feature IDs in its first column and node
  annotations in the remaining columns.

- directed:

  If `TRUE`, return both directions for each retained pair. Both arcs
  share one statistical test.

- top_modules:

  Number of largest modules to retain. Smaller modules are labelled
  `"Others"`. Use `Inf` to keep all modules.

- seed:

  Random seed for reproducible transformations and inference.

- transfrom.method:

  One transformation for every matrix or one per input in order, e.g.
  `c("log2", "none")`. Named vectors are matched to the matrix sources.
  Choices are `"none"`, `"scale"`, `"center"`, `"log2"`, `"log10"`,
  `"ln"`, `"rrarefy"` and `"rrarefy_relative"`. The spelling follows
  [`build_graph_from_mat`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).

- r.threshold:

  Optional minimum absolute correlation (inclusive). `NULL` disables
  this filter.

- p.threshold:

  Optional upper bound on the adjusted p-value (strict). `NULL` disables
  this filter. Use `proc = "none"` to filter raw p-values.

- method:

  One of `"cor"` (the default, using
  [`psych::corr.test`](https://rdrr.io/pkg/psych/man/corr.test.html)),
  `"WGCNA"`, `"Hmisc"`, `"SPARCC"` or `"SpiecEasi"`.

- cor.method:

  Correlation method for `"cor"` and `"WGCNA"`. Choose `"pearson"`,
  `"spearman"` or `"kendall"`. `"Hmisc"` supports Pearson and Spearman
  only.

- proc:

  Multiplicity adjustment from
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"holm"`). Other choices are `"hochberg"`, `"hommel"`, `"bonferroni"`,
  `"BH"`, `"BY"`, `"fdr"` and `"none"`.

- SpiecEasi.method:

  Use `"mb"` (symmetrised regression coefficients) or `"glasso"`
  (partial correlations) for SPIEC-EASI.

- sparcc_R:

  Number of resampling replicates for SparCC p-values.

- edge_scope:

  Use `"cross"` for edges between different matrices only (default), or
  `"all"` to include within-matrix pairs too.

- keep_stats:

  Set to `TRUE` to also keep the number of matched, non-missing samples
  per pair (`n_obs`) and record the build settings for
  [`get_info_from_graph`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md).
  The two p-value columns remain available by default.

## Value

A `tbl_graph`. The node field `matrix_source` identifies the input
matrix (`"mat1"`, `"mat2"`, etc.). A conflicting annotation is retained
with an `_annotation` suffix. Edges carry `correlation`, its absolute
`weight`, `corr_direction`, the raw `p_value` and the adjusted
`p_adjusted`. Isolated nodes are removed. If no edges remain the result
is an empty graph.

## Details

Legacy calls retain all finite cross-matrix Pearson correlations. Each
transformation is applied separately after aligning samples. The
p-values for all unique feature pairs in the selected scope are adjusted
together before either threshold is applied. A missing p-value cannot
pass an active significance filter.

SparCC and SPIEC-EASI jointly fit the stacked matrices before selecting
the requested pairs. Use these methods only for nonnegative inputs that
can be interpreted as a single composition. SPIEC-EASI uses the nonzero
StARS-selected estimates. It ignores both thresholds and `proc` and
returns `NA` in both p-value columns.

## Examples

``` r
# \donttest{
set.seed(1)
mat1 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
mat2 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
mat3 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
rownames(mat1) <- paste0("A", seq_len(10))
rownames(mat2) <- paste0("B", seq_len(10))
rownames(mat3) <- paste0("C", seq_len(10))
colnames(mat1) <- colnames(mat2) <- colnames(mat3) <-
  paste0("sample", seq_len(20))
obj <- build_graph_from_multi_mat(
  mat1          = mat1,
  mat2          = mat2,
  mat3,
  module.method = "Fast_greedy"
)
#> The max module in network is 5 we use the 5  modules for next analysis
obj
#> # A tbl_graph: 30 nodes and 300 edges
#> #
#> # An undirected simple graph with 1 component
#> #
#> # Node Data: 30 × 9 (active)
#>    name  modularity modularity2 modularity3 Modularity Degree Segree Strength
#>    <chr> <fct>      <fct>       <chr>       <fct>       <dbl>  <dbl>    <dbl>
#>  1 A1    1          1           1           1              20     20     4.27
#>  2 A6    1          1           1           1              20     20     4.15
#>  3 A9    1          1           1           1              20     20     3.53
#>  4 B2    1          1           1           1              20     20     3.35
#>  5 B6    1          1           1           1              20     20     4.02
#>  6 B8    1          1           1           1              20     20     4.18
#>  7 C3    1          1           1           1              20     20     2.79
#>  8 C5    1          1           1           1              20     20     2.69
#>  9 C6    1          1           1           1              20     20     2.99
#> 10 C10   1          1           1           1              20     20     3.63
#> # ℹ 20 more rows
#> # ℹ 1 more variable: matrix_source <chr>
#> #
#> # Edge Data: 300 × 7
#>    from    to weight correlation corr_direction p_value p_adjusted
#>   <int> <int>  <dbl>       <dbl> <chr>            <dbl>      <dbl>
#> 1     1    18  0.347      -0.347 Negative        0.134           1
#> 2     1     4  0.156      -0.156 Negative        0.510           1
#> 3     1    29  0.452      -0.452 Negative        0.0453          1
#> # ℹ 297 more rows
# }
```
