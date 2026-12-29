# Build a two-matrix network with user-supplied modules

Build a two-matrix network with user-supplied modules

## Usage

``` r
build_graph_from_double_mat_with_module(
  mat1,
  mat2,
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

  Numeric matrices or data frames with features in rows and samples in
  columns. The two matrices must have the same samples. Named samples
  are aligned by ID. If either input lacks sample names, columns are
  paired by position. Use unique feature IDs across both inputs and the
  same IDs in the first column of `node_annotation`.

- node_annotation:

  A data frame with feature IDs in the first column and a `Modularity`
  column giving the module for every node. Module sizes are ranked after
  filtering the network. For compatibility, the default unfiltered
  Pearson network with supplied modules retains pairs with undefined
  correlations as missing weights. Setting either threshold removes such
  pairs.

- directed:

  If `TRUE`, cross-matrix edges run from `mat1` to `mat2`. Within a
  matrix both directions are returned.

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
data(BASV_tab)
data(FASV_tab)
data(double_mat_node_df_with_modularity)
obj <- build_graph_from_double_mat_with_module(
  BASV_tab, FASV_tab, node_annotation = double_mat_node_df_with_modularity,
  cor.method = "spearman", r.threshold = 0.5, proc = "BH"
)
#> The max module in network is 2 we use the 2  modules for next analysis
```
