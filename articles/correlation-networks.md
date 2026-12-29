# Correlation-based Network Pipelines

## Overview

This vignette walks through the correlation-network family of builders
in `ggNetView`. These functions turn one or more numeric abundance /
expression tables into a unified, module-annotated graph object that can
be plotted directly with
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

Choose a builder according to your input and module labels.

- [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md)
  — single matrix, correlation network across its rows (e.g. OTUs,
  genes, metabolites).
- [`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md)
  detects modules across two feature matrices.
- [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md)
  uses the module labels you supply.
- [`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md)
  accepts two or more matrices.

All four return a `tidygraph` object carrying correlation sign, edge
weight, and a deterministic module assignment.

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

## 1. Single-matrix correlation network

[`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md)
expects a numeric matrix with **features in rows** and **samples in
columns**. The package ships `otu_rare_relative`, a relative-abundance
OTU table. For a fast example we subset to the 60 most abundant OTUs.

``` r

data(otu_rare_relative)

mat <- as.matrix(otu_rare_relative)
row_sums <- rowSums(mat)
mat <- mat[order(row_sums, decreasing = TRUE)[seq_len(60)], ]

graph_obj <- build_graph_from_mat(
  mat           = mat,
  method        = "cor",
  cor.method    = "spearman",
  proc          = "BH",
  r.threshold   = 0.6,
  p.threshold   = 0.05,
  module.method = "Fast_greedy",
  seed          = 1
)
#> The max module in network is 11 we use the 11  modules for next analysis

graph_obj
#> # A tbl_graph: 39 nodes and 67 edges
#> #
#> # An undirected simple graph with 10 components
#> #
#> # Node Data: 39 × 7 (active)
#>    name   modularity modularity2 modularity3 Modularity Degree Strength
#>    <chr>  <fct>      <ord>       <chr>       <ord>       <dbl>    <dbl>
#>  1 ASV_41 1          1           1           1              11     8.80
#>  2 ASV_39 1          1           1           1              11     8.65
#>  3 ASV_10 1          1           1           1              10     7.73
#>  4 ASV_6  1          1           1           1               9     7.21
#>  5 ASV_2  1          1           1           1               8     6.50
#>  6 ASV_17 1          1           1           1               8     6.44
#>  7 ASV_44 1          1           1           1               8     6.15
#>  8 ASV_56 1          1           1           1               7     5.07
#>  9 ASV_24 1          1           1           1               4     2.90
#> 10 ASV_62 1          1           1           1               4     2.92
#> # ℹ 29 more rows
#> #
#> # Edge Data: 67 × 5
#>    from    to weight correlation corr_direction
#>   <int> <int>  <dbl>       <dbl> <chr>         
#> 1    15    17  0.750       0.750 Positive      
#> 2    12    15  0.730       0.730 Positive      
#> 3     4     5  0.783       0.783 Positive      
#> # ℹ 64 more rows
```

### Choosing an inference method

The `method` argument selects how edges are inferred:

| `method` | Engine | P-values | Typical use |
|----|----|----|----|
| `"cor"` | [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html) | yes | General-purpose |
| `"Hmisc"` | [`Hmisc::rcorr()`](https://rdrr.io/pkg/Hmisc/man/rcorr.html) | yes | Large matrices, Pearson / Spearman only |
| `"WGCNA"` | [`WGCNA::corAndPvalue()`](https://rdrr.io/pkg/WGCNA/man/corAndPvalue.html) | yes | Gene co-expression |
| `"SPARCC"` | Internal Rcpp SparCC + bootstrap | yes | Compositional microbiome data |
| `"SpiecEasi"` | Internal Rcpp SpiecEasi (`mb` / `glasso`) | no | Sparse inverse-covariance |

Switch methods by changing a single argument — the rest of the pipeline
(`r.threshold`, module detection, attribute assembly) stays the same.

### Attaching taxonomy

Passing a node annotation table merges metadata onto the vertices. The
first column of the annotation must match the feature names.

``` r

data(tax_tab)

annot <- tax_tab[tax_tab$OTUID %in% rownames(mat), ]
graph_obj_annot <- build_graph_from_mat(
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

Downstream plots can now colour or facet by any taxonomy column
(`Phylum`, `Class`, …).

## 2. Visualising the network

[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
is the single plotting entry point. Edge colour follows correlation sign
automatically; node fill can be driven by `Modularity` or any column
attached via `node_annotation`.

``` r

ggNetView(
  graph_obj_annot,
  layout    = "fr",
  seed      = 1,
  node_size_range = c(2, 7),
  node_fill   = "Modularity",
  module_label     = FALSE
)
```

![](correlation-networks_files/figure-html/plot-single-1.png)

Swap layouts by changing the `layout` string — every layout uses the
supplied `seed` so figures are reproducible.

``` r

ggNetView(
  graph_obj_annot,
  layout    = "circle",
  seed      = 1,
  node_size_range = c(2, 7),
  node_fill   = "Modularity"
)
```

![](correlation-networks_files/figure-html/plot-single-circle-1.png)

## 3. Two-block (double-matrix) networks

Use
[`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md)
when you have two feature blocks measured on the same samples and want
edges that only cross between the two blocks (e.g. bacteria ↔︎ fungi, or
microbes ↔︎ metabolites).

Give features distinct IDs across matrices. The two matrices must
contain the same samples. The builder matches named columns and pairs
columns by position when either input has no sample names.

``` r

data(BASV_tab)
data(FASV_tab)

mat_b <- as.matrix(BASV_tab)
mat_f <- as.matrix(FASV_tab)

double_obj <- build_graph_from_double_mat(
  mat1          = mat_b,
  mat2          = mat_f,
  module.method = "Fast_greedy",
  seed          = 1
)
#> The max module in network is 4 we use the 4  modules for next analysis

double_obj
#> # A tbl_graph: 100 nodes and 2500 edges
#> #
#> # An undirected simple graph with 1 component
#> #
#> # Node Data: 100 × 9 (active)
#>    name   modularity modularity2 modularity3 Modularity Degree Segree Strength
#>    <chr>  <fct>      <fct>       <chr>       <fct>       <dbl>  <dbl>    <dbl>
#>  1 BASV3  1          1           1           1              50     50    12.5 
#>  2 BASV6  1          1           1           1              50     50     9.86
#>  3 BASV8  1          1           1           1              50     50    13.7 
#>  4 BASV13 1          1           1           1              50     50    13.6 
#>  5 BASV17 1          1           1           1              50     50    14.1 
#>  6 BASV19 1          1           1           1              50     50    13.2 
#>  7 BASV25 1          1           1           1              50     50    12.5 
#>  8 BASV26 1          1           1           1              50     50    12.9 
#>  9 BASV27 1          1           1           1              50     50    14.2 
#> 10 BASV31 1          1           1           1              50     50    14.8 
#> # ℹ 90 more rows
#> # ℹ 1 more variable: matrix_source <chr>
#> #
#> # Edge Data: 2,500 × 7
#>    from    to weight correlation corr_direction p_value p_adjusted
#>   <int> <int>  <dbl>       <dbl> <chr>            <dbl>      <dbl>
#> 1    15    57  0.338      -0.338 Negative        0.340           1
#> 2    57    90  0.648       0.648 Positive        0.0428          1
#> 3    16    57  0.162       0.162 Positive        0.655           1
#> # ℹ 2,497 more rows
```

The default keeps all finite cross-matrix Pearson correlations. Use
`matrix_source` to see which input each node came from.

``` r

ggNetView(
  double_obj,
  layout    = "fr",
  seed      = 1,
  node_size_range = c(2, 6),
  node_fill   = "matrix_source",
  module_label     = FALSE
)
```

![](correlation-networks_files/figure-html/plot-double-1.png)

### Filter pairs and inspect their p-values

Each filter is optional. A pair passes the magnitude filter when
`abs(correlation) >= r.threshold` and the significance filter when
`p_adjusted < p.threshold`. The adjustment includes all unique pairs in
the selected scope, including pairs later removed by the magnitude
filter. With `proc = "none"`, the significance filter uses raw p-values.

``` r

filtered <- build_graph_from_double_mat(
  mat_b, mat_f,
  transfrom.method = c("log2", "none"),
  method = "WGCNA", cor.method = "spearman",
  proc = "BH", r.threshold = 0.7
)
#> The max module in network is 13 we use the 13  modules for next analysis
edges <- get_info_from_graph(filtered)$edge_info
head(edges[order(edges$p_adjusted), ], 5)
#> # A tibble: 5 × 7
#>   from   to     weight correlation corr_direction  p_value p_adjusted
#>   <chr>  <chr>   <dbl>       <dbl> <chr>             <dbl>      <dbl>
#> 1 BASV4  FASV22  0.891       0.891 Positive       0.000542      0.339
#> 2 FASV12 BASV10  0.915      -0.915 Negative       0.000204      0.339
#> 3 BASV28 FASV34  0.891      -0.891 Negative       0.000542      0.339
#> 4 BASV28 FASV39  0.903      -0.903 Negative       0.000344      0.339
#> 5 BASV3  FASV29  0.855      -0.855 Negative       0.00164       0.585
sum(edges$p_adjusted < 0.05, na.rm = TRUE)
#> [1] 0
```

To enforce both thresholds, add `p.threshold = 0.05` to the call above.
With only ten samples, this example may return an empty graph. Check
[`igraph::ecount()`](https://r.igraph.org/reference/gsize.html) before
plotting a filtered graph.

For precomputed modules, supply a table with feature IDs in the first
column and labels in `Modularity`. The same filters are available.

``` r

data(double_mat_node_df_with_modularity)
known <- build_graph_from_double_mat_with_module(
  mat_b, mat_f, node_annotation = double_mat_node_df_with_modularity,
  r.threshold = 0.7, edge_scope = "cross"
)
#> The max module in network is 2 we use the 2  modules for next analysis
table(igraph::V(known)$matrix_source, igraph::V(known)$Modularity)
#>       
#>        Fungle Bacterial Others
#>   mat1      0        32      0
#>   mat2     34         0      0
```

## 4. Multi-block networks

[`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md)
is the natural extension to three or more blocks. It aligns the samples
shared by every input before transforming each matrix. Extra matrices
can be named or positional. A named extra matrix keeps its name as the
node source. Pass options by name.

``` r

set.seed(1)
nsamp <- 20
mat_a <- matrix(stats::rnorm(10 * nsamp), nrow = 10)
mat_b <- matrix(stats::rnorm(10 * nsamp), nrow = 10)
mat_c <- matrix(stats::rnorm(10 * nsamp), nrow = 10)
rownames(mat_a) <- paste0("A", seq_len(10))
rownames(mat_b) <- paste0("B", seq_len(10))
rownames(mat_c) <- paste0("C", seq_len(10))
colnames(mat_a) <- colnames(mat_b) <- colnames(mat_c) <-
  paste0("sample", seq_len(nsamp))

multi_obj <- build_graph_from_multi_mat(
  mat_a, mat_b, soil = mat_c,
  transfrom.method = c(mat1 = "scale", mat2 = "none", soil = "center"),
  edge_scope = "all",
  module.method = "Fast_greedy",
  seed          = 1
)
#> The max module in network is 4 we use the 4  modules for next analysis

multi_obj
#> # A tbl_graph: 30 nodes and 435 edges
#> #
#> # An undirected simple graph with 1 component
#> #
#> # Node Data: 30 × 9 (active)
#>    name  modularity modularity2 modularity3 Modularity Degree Segree Strength
#>    <chr> <fct>      <fct>       <chr>       <fct>       <dbl>  <dbl>    <dbl>
#>  1 A4    1          1           1           1              29     29     5.08
#>  2 B2    1          1           1           1              29     29     5.24
#>  3 B4    1          1           1           1              29     29     4.68
#>  4 B7    1          1           1           1              29     29     5.10
#>  5 B9    1          1           1           1              29     29     6.35
#>  6 C2    1          1           1           1              29     29     5.87
#>  7 C6    1          1           1           1              29     29     5.02
#>  8 C9    1          1           1           1              29     29     5.70
#>  9 C10   1          1           1           1              29     29     5.67
#> 10 A3    2          2           2           2              29     29     5.84
#> # ℹ 20 more rows
#> # ℹ 1 more variable: matrix_source <chr>
#> #
#> # Edge Data: 435 × 7
#>    from    to weight correlation corr_direction p_value p_adjusted
#>   <int> <int>  <dbl>       <dbl> <chr>            <dbl>      <dbl>
#> 1    18    19  0.343      -0.343 Negative         0.139          1
#> 2    10    18  0.257       0.257 Positive         0.274          1
#> 3     1    18  0.120      -0.120 Negative         0.615          1
#> # ℹ 432 more rows
```

The default `edge_scope = "cross"` only tests pairs from different
inputs. Here `"all"` also includes within-matrix pairs. The edge scope
determines which tests enter the adjustment, so changing it can change
adjusted p-values.

The correlation methods are `"cor"`, `"WGCNA"` and `"Hmisc"`. The first
two support Pearson, Spearman and Kendall. Hmisc supports Pearson and
Spearman. Use `"SPARCC"` or `"SpiecEasi"` only when the combined rows
form a meaningful single composition of nonnegative data. Both methods
fit the stacked inputs jointly before selecting edges by scope. Set
`sparcc_R` for SparCC resampling. SPIEC-EASI uses StARS selection with
`SpiecEasi.method = "mb"` or `"glasso"`, ignores the correlation and
p-value thresholds, and returns missing p-values.

## 5. Inspecting the result

All four builders return a `tidygraph` object, so node- and edge-level
tibbles are directly accessible via
[`get_graph_nodes()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_nodes.md)
and
[`get_info_from_graph()`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md):

``` r

head(get_graph_nodes(graph_obj))
#>     name modularity modularity2 modularity3 Modularity Degree Strength
#> 1 ASV_41          1           1           1          1     11 8.800914
#> 2 ASV_39          1           1           1          1     11 8.653297
#> 3 ASV_10          1           1           1          1     10 7.729325
#> 4  ASV_6          1           1           1          1      9 7.212516
#> 5  ASV_2          1           1           1          1      8 6.495174
#> 6 ASV_17          1           1           1          1      8 6.444404
lapply(get_info_from_graph(graph_obj), head, 3)
#> $node_info
#> # A tibble: 3 × 4
#>   name   Modularity Degree Strength
#>   <chr>  <ord>       <dbl>    <dbl>
#> 1 ASV_41 1              11     8.80
#> 2 ASV_39 1              11     8.65
#> 3 ASV_10 1              10     7.73
#> 
#> $edge_info
#> # A tibble: 3 × 5
#>   from   to     weight correlation corr_direction
#>   <chr>  <chr>   <dbl>       <dbl> <chr>         
#> 1 ASV_1  ASV_21  0.750       0.750 Positive      
#> 2 ASV_34 ASV_1   0.730       0.730 Positive      
#> 3 ASV_6  ASV_2   0.783       0.783 Positive
```

Every node carries:

- `Modularity` — top-k module label (`Others` bucket when many small
  modules)
- `Degree`, `Strength` — degree and weighted degree
- any column merged in through `node_annotation`

Every edge carries:

- `weight` — absolute correlation
- `correlation` — signed correlation
- `corr_direction` — `"Positive"` / `"Negative"`

## 6. Network topology

[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
computes global network metrics plus a bootstrap-based robustness
summary. It accepts either a pre-built graph object or a raw matrix — in
the latter case the builder is re-run internally so that the same
`r.threshold` / `p.threshold` / `method` combination is applied.

``` r

topo <- get_network_topology(graph_obj = graph_obj, bootstrap = 20)
names(topo)
#> [1] "topology"   "Robustness"
head(topo$topology)
#> # A tibble: 6 × 3
#>   Topology Target_network Random_nerwork
#>   <chr>             <dbl>          <dbl>
#> 1 Node            39             39     
#> 2 Edge            67             67     
#> 3 Degree           3.44           3.44  
#> 4 Distance         1.68           2.95  
#> 5 Diameter         4              6.45  
#> 6 Density          0.0904         0.0904
```

The return value is a list with at least two elements:

- `topology` — one row of global metrics (number of nodes / edges,
  average degree, clustering coefficient, modularity, …).
- `robustness` — bootstrap summary of how network-level metrics behave
  under random node removal, used to estimate stability.

For sample × feature designs (e.g. microbiome studies with many samples)
use
[`get_sample_subgraph_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph_topology.md)
or its `_parallel` variant to compute the same metrics per-sample.

## 7. Keystone detection with Zi-Pi

[`ggnetview_zipi()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_zipi.md)
classifies every node by its within-module connectivity (Zi) and
among-module participation coefficient (Pi). The default thresholds
(`Zi = 2.5`, `Pi = 0.62`) are those of Guimerà & Amaral (2005) and split
nodes into four roles:

- **Peripherals** — low Zi, low Pi
- **Connectors** — low Zi, high Pi
- **Module hubs** — high Zi, low Pi
- **Network hubs** — high Zi, high Pi

It takes a node table and an adjacency matrix — both of which are
accessible directly from a `ggNetView` graph object:

``` r

nodes_tbl <- get_graph_nodes(graph_obj)
adj_mat   <- get_graph_adjacency(graph_obj)

zipi <- ggnetview_zipi(
  nodes_bulk     = nodes_tbl,
  z_bulk_mat     = adj_mat,
  modularity_col = "Modularity",
  degree_col     = "Degree"
)

head(zipi$data[, c("name", "within_module_connectivities",
                   "among_module_connectivities", "type")])
#>     name within_module_connectivities among_module_connectivities        type
#> 1 ASV_41                   1.29567300                   0.1652893 Peripherals
#> 2 ASV_39                   1.29567300                   0.1652893 Peripherals
#> 3 ASV_10                   0.87648467                   0.1800000 Peripherals
#> 4  ASV_6                   0.45729635                   0.1975309 Peripherals
#> 5  ASV_2                   0.03810803                   0.2187500 Peripherals
#> 6 ASV_17                   0.03810803                   0.2187500 Peripherals
```

The `plot` element in the result is a ready-to-render Zi-Pi scatter plot
with the four quadrants shaded:

``` r

zipi$plot
```

![](correlation-networks_files/figure-html/zipi-plot-1.png)

## 8. Where to go next

- **Layout gallery**: pass any `layout = "..."` string accepted by
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  — there are 30+ deterministic layouts, including
  `"circular_modules_petal"`, `"cross_quadripartite_gephi"`, and
  `"star_concentric"`.
- **Module comparison across networks**: build a named list of graph
  objects and feed it to `get_network_topology(graph_obj_list = ...)` to
  get per-network metrics in one call; use
  [`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
  to visualise module composition side-by-side.
- **RMT thresholding**:
  [`ggNetView_RMT()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_RMT.md)
  picks a data-driven correlation threshold using random matrix theory —
  useful when you do not want to hand-tune `r.threshold`.
- **Multi-network rendering**:
  [`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md)
  /
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  plot several networks in a shared coordinate system with aligned
  modules.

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
#> [1] future_1.83.0   ggNetView_0.5.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] tidyselect_1.2.1      psych_2.6.9           WGCNA_1.74           
#>   [4] viridisLite_0.4.3     dplyr_1.2.1           farver_2.1.2         
#>   [7] viridis_0.6.5         S7_1.0.1              ggraph_2.2.2         
#>  [10] fastmap_1.2.0         tweenr_2.0.3          digest_0.6.39        
#>  [13] rpart_4.1.27          lifecycle_1.0.5       cluster_2.1.8.3      
#>  [16] survival_3.8-12       magrittr_2.0.5        compiler_4.6.2       
#>  [19] rlang_1.3.0           Hmisc_5.3-2           sass_0.5.0           
#>  [22] tools_4.6.2           igraph_2.3.4          utf8_1.2.6           
#>  [25] yaml_2.3.12           data.table_1.18.6.1   knitr_1.53           
#>  [28] labeling_0.4.3        graphlayouts_1.3.1    htmlwidgets_1.6.4    
#>  [31] mnormt_2.1.2          RColorBrewer_1.1-3    withr_3.0.3          
#>  [34] foreign_0.8-92        purrr_1.3.0           desc_1.4.3           
#>  [37] nnet_7.3-21           dynamicTreeCut_1.63-1 grid_4.6.2           
#>  [40] polyclip_1.10-7       preprocessCore_1.74.0 colorspace_2.1-4     
#>  [43] fastcluster_1.3.0     ggplot2_4.0.5         globals_0.21.0       
#>  [46] scales_1.4.0          iterators_1.0.14      MASS_7.3-66          
#>  [49] cli_3.6.6             rmarkdown_2.33        ragg_1.6.0           
#>  [52] generics_0.1.4        otel_0.3.0            future.apply_1.21.0  
#>  [55] rstudioapi_0.19.0     cachem_1.1.0          ggforce_0.6.0        
#>  [58] stringr_1.6.0         splines_4.6.2         parallel_4.6.2       
#>  [61] impute_1.86.0         matrixStats_1.6.0     base64enc_0.1-6      
#>  [64] vctrs_0.7.4           Matrix_1.7-6          jsonlite_2.1.0       
#>  [67] ggrepel_0.9.8         htmlTable_2.5.0       Formula_1.2-6        
#>  [70] listenv_1.2.0         systemfonts_1.3.6     foreach_1.5.2        
#>  [73] ggnewscale_0.5.2      tidyr_1.3.2           jquerylib_0.1.4      
#>  [76] parallelly_1.50.0     glue_1.8.1            pkgdown_2.2.1        
#>  [79] codetools_0.2-20      stringi_1.8.9         gtable_0.3.6         
#>  [82] tibble_3.3.1          pillar_1.11.1         htmltools_0.5.9      
#>  [85] R6_2.6.1              textshaping_1.1.0     doParallel_1.0.17    
#>  [88] tidygraph_1.3.1       evaluate_1.0.5        lattice_0.23-1       
#>  [91] backports_1.5.1       memoise_2.0.1         bslib_0.12.0         
#>  [94] Rcpp_1.1.2            checkmate_2.3.4       gridExtra_2.3.1      
#>  [97] nlme_3.1-171          xfun_0.64             fs_2.1.0             
#> [100] pkgconfig_2.0.3
```
