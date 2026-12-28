
<!-- README.md and README.html are generated from README.Rmd. Edit the source file. -->

# ggNetView <img src="man/figures/logo.png" align="right" width="176" alt="ggNetView logo" />

**ggNetView** is an R package for building, analyzing and plotting biological networks. Start with a feature table or combine several datasets, identify modules, and compare their associations with environmental variables. The plots are ggplot objects you can customize and export.

[User manual](https://jiawang1209.github.io/ggNetView-manual/) · [GitHub](https://github.com/Jiawang1209/ggNetView) · [Software archive on Zenodo](https://doi.org/10.5281/zenodo.20175075) · [Release notes](NEWS.md)

## Citation

Liu, Y., & Wang, C. (2026). ggNetView: An R package for reproducible biological network analysis and visualization. *Methods in Ecology and Evolution*, 17, 3405–3417. [https://doi.org/10.1111/2041-210x.70446](https://doi.org/10.1111/2041-210x.70446)

Run `citation("ggNetView")` in R for the reference and BibTeX entry.

## Quick start

[Install ggNetView](#installation), [choose a graph builder](#choosing-a-graph-builder), then follow [Example 1](#example-1-building-and-plotting-a-network) from the bundled data to a PDF. The examples share a single R session.

| Task | Examples |
|----|----|
| Build and inspect a network | [1. Plot a network](#example-1-building-and-plotting-a-network) · [Module outlines](#module-outlines) · [2. Extract a subgraph](#example-2-extracting-a-subgraph) |
| Choose a layout and control spacing | [Rings and packed disks](#plot-the-network) · [ForceAtlas2 and automatic node spacing](#forceatlas2-and-automatic-node-spacing) · [Layout gallery](vignettes/layout-gallery.Rmd) |
| Explore environmental associations | [3. Pearson correlations](#example-3-species-and-environmental-variables) · [4. Filter links](#example-4-filtering-links-and-changing-colors) · [5. Module correlations and Mantel tests](#example-5-modules-and-the-environment) |
| Compare and analyze networks | [6. Compare groups](#example-6-comparing-networks-across-groups) · [7. Network topology](#example-7-network-topology-and-robustness) · [8. Zi-Pi roles](#example-8-zi-pi-node-roles) · [9. RMT threshold](#example-9-selecting-a-correlation-threshold) |

## Installation

Use **R 4.2 or later** and a C++ toolchain for source installation. These examples use ggNetView 0.4.0. To install this exact checkout, run `R CMD INSTALL .` in the project directory after installing the [dependencies](DESCRIPTION), including `mascarade` (at least 0.3.2).

To install the latest version available on GitHub, run the following in R.

``` r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Jiawang1209/ggNetView", upgrade = "never")
```

<details>

<summary>

Install dependencies separately or add optional tools
</summary>

To prepare an R library in advance, install any missing dependencies from CRAN. If WGCNA reports missing Bioconductor dependencies, install `impute` and `preprocessCore` with BiocManager first.

``` r
cran_pkgs <- c(
  "dplyr", "FNN", "future", "future.apply", "ggforce", "ggnewscale",
  "ggplot2", "ggraph", "ggrepel", "huge", "igraph", "lifecycle", "magrittr",
  "mascarade", "MASS", "Matrix", "patchwork", "progressr", "psych", "purrr",
  "Rcpp", "RcppArmadillo", "readr", "rlang", "scales", "scatterpie",
  "stringr", "tibble", "tidygraph", "tidyr", "vegan", "WGCNA"
)
new_pkgs <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(new_pkgs)) install.packages(new_pkgs)
```

The following packages support optional analyses, vignettes and tests.

``` r
optional <- c("boot", "devtools", "dynamicTreeCut", "Hmisc", "influential", "qgraph",
              "RobustRankAggreg", "knitr", "rmarkdown", "testthat")
missing_pkgs <- setdiff(optional, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs)
```

</details>

## Choosing a graph builder

Arrange **features in rows** and **samples in columns**. Give each feature a unique ID across all matrices. Put these IDs in the first column of `node_annotation`.

| Input | Function | How modules are assigned |
|----|----|----|
| One matrix | `build_graph_from_mat()` | Detect communities in a single network |
| Two matrices with the same samples | `build_graph_from_double_mat()` | Detect communities across both feature sets |
| Two matrices with known modules | `build_graph_from_double_mat_with_module()` | Read the `Modularity` column of `node_annotation` |
| Two or more matrices | `build_graph_from_multi_mat()` | Align shared samples and detect communities across feature sets |

The two-matrix and multi-matrix builders default to Pearson correlations between matrices with both filters off. Set `edge_scope = "all"` to include within-matrix pairs. Set `r.threshold` for absolute correlation and `p.threshold` for adjusted p-values. The adjustment specified by `proc` applies to all unique pairs in scope before filtering.

The builders support `"cor"`, `"WGCNA"`, `"Hmisc"`, `"SPARCC"` and `"SpiecEasi"`. SPIEC-EASI keeps nonzero model estimates and ignores `r.threshold`, `p.threshold` and `proc`. It returns no pairwise p-values. For multiple inputs, use `transfrom.method` to specify one transformation per matrix. Inspect `matrix_source` on nodes and `p_value` and `p_adjusted` on edges. See the [network construction guide](vignettes/correlation-networks.Rmd) for details.

## Example 1. Building and plotting a network

### Load the packages

``` r
library(ggplot2)
library(ggnewscale)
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
#> Version: 0.4.0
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

### Inspect the data

The three abundance tables show raw counts, rarefied counts and relative abundance after rarefaction. The graph uses `otu_rare_relative`.

``` r
data("otu_tab")  # raw feature counts
otu_tab[1:5, 1:5]
#>        KO1  KO2  KO3  KO4  KO5
#> ASV_1 1113 1968  816 1372 1062
#> ASV_2 1922 1227 2355 2218 2885
#> ASV_3  568  460  899  902 1226
#> ASV_4 1433  400  535  759 1287
#> ASV_6  882  673  819  888 1475
```

``` r
data("otu_rare")  # rarefied counts
otu_rare[1:5, 1:5]
#>        KO1  KO2  KO3  KO4  KO5
#> ASV_1  992 1636  604 1084  806
#> ASV_2 1725 1018 1814 1743 2196
#> ASV_3  520  389  687  701  932
#> ASV_4 1280  328  425  580 1004
#> ASV_6  794  557  633  706 1142
```

``` r
data("otu_rare_relative")  # relative abundance after rarefaction
otu_rare_relative[1:5, 1:5]
#>              KO1        KO2        KO3        KO4        KO5
#> ASV_1 0.03306667 0.05453333 0.02013333 0.03613333 0.02686667
#> ASV_2 0.05750000 0.03393333 0.06046667 0.05810000 0.07320000
#> ASV_3 0.01733333 0.01296667 0.02290000 0.02336667 0.03106667
#> ASV_4 0.04266667 0.01093333 0.01416667 0.01933333 0.03346667
#> ASV_6 0.02646667 0.01856667 0.02110000 0.02353333 0.03806667
```

The first column of `tax_tab`, `OTUID`, matches the row names of the abundance table.

``` r
data("tax_tab")
tax_tab[1:5, 1:5]
#> # A tibble: 5 × 5
#>   OTUID  Kingdom  Phylum          Class          Order
#>   <chr>  <chr>    <chr>           <chr>          <chr>
#> 1 ASV_2  Archaea  Thaumarchaeota  Unassigned     Nitrososphaerales
#> 2 ASV_3  Bacteria Verrucomicrobia Spartobacteria Unassigned
#> 3 ASV_31 Bacteria Actinobacteria  Actinobacteria Actinomycetales
#> 4 ASV_27 Archaea  Thaumarchaeota  Unassigned     Nitrososphaerales
#> 5 ASV_9  Bacteria Unassigned      Unassigned     Unassigned
```

### Build the graph

Keep pairs with an absolute Pearson correlation of at least 0.7 and a Benjamini–Hochberg adjusted p-value below 0.05. The argument name `transfrom.method` follows the package API. Use `"none"` here because the input already contains relative abundances.

``` r
obj <- build_graph_from_mat(
  mat = otu_rare_relative,
  transfrom.method = "none",
  method = "WGCNA",
  cor.method = "pearson",
  proc = "BH",
  r.threshold = 0.7,
  p.threshold = 0.05,
  node_annotation = tax_tab  # feature IDs in the first column
)

obj
#> # A tbl_graph: 1951 nodes and 8732 edges
#> #
#> # An undirected simple graph with 120 components
#> #
#> # Node Data: 1,951 × 14 (active)
#>    name   modularity modularity2 modularity3 Modularity Degree Strength Kingdom Phylum
#>    <chr>  <fct>      <ord>       <chr>       <ord>       <dbl>    <dbl> <chr>   <chr>
#>  1 ASV_9… 1          1           1           1              57     49.7 Bacter… Prote…
#>  2 ASV_7… 1          1           1           1              55     46.4 Bacter… Acido…
#>  3 ASV_2… 1          1           1           1              53     46.6 Bacter… Prote…
#>  4 ASV_6… 1          1           1           1              51     42.7 Bacter… Actin…
#>  5 ASV_7… 1          1           1           1              51     44.9 Bacter… Acido…
#>  6 ASV_1… 1          1           1           1              50     43.8 Bacter… Acido…
#>  7 ASV_5… 1          1           1           1              49     43.6 Bacter… Unass…
#>  8 ASV_6… 1          1           1           1              49     43.7 Bacter… Prote…
#>  9 ASV_6… 1          1           1           1              49     42.9 Bacter… Verru…
#> 10 ASV_1… 1          1           1           1              49     43.6 Bacter… Prote…
#> # ℹ 1,941 more rows
#> # ℹ 5 more variables: Class <chr>, Order <chr>, Family <chr>, Genus <chr>,
#> #   Species <chr>
#> #
#> # Edge Data: 8,732 × 5
#>    from    to weight correlation corr_direction
#>   <int> <int>  <dbl>       <dbl> <chr>
#> 1  1656  1703  0.793       0.793 Positive
#> 2   782   787  0.895       0.895 Positive
#> 3   395   787  0.864       0.864 Positive
#> # ℹ 8,729 more rows
```

### Plot the network

Both plots use `layout_module = "adjacent"` to keep nodes from the same module close together. The first uses `layout = "gephi"` to place nodes on concentric rings.

``` r
p1 <- ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  group_by = "Modularity",       # define groups
  node_fill = "Modularity",      # color nodes by group
  node_size_range = c(1, 5),
  center = FALSE,                # allow a random starting position
  node_jitter = FALSE,           # keep nodes on the rings
  shrink = 0.9,
  edge_alpha = 0.2,
  edge_color = "#d9d9d9"
)

p1
```

<img src="man/figures/README-unnamed-chunk-8-1.png" alt="Network with nodes colored by module and gray edges" width="100%" style="display: block; margin: auto;" />

Change only `layout` to `"pack"` to arrange the same nodes in a compact disk. The colors still identify the same modules. See the [layout gallery](vignettes/layout-gallery.Rmd) for more options.

``` r
p1_pack <- ggNetView(
  graph_obj = obj,
  layout = "pack",
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Modularity",
  node_size_range = c(1, 5),
  center = FALSE,
  node_jitter = FALSE,
  shrink = 0.9,
  edge_alpha = 0.2,
  edge_color = "#d9d9d9"
)

p1_pack
```

<img src="man/figures/README-pack-adjacent-1.png" alt="Network packed into a disk with neighboring nodes from the same module shown in the same color" width="100%" style="display: block; margin: auto;" />

Save the two plots as separate PDFs in the `Output` directory.

``` r
dir.create("Output", recursive = TRUE, showWarnings = FALSE)
ggsave(filename = "Output/p1.pdf", plot = p1, height = 10, width = 10)
ggsave(filename = "Output/p1_pack.pdf", plot = p1_pack, height = 10, width = 10)
```

### ForceAtlas2 and automatic node spacing

With `layout = "forceatlas2"`, connected nodes attract each other. This example uses the same 1,951 nodes, 8,732 edges and module assignments as the ring and disk layouts above.

The 15 main modules each have a distinct color. Edges within a module share its color, so you can follow the gray-blue links between groups. Gray nodes belong to smaller modules grouped under `Others`.

``` r
module_colors <- setNames(
  c("#146AAA", "#F09621", "#00A18A", "#E64B5C", "#7952BC",
    "#05A9D1", "#CC4780", "#5C973D", "#F36F3F", "#966043",
    "#4D57A8", "#CA9231", "#06776D", "#A453AF", "#91B737", "#99ACBF"),
  c(1:15, "Others")
)

# Give each edge a color group without changing the original graph.
links <- igraph::as_edgelist(obj, names = FALSE)
module <- as.character(igraph::V(obj)$Modularity)
left <- module[links[, 1]]
right <- module[links[, 2]]
fa2_graph <- igraph::set_edge_attr(
  obj, "link_group", value = ifelse(left == right, left, "between")
)

p_fa2 <- ggNetView(
  graph_obj = fa2_graph,
  layout = "forceatlas2",
  seed = 1115,
  iterations = 800,
  strong_gravity = TRUE,
  gravity = 0.08,
  group_by = "Modularity",
  module_strength = 1.25,
  node_fill = "Modularity",
  node_fill_values = module_colors,
  node_size_range = c(0.8, 2.2),
  node_color = "white",
  node_stroke = 0.12,
  edge_color = "link_group",
  edge_color_values = c(module_colors, between = "#465F7B"),
  edge_width = 0.18,
  edge_alpha = 0.21,
  prevent_overlap = TRUE,
  overlap_padding = 0.25
) +
  labs(title = NULL) +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))

p_fa2
```

<img src="man/figures/README-forceatlas2-1.png" alt="ForceAtlas2 layout with nodes sized by degree, colored links within modules and gray-blue links between groups" width="100%" style="display: block; margin: auto;" />

`module_strength = 1.25` pulls nodes toward the centers of their assigned modules. The visible separation therefore reflects the supplied labels. Try `0.5` for a looser arrangement or `0` to remove this extra pull. See `?forceatlas2` for gravity, repulsion and LinLog settings.

You can also use `prevent_overlap = TRUE` with other layouts. After any jitter, ggNetView uses the panel dimensions, node sizes and strokes to separate nodes. Here the requested gap is 0.25 mm. Saving the same plot at a new size recalculates that spacing without repeating the simulation.

``` r
ggsave("Output/forceatlas2-small.pdf", p_fa2, width = 12, height = 12, units = "cm")
ggsave("Output/forceatlas2-large.pdf", p_fa2, width = 18, height = 18, units = "cm")
```

Leave `overlap_span_mm` unset for automatic spacing. If the panel is too small, reduce `node_size_range` or enlarge the output. See `?ggNetView` for fixed coordinates and `return_layout`.

### Module outlines

`ggNetView()` leaves module outlines off by default. Set `module_outline = TRUE` to draw the default **spline** boundary around each eligible module. In this plot, edge colors show the sign of the correlation and labels identify modules.

``` r
p2 <- ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Modularity",
  node_size_range = c(1, 5),
  center = FALSE,
  node_jitter = TRUE,
  node_jitter_sd = 0.15,
  edge_color = "corr_direction",  # distinguish positive and negative links
  shrink = 0.9,
  edge_alpha = 0.2,
  module_outline = TRUE,         # spline by default
  module_label = TRUE
)

p2
```

<img src="man/figures/README-unnamed-chunk-9-1.png" alt="Labeled modules with spline boundaries and edges colored by correlation sign" width="100%" style="display: block; margin: auto;" />

``` r
ggsave(filename = "Output/p2.pdf", plot = p2, height = 15, width = 15)
```

| `module_outline_method` | Boundary | Tuning |
|----|----|----|
| `"spline"` (default) | A smooth curve around each module | `module_outline_q` sets the radial quantile |
| `"kde"` | A density contour that can split into several regions | `module_outline_q` sets coverage and `module_outline_bandwidth` controls smoothing |
| `"mascarade"` | Boundaries computed jointly by `mascarade::generateMask()`, including separate regions and holes | Ignores the quantile and bandwidth settings |

`module_outline_expand` scales each polygon about its centroid. Use 1 for the original size or 1.1 to move the vertices 10% farther out. The following call opts into `"mascarade"` and draws dashed boundaries.

``` r
ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  module_outline = TRUE,
  module_outline_method = "mascarade",
  module_outline_expand = 1.1,
  module_outline_linetype = 2,  # dashed lines
  module_outline_width = 1.25
)
```

<img src="man/figures/README-mascarade-outline-1.png" alt="Joint module boundaries drawn with dashed lines using mascarade" width="100%" style="display: block; margin: auto;" />

`ggNetView_multi_link()` draws circles by default. Set `module_outline = "manual"` there to use the selected method. `network_outline` controls the outer boundary of the entire network separately.

### Color nodes by taxonomy

Keep the module labels and boundaries while mapping the node fill to `Phylum`.

``` r
p3 <- ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Phylum",
  node_size_range = c(1, 5),
  center = FALSE,
  node_jitter = TRUE,
  node_jitter_sd = 0.15,
  edge_color = "corr_direction",
  shrink = 0.9,
  edge_alpha = 0.2,
  module_outline = TRUE,
  module_outline_method = "spline",
  module_label = TRUE
)

p3
```

<img src="man/figures/README-unnamed-chunk-10-1.png" alt="Nodes filled by phylum within labeled modules" width="100%" style="display: block; margin: auto;" />

``` r
ggsave(filename = "Output/p3.pdf", plot = p3, height = 15, width = 15)
```

Map both the fill and the border of each node to `Phylum`.

``` r
p4 <- ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Phylum",
  node_color = "Phylum",
  node_size_range = c(1, 5),
  center = FALSE,
  node_jitter = TRUE,
  node_jitter_sd = 0.15,
  edge_color = "corr_direction",
  shrink = 0.9,
  edge_alpha = 0.2,
  module_outline = TRUE,
  module_outline_method = "spline",
  module_label = TRUE
)

p4
```

<img src="man/figures/README-unnamed-chunk-11-1.png" alt="Node fills and borders colored by phylum" width="100%" style="display: block; margin: auto;" />

``` r
ggsave(filename = "Output/p4.pdf", plot = p4, height = 15, width = 15)
```

### Label high-degree nodes

Use `node_label = "top1"` to label one node with the highest degree in each group. `module_label` controls the module labels independently.

``` r
p5 <- ggNetView(
  graph_obj = obj,
  layout = "gephi",
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Modularity",
  node_size_range = c(1, 5),
  center = FALSE,
  node_jitter = TRUE,
  node_jitter_sd = 0.15,
  edge_color = "corr_direction",
  shrink = 0.9,
  edge_alpha = 0.2,
  module_outline = TRUE,
  module_outline_method = "spline",
  module_label = TRUE,
  node_label = "top1"
)

p5
```

<img src="man/figures/README-unnamed-chunk-12-1.png" alt="Module labels and one highest-degree node label per group" width="100%" style="display: block; margin: auto;" />

``` r
ggsave(filename = "Output/p5.pdf", plot = p5, height = 15, width = 15)
```

## Example 2. Extracting a subgraph

Select module `"1"` from `obj` in Example 1 and inspect the components returned by `get_subgraph()`.

``` r
Sub_module_1 <- get_subgraph(
  graph_obj = obj,
  select_module = "1"
)
#>    Module Number
#> 1       1    357
#> 2       4    268
#> 3       3    142
#> 4       6    124
#> 5       2     96
#> 6       5     96
#> 7       7     91
#> 8       9     80
#> 9       8     78
#> 10     12     68
#> 11     10     67
#> 12     14     52
#> 13     15     50
#> 14     13     37
#> 15     11     34
#> 16 Others    311

names(Sub_module_1)
#> [1] "sub_graph_all"    "stat_module"      "sub_graph_select"
```

## Example 3. Species and environmental variables

Use `gglink_heatmaps()` to link eight species variables to four groups of environmental variables. These two tables have samples in rows. This example uses Pearson correlations and displays the first plot with straight links.

``` r
data("Envdf_4st")
data("Spedf")  # samples in rows and species in columns
```

``` r
out1 <- gglink_heatmaps(
  env = Envdf_4st,
  spec = Spedf,
  env_select = list(Env01 = 1:14,
                    Env02 = 15:28,
                    Env03 = 29:42,
                    Env04 = 43:56),
  spec_select = list(Spec01 = 1:8),
  relation_method = "correlation",
  spec_layout = "circle_outline",
  cor.method = "pearson",
  cor.use = "pairwise",
  HeatmapLabelOrient = 45,
  r = 6,
  distance = 1,
  orientation = c("top_right", "bottom_right", "top_left", "bottom_left")
)

out1[[1]]
```

<img src="man/figures/README-unnamed-chunk-15-1.png" alt="Pearson correlations between species and four groups of environmental variables" width="100%" style="display: block; margin: auto;" />

## Example 4. Filtering links and changing colors

Reuse `Envdf_4st` and `Spedf` from Example 3. Keep links with p-values at or below 0.05, choose a color scale for each environmental block and display the second plot with curved links.

``` r
out2 <- gglink_heatmaps(
  env = Envdf_4st,
  spec = Spedf,
  env_select = list(Env01 = 1:14,
                    Env03 = 29:40,
                    Env04 = 43:50),
  spec_select = list(Spec01 = 1:8),
  relation_method = "correlation",
  spec_layout = "circle_outline",
  cor.method = "pearson",
  cor.use = "pairwise",
  drop_nonsig = TRUE,   # keep links with p <= 0.05
  HeatmapColorBar = list(c("#2166ac", "#b2182b"),
                         c("#1b7837", "#762a83"),
                         c("#4393c3", "#d6604d")),
  HeatmapPointFill = "#8c6bb1",
  CorePointFill = "#225ea8",
  HeatmapLabelOrient = 45,
  r = 6,
  distance = 1,
  orientation = c("top_right", "top_left", "bottom_left")
)

out2[[2]]
```

<img src="man/figures/README-unnamed-chunk-16-1.png" alt="Curved links for significant correlations with three environmental groups" width="100%" style="display: block; margin: auto;" />

## Example 5. Modules and the environment

Build a network with a 0.75 correlation cutoff. The first two plots compare `center = TRUE` and `center = FALSE`. With adjacent placement, this changes where the first module starts.

The next plots relate modules to environmental variables. The first analysis uses correlations with each module’s first principal component (eigengene). The second selects the abundance option and displays Mantel tests with both straight and curved links. By default, each test compares distances based on all features in one module with distances for one environmental variable. In each result, `[[3]]` contains the full statistics before display filtering.

``` r
data("otu_rare_relative")
data("tax_tab")
data("Envdf_4st_2")

graph_obj <- build_graph_from_mat(
  mat = otu_rare_relative,
  transfrom.method = "none",
  node_annotation = tax_tab,
  p.threshold = 0.05,
  r.threshold = 0.75,
  method = "WGCNA",
  proc = "BH",
  module.method = "Fast_greedy",
  top_modules = 15,
  seed = 1115
)

graph_obj
#> # A tbl_graph: 1951 nodes and 8732 edges
#> #
#> # An undirected simple graph with 120 components
#> #
#> # Node Data: 1,951 × 14 (active)
#>    name   modularity modularity2 modularity3 Modularity Degree Strength Kingdom Phylum
#>    <chr>  <fct>      <ord>       <chr>       <ord>       <dbl>    <dbl> <chr>   <chr>
#>  1 ASV_9… 1          1           1           1              57     49.7 Bacter… Prote…
#>  2 ASV_7… 1          1           1           1              55     46.4 Bacter… Acido…
#>  3 ASV_2… 1          1           1           1              53     46.6 Bacter… Prote…
#>  4 ASV_6… 1          1           1           1              51     42.7 Bacter… Actin…
#>  5 ASV_7… 1          1           1           1              51     44.9 Bacter… Acido…
#>  6 ASV_1… 1          1           1           1              50     43.8 Bacter… Acido…
#>  7 ASV_5… 1          1           1           1              49     43.6 Bacter… Unass…
#>  8 ASV_6… 1          1           1           1              49     43.7 Bacter… Prote…
#>  9 ASV_6… 1          1           1           1              49     42.9 Bacter… Verru…
#> 10 ASV_1… 1          1           1           1              49     43.6 Bacter… Prote…
#> # ℹ 1,941 more rows
#> # ℹ 5 more variables: Class <chr>, Order <chr>, Family <chr>, Genus <chr>,
#> #   Species <chr>
#> #
#> # Edge Data: 8,732 × 5
#>    from    to weight correlation corr_direction
#>   <int> <int>  <dbl>       <dbl> <chr>
#> 1  1656  1703  0.793       0.793 Positive
#> 2   782   787  0.895       0.895 Positive
#> 3   395   787  0.864       0.864 Positive
#> # ℹ 8,729 more rows

# Start near the center.
p_sub <- ggNetView(
  graph_obj = graph_obj,
  layout = "gephi",
  center = TRUE,
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Modularity"
)

p_sub
```

<img src="man/figures/README-unnamed-chunk-17-1.png" alt="Network with a central starting position" width="100%" style="display: block; margin: auto;" />

``` r

# Allow a different starting position.
p_sub2 <- ggNetView(
  graph_obj = graph_obj,
  layout = "gephi",
  center = FALSE,
  layout_module = "adjacent",
  group_by = "Modularity",
  node_fill = "Modularity"
)

p_sub2
```

<img src="man/figures/README-unnamed-chunk-17-2.png" alt="Network with a random starting position" width="100%" style="display: block; margin: auto;" />

``` r

# Correlations with module eigengenes
res <- ggnetview_modularity_heatmaps(
  graph_obj,
  Envdf_4st_2,
  otu_rare_relative,
  env_select = list(Env01 = 1:14,
                    Env02 = 15:28,
                    Env03 = 29:42,
                    Env04 = 43:56),
  drop_nonsig = TRUE,
  r = 35,
  distance = 5,
  HeatmapLabelOrient = 45,
  shrink = 0.65,
  module_index = "eigengene",  # first principal component
  relation_method = "correlation",
  HeatmapColorBar = list(
    c("#2166ac", "#b2182b"),
    c("#1b7837", "#762a83"),
    c("#4393c3", "#d6604d"),
    c("#92c5de", "#f4a582")
  ),
  layout = "gephi",
  layout_module = "adjacent",
  node_jitter = TRUE,
  module_outline = TRUE,
  module_outline_method = "spline",
  HeatmapScale = 1.5,
  network_outline = TRUE,
  module_label = FALSE
)

res[[1]]
```

<img src="man/figures/README-unnamed-chunk-17-3.png" alt="Environmental correlations with module eigengenes" width="100%" style="display: block; margin: auto;" />

``` r

# Mantel tests with module abundance
res2 <- ggnetview_modularity_heatmaps(
  graph_obj,
  Envdf_4st_2,
  otu_rare_relative,
  env_select = list(Env01 = 1:14,
                    Env02 = 15:28,
                    Env03 = 29:42,
                    Env04 = 43:56),
  drop_nonsig = TRUE,
  r = 35,
  distance = 5,
  HeatmapLabelOrient = 45,
  shrink = 0.65,
  module_index = "abundance",
  relation_method = "mantel",
  HeatmapColorBar = list(
    c("#2166ac", "#b2182b"),
    c("#1b7837", "#762a83"),
    c("#4393c3", "#d6604d"),
    c("#92c5de", "#f4a582")
  ),
  layout = "gephi",
  layout_module = "adjacent",
  node_jitter = TRUE,
  module_outline = TRUE,
  module_outline_method = "spline",
  HeatmapScale = 1.5,
  network_outline = TRUE,
  module_label = FALSE
)

res2[[1]]
```

<img src="man/figures/README-unnamed-chunk-17-4.png" alt="Module abundance Mantel tests with straight links" width="100%" style="display: block; margin: auto;" />

``` r
res2[[2]]
```

<img src="man/figures/README-unnamed-chunk-17-5.png" alt="Module abundance Mantel tests with curved links" width="100%" style="display: block; margin: auto;" />

## Example 6. Comparing networks across groups

`ggNetView_multi_link()` uses `otu_sample` to split the samples from Example 1 into groups. It builds a network for each group and arranges the networks around a circle. The first call preserves their relative sizes. Inspect `out1$info` for module overlap across groups.

``` r
data("otu_sample")

out1 <- ggNetView_multi_link(
  mat              = otu_rare_relative,
  group_info       = otu_sample,
  transfrom.method = "none",
  r.threshold      = 0.7,
  p.threshold      = 0.05,
  method           = "WGCNA",
  cor.method       = "pearson",
  proc             = "BH",
  module.method    = "Fast_greedy",
  layout_module    = "adjacent",
  center           = TRUE,
  top_modules      = 15,
  layout           = "gephi",
  shrink           = 0.5,
  scale_groups     = FALSE,
  node_jitter      = TRUE,
  node_jitter_sd   = 0.3,
  anchor_dist      = 30,
  group_label_offset = 4,  # leave room above each unscaled group
  seed             = 1115,
  orientation      = "up",
  angle            = 0
)

p1 <- out1[["p"]]
p1
```

<img src="man/figures/README-unnamed-chunk-18-1.png" alt="Linked group networks retaining their relative sizes" width="100%" style="display: block; margin: auto;" />

``` r

out1$info
#> # A tibble: 18 × 11
#>    modA   modB   overlap sizeA sizeB overlap_coef  pvalue   FDR Group    GroupA GroupB
#>    <chr>  <chr>    <int> <int> <int>        <dbl>   <dbl> <dbl> <chr>    <chr>  <chr>
#>  1 1      3            2    15     7        0.286 0.0307  1     KO_to_OE KO     OE
#>  2 49     6            1     4     3        0.333 0.0333  1     KO_to_OE KO     OE
#>  3 2      8            2    20     3        0.667 0.00867 0.984 KO_to_OE KO     OE
#>  4 7      8            1     4     3        0.333 0.0333  1     KO_to_OE KO     OE
#>  5 11     9            2    13     5        0.4   0.0115  0.984 KO_to_OE KO     OE
#>  6 49     11           1     4     4        0.25  0.0443  1     KO_to_OE KO     OE
#>  7 5      15           2    29     3        0.667 0.0182  1     KO_to_OE KO     OE
#>  8 Others Others     179   219   276        0.817 0.00896 0.984 KO_to_OE KO     OE
#>  9 1      55           4    28    27        0.148 0.0452  1     KO_to_WT KO     WT
#> 10 2      2            4    30    22        0.182 0.0286  1     KO_to_WT KO     WT
#> 11 97     2            2     8    22        0.25  0.0387  1     KO_to_WT KO     WT
#> 12 1      1            5    28    24        0.208 0.00568 0.647 KO_to_WT KO     WT
#> 13 4      4            2    18    11        0.182 0.0488  1     KO_to_WT KO     WT
#> 14 3      6            2    18     8        0.25  0.0264  1     KO_to_WT KO     WT
#> 15 8      16           2    11     7        0.286 0.00759 0.647 KO_to_WT KO     WT
#> 16 Others Others     231   309   378        0.748 0.00660 0.647 KO_to_WT KO     WT
#> 17 3      55           2     6    12        0.333 0.0233  1     OE_to_WT OE     WT
#> 18 9      9            1     3     2        0.5   0.0215  1     OE_to_WT OE     WT
```

Set `scale_groups = TRUE` to put the groups on a common scale. The smaller anchor distance, label offset and jitter match the new scale.

``` r
out2 <- ggNetView_multi_link(
  mat              = otu_rare_relative,
  group_info       = otu_sample,
  transfrom.method = "none",
  r.threshold      = 0.7,
  p.threshold      = 0.05,
  method           = "WGCNA",
  cor.method       = "pearson",
  proc             = "BH",
  module.method    = "Fast_greedy",
  layout_module    = "adjacent",
  center           = TRUE,
  top_modules      = 15,
  layout           = "gephi",
  shrink           = 0.5,
  scale_groups     = TRUE,
  node_jitter      = TRUE,
  node_jitter_sd   = 0.01,
  anchor_dist      = 1,
  seed             = 1115,
  orientation      = "up",
  angle            = 0
)

p2 <- out2[["p"]]
p2
```

<img src="man/figures/README-unnamed-chunk-19-1.png" alt="Linked group networks on a common scale" width="100%" style="display: block; margin: auto;" />

## Example 7. Network topology and robustness

This network uses a Bonferroni correction. Pass the same abundance matrix, thresholds and correction to `get_network_topology()` to calculate cohesion, robustness and stability. The random-network comparison leaves some of these fields empty by design.

``` r
graph_obj <- build_graph_from_mat(
  mat              = otu_rare_relative,
  transfrom.method = "none",
  method           = "WGCNA",
  proc             = "bonferroni",
  r.threshold      = 0.7,
  p.threshold      = 0.05,
  node_annotation  = tax_tab,
  top_modules      = 15,
  seed             = 1115
)

graph_obj
#> # A tbl_graph: 236 nodes and 924 edges
#> #
#> # An undirected simple graph with 33 components
#> #
#> # Node Data: 236 × 14 (active)
#>    name   modularity modularity2 modularity3 Modularity Degree Strength Kingdom Phylum
#>    <chr>  <fct>      <ord>       <chr>       <ord>       <dbl>    <dbl> <chr>   <chr>
#>  1 ASV_1… 6          6           6           6              29     28.3 Bacter… Gemma…
#>  2 ASV_1… 6          6           6           6              28     27.4 Bacter… Verru…
#>  3 ASV_6… 6          6           6           6              27     26.5 Bacter… Prote…
#>  4 ASV_7… 6          6           6           6              27     26.5 Bacter… Actin…
#>  5 ASV_9… 6          6           6           6              27     26.2 Bacter… Acido…
#>  6 ASV_1… 6          6           6           6              27     26.5 Bacter… Actin…
#>  7 ASV_1… 6          6           6           6              27     26.5 Bacter… Prote…
#>  8 ASV_1… 6          6           6           6              27     26.3 Bacter… Acido…
#>  9 ASV_2… 6          6           6           6              27     26.5 Bacter… Bacte…
#> 10 ASV_2… 6          6           6           6              27     26.4 Bacter… Bacte…
#> # ℹ 226 more rows
#> # ℹ 5 more variables: Class <chr>, Order <chr>, Family <chr>, Genus <chr>,
#> #   Species <chr>
#> #
#> # Edge Data: 924 × 5
#>    from    to weight correlation corr_direction
#>   <int> <int>  <dbl>       <dbl> <chr>
#> 1   182   183  0.959       0.959 Positive
#> 2   182   184  0.941       0.941 Positive
#> 3   182   185  0.940       0.940 Positive
#> # ℹ 921 more rows

topology_with_mat <- get_network_topology(
  graph_obj        = graph_obj,
  mat              = otu_rare_relative,
  transfrom.method = "none",
  method           = "WGCNA",
  proc             = "bonferroni",
  r.threshold      = 0.7,
  p.threshold      = 0.05,
  bootstrap        = 100
)

topology_with_mat
#> $topology
#> # A tibble: 24 × 3
#>    Topology            Target_network Random_nerwork
#>    <chr>                        <dbl>          <dbl>
#>  1 Node                      236            236
#>  2 Edge                      924            924
#>  3 Degree                      7.83           7.83
#>  4 Distance                    1.53           2.87
#>  5 Diameter                    5              5.11
#>  6 Density                     0.0333         0.0333
#>  7 Transitivity_global         0.849          0.0330
#>  8 Transitivity_local          0.809          0.0336
#>  9 Betweenness                 3.56         220.
#> 10 Betweenness_edge            2.63          86.1
#> # ℹ 14 more rows
#>
#> $Robustness
#>    Proportion.removed remain.mean   remain.sd    remain.se   weighted
#> 1                0.05  0.93894068 0.006736051 0.0006736051   weighted
#> 2                0.10  0.87703390 0.008235367 0.0008235367   weighted
#> 3                0.15  0.82266949 0.010712392 0.0010712392   weighted
#> 4                0.20  0.76203390 0.013052837 0.0013052837   weighted
#> 5                0.25  0.70402542 0.013048043 0.0013048043   weighted
#> 6                0.30  0.64381356 0.013068112 0.0013068112   weighted
#> 7                0.35  0.58542373 0.015351419 0.0015351419   weighted
#> 8                0.40  0.53025424 0.014862819 0.0014862819   weighted
#> 9                0.45  0.47394068 0.017006569 0.0017006569   weighted
#> 10               0.50  0.42279661 0.017083231 0.0017083231   weighted
#> 11               0.55  0.36605932 0.019139188 0.0019139188   weighted
#> 12               0.60  0.31377119 0.018934170 0.0018934170   weighted
#> 13               0.65  0.26504237 0.016164591 0.0016164591   weighted
#> 14               0.70  0.21809322 0.016388331 0.0016388331   weighted
#> 15               0.75  0.16758475 0.015323690 0.0015323690   weighted
#> 16               0.80  0.12334746 0.014364862 0.0014364862   weighted
#> 17               0.85  0.07881356 0.015843037 0.0015843037   weighted
#> 18               0.90  0.04635593 0.011675496 0.0011675496   weighted
#> 19               0.95  0.01347458 0.008588939 0.0008588939   weighted
#> 20               1.00  0.00000000 0.000000000 0.0000000000   weighted
#> 21               0.05  0.93877119 0.007084582 0.0007084582 unweighted
#> 22               0.10  0.87728814 0.009894707 0.0009894707 unweighted
#> 23               0.15  0.82177966 0.009911189 0.0009911189 unweighted
#> 24               0.20  0.76169492 0.013495506 0.0013495506 unweighted
#> 25               0.25  0.70389831 0.013212479 0.0013212479 unweighted
#> 26               0.30  0.64474576 0.014223075 0.0014223075 unweighted
#> 27               0.35  0.58618644 0.014962542 0.0014962542 unweighted
#> 28               0.40  0.53211864 0.015718690 0.0015718690 unweighted
#> 29               0.45  0.47762712 0.018078695 0.0018078695 unweighted
#> 30               0.50  0.42050847 0.015057993 0.0015057993 unweighted
#> 31               0.55  0.36686441 0.018069664 0.0018069664 unweighted
#> 32               0.60  0.31233051 0.017058956 0.0017058956 unweighted
#> 33               0.65  0.26661017 0.019761901 0.0019761901 unweighted
#> 34               0.70  0.21406780 0.018331729 0.0018331729 unweighted
#> 35               0.75  0.17063559 0.018374961 0.0018374961 unweighted
#> 36               0.80  0.12317797 0.017838089 0.0017838089 unweighted
#> 37               0.85  0.08114407 0.015429840 0.0015429840 unweighted
#> 38               0.90  0.04597458 0.010593220 0.0010593220 unweighted
#> 39               0.95  0.01440678 0.008602021 0.0008602021 unweighted
#> 40               1.00  0.00000000 0.000000000 0.0000000000 unweighted
```

## Example 8. Zi-Pi node roles

Return to `obj` from Example 1. The within-module degree z-score (Zi) and participation coefficient (Pi) separate peripheral nodes, connectors, module hubs and network hubs. The role counts show why the upper-right quadrant is empty for this dataset.

``` r
nodes_bulk <- get_graph_nodes(obj)
adj_mat    <- get_graph_adjacency(obj)

role_palette <- c(
  "Peripherals"  = "#377eb8",
  "Connectors"   = "#4daf4a",
  "Module hubs"  = "#e41a1c",
  "Network hubs" = "#ff7f00"
)

zp <- ggnetview_zipi(
  nodes_bulk     = nodes_bulk,
  z_bulk_mat     = adj_mat,
  modularity_col = "Modularity",
  degree_col     = "Degree",
  zi_threshold   = 2.5,
  pi_threshold   = 0.62,
  na.rm          = FALSE,
  point_colors   = role_palette,
  bg_colors      = c(
    "Peripherals"  = "#f0f0f0",
    "Connectors"   = "#d9f0d3",
    "Module hubs"  = "#fde0dd",
    "Network hubs" = "#fee8c8"
  ),
  label_colors   = role_palette,
  label_size     = 5,
  bg_alpha       = 0.35
)

class(zp)
#> [1] "list"

names(zp)
#> [1] "data" "plot"
table(zp$data$type)
#>
#>  Peripherals   Connectors  Module hubs Network hubs
#>         1901            8           42            0

zp$plot
```

<img src="man/figures/README-unnamed-chunk-21-1.png" alt="Node roles classified by within-module degree and participation coefficient" width="100%" style="display: block; margin: auto;" />

## Example 9. Selecting a correlation threshold

`ggNetView_RMT()` scans candidate absolute correlation cutoffs using random matrix theory (RMT). It scores the eigenvalue spacing distribution and the effective matrix size at each cutoff. The full scan on `otu_rare_relative` can take several minutes.

Use `out$chosen_threshold` as a candidate for `r.threshold` in `build_graph_from_mat()`. Check the scores in `out$scores` before choosing a cutoff for your own data.

``` r
out <- ggNetView_RMT(
  mat              = otu_rare_relative,
  transfrom.method = "none",
  method           = "WGCNA",
  cor.method       = "pearson",
  unfold.method    = "gaussian",
  bandwidth        = "nrd0",
  nr.fit.points    = 20,
  discard.outliers = TRUE,
  discard.zeros    = TRUE,
  min.mat.dim      = 40,
  max.ev.spacing   = 3,
  save_plots       = FALSE,
  out_dir          = "RMT_plots",
  verbose          = TRUE,
  seed             = 1115
)

out$chosen_threshold
#> [1] 0.82
```

## Session information

<details>

<summary>

R version, platform and packages used for these examples
</summary>

``` r
sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: aarch64-apple-darwin23
#> Running under: macOS Tahoe 26.3.1
#>
#> Matrix products: default
#> BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib
#> LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
#>
#> locale:
#> [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
#>
#> time zone: Asia/Shanghai
#> tzcode source: internal
#>
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base
#>
#> other attached packages:
#> [1] future_1.70.0    ggNetView_0.4.0  ggnewscale_0.5.2 ggplot2_4.0.3
#>
#> loaded via a namespace (and not attached):
#>   [1] mnormt_2.1.2           deldir_2.0-4           gridExtra_2.3.1
#>   [4] permute_0.9-10         rlang_1.3.0            magrittr_2.0.5
#>   [7] otel_0.2.0             matrixStats_1.5.0      compiler_4.6.1
#>  [10] spatstat.geom_3.8-1    mgcv_1.9-4             systemfonts_1.3.2
#>  [13] vctrs_0.7.3            polylabelr_1.0.0       stringr_1.6.0
#>  [16] pkgconfig_2.0.3        fastmap_1.2.0          backports_1.5.1
#>  [19] labeling_0.4.3         ggraph_2.2.2           utf8_1.2.6
#>  [22] rmarkdown_2.31         preprocessCore_1.74.0  ragg_1.5.2
#>  [25] purrr_1.2.2            xfun_0.60              cachem_1.1.0
#>  [28] goftest_1.2-3          spatstat.utils_3.2-3   tweenr_2.0.3
#>  [31] psych_2.6.5            parallel_4.6.1         cluster_2.1.8.2
#>  [34] R6_2.6.1               stringi_1.8.7          RColorBrewer_1.1-3
#>  [37] spatstat.data_3.1-9    parallelly_1.48.0      spatstat.univar_3.2-0
#>  [40] rpart_4.1.27           Rcpp_1.1.2             iterators_1.0.14
#>  [43] knitr_1.51             future.apply_1.20.2    tensor_1.5.1
#>  [46] WGCNA_1.74             base64enc_0.1-6        FNN_1.1.4.1
#>  [49] Matrix_1.7-5           splines_4.6.1          nnet_7.3-20
#>  [52] igraph_2.3.3           tidyselect_1.2.1       rstudioapi_0.19.0
#>  [55] dichromat_2.0-0.1      abind_1.4-8            yaml_2.3.12
#>  [58] viridis_0.6.5          vegan_2.7-5            doParallel_1.0.17
#>  [61] codetools_0.2-20       spatstat.random_3.5-0  spatstat.explore_3.8-1
#>  [64] listenv_1.0.0          lattice_0.22-9         tibble_3.3.1
#>  [67] withr_3.0.3            S7_0.2.2               evaluate_1.0.5
#>  [70] foreign_0.8-91         survival_3.8-6         polyclip_1.10-7
#>  [73] pillar_1.11.1          checkmate_2.3.4        foreach_1.5.2
#>  [76] generics_0.1.4         scales_1.4.0           globals_0.19.1
#>  [79] glue_1.8.1             Hmisc_5.2-6            tools_4.6.1
#>  [82] data.table_1.18.4      fastcluster_1.3.0      graphlayouts_1.2.4
#>  [85] tidygraph_1.3.1        grid_4.6.1             impute_1.86.0
#>  [88] tidyr_1.3.2            colorspace_2.1-3       nlme_3.1-169
#>  [91] ggforce_0.5.0          htmlTable_2.5.0        Formula_1.2-5
#>  [94] cli_3.6.6              spatstat.sparse_3.2-0  textshaping_1.0.5
#>  [97] mascarade_0.4.4        viridisLite_0.4.3      dplyr_1.2.1
#> [100] gtable_0.3.6           dynamicTreeCut_1.63-1  digest_0.6.39
#> [103] ggrepel_0.9.8          htmlwidgets_1.6.4      farver_2.1.2
#> [106] memoise_2.0.1          htmltools_0.5.9        lifecycle_1.0.5
#> [109] MASS_7.3-65
```

</details>

[GitHub repository](https://github.com/Jiawang1209/ggNetView) · [User manual](https://jiawang1209.github.io/ggNetView-manual/) · [Report an issue](https://github.com/Jiawang1209/ggNetView/issues)

<h4 align="center">

©微信公众号 RPython
</h4>
