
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
| Choose a layout and control spacing | [Rings and packed disks](#plot-the-network) · [ForceAtlas2 and automatic node spacing](#forceatlas2-and-automatic-node-spacing) · [WGCNA + order](#wgcna-with-ordered-modules) · [Layout gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html) |
| Show which proteins belong to each module | [Circular dendrogram](#circular-dendrogram) |
| Explore environmental associations | [3. Pearson correlations](#example-3-species-and-environmental-variables) · [4. Filter links](#example-4-filtering-links-and-changing-colors) · [5. Module correlations and Mantel tests](#example-5-modules-and-the-environment) |
| Compare and analyze networks | [6. Compare groups](#example-6-comparing-networks-across-groups) · [7. Network topology](#example-7-network-topology-and-robustness) · [8. Zi-Pi roles](#example-8-zi-pi-node-roles) · [9. RMT threshold](#example-9-selecting-a-correlation-threshold) |
| Measure the impact of node removal | [10. Compare families across networks with ggplot2](#example-10-comparing-family-removal-across-networks) |
| Check how stable the results are | [11. Resample the observations](#example-11-checking-edge-and-node-stability) · [12. Vary the cutoff](#example-12-testing-sensitivity-to-the-correlation-cutoff) |
| Test for changes in associations | [13. Compare WT and KO correlations](#example-13-comparing-wt-and-ko-correlations) |

## Installation

Use **R 4.2 or later** and a C++ toolchain for source installation. These examples use ggNetView 0.5.0. To install this exact checkout, run `R CMD INSTALL .` in the project directory after installing the [dependencies](DESCRIPTION).

To install the latest version from GitHub, choose **one** of the following commands in R.

**With devtools**

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Check quietly for devtools and install it only if needed.
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

devtools::install_github(
  "Jiawang1209/ggNetView",  # GitHub owner and repository
  upgrade = "never"         # Skip dependency upgrades
)
```

</td></tr></table>

**With remotes**

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Check quietly for remotes and install it only if needed.
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github(
  "Jiawang1209/ggNetView",  # GitHub owner and repository
  upgrade = "never"         # Skip dependency upgrades
)
```

</td></tr></table>

<details>

<summary>

Install dependencies separately or add optional tools
</summary>

To prepare an R library in advance, install any missing dependencies from CRAN. If WGCNA reports missing Bioconductor dependencies, install `impute` and `preprocessCore` with BiocManager first.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16</pre></td><td valign="top" style="padding:0;border:0">

``` r
cran_pkgs <- c(  # Required CRAN packages
  "dplyr", "FNN", "future", "future.apply", "ggforce", "ggnewscale",
  "ggplot2", "ggraph", "ggrepel", "huge", "igraph", "lifecycle", "magrittr",
  "mascarade", "MASS", "Matrix", "patchwork", "progressr", "psych", "purrr",
  "Rcpp", "RcppArmadillo", "readr", "rlang", "scales", "scatterpie",
  "stringr", "tibble", "tidygraph", "tidyr", "vegan", "WGCNA"
)

new_pkgs <- setdiff(
  cran_pkgs,                      # Required packages
  rownames(installed.packages())  # Exclude packages already installed
)

if (length(new_pkgs)) {
  install.packages(new_pkgs)  # Install only the missing packages
}
```

</td></tr></table>

The following packages support optional analyses, vignettes and tests. This README uses `ragg` to render the plots in Examples 5 and 10–13.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13</pre></td><td valign="top" style="padding:0;border:0">

``` r
optional <- c(  # Additional tools for analysis, documentation and tests
  "boot", "devtools", "dynamicTreeCut", "Hmisc", "influential", "qgraph",
  "RobustRankAggreg", "knitr", "ragg", "rmarkdown", "testthat"
)

missing_pkgs <- setdiff(
  optional,                       # Optional packages
  rownames(installed.packages())  # Exclude packages already installed
)

if (length(missing_pkgs)) {
  install.packages(missing_pkgs)  # Install only the missing packages
}
```

</td></tr></table>

</details>

## Choosing a graph builder

ggNetView exports **15** functions in the `build_graph_from_*` family. Choose one based on your input and whether you already have module assignments.

### Feature matrices

Arrange **features in rows** and **samples in columns**. Give each feature a unique ID across all matrices. If you supply `node_annotation`, put these IDs in its first column.

| Input | Function | How modules are assigned |
|----|----|----|
| One matrix | `build_graph_from_mat()` | Detect communities in a single network |
| Two matrices with the same samples | `build_graph_from_double_mat()` | Detect communities across both feature sets |
| Two matrices with known modules | `build_graph_from_double_mat_with_module()` | Read the `Modularity` column of `node_annotation` |
| Two or more matrices | `build_graph_from_multi_mat()` | Align shared samples and detect communities across feature sets |

The two-matrix and multi-matrix builders default to Pearson correlations between matrices with both filters off. Set `edge_scope = "all"` to include within-matrix pairs. Set `r.threshold` for absolute correlation and `p.threshold` for adjusted p-values. The adjustment specified by `proc` applies to all unique pairs in scope before filtering.

These four builders support `"cor"`, `"WGCNA"`, `"Hmisc"`, `"SPARCC"` and `"SpiecEasi"`. SPIEC-EASI keeps nonzero model estimates and ignores `r.threshold`, `p.threshold` and `proc`. It returns no pairwise p-values. For multiple inputs, use `transfrom.method` to specify one transformation per matrix. Inspect `matrix_source` on nodes and `p_value` and `p_adjusted` on edges. See [Example 1](#example-1-building-and-plotting-a-network) for a single matrix and the [network construction guide](https://jiawang1209.github.io/ggNetView/articles/correlation-networks.html) for multiple matrices.

### Adjacency matrices and existing networks

| Input | Function | When to use it |
|----|----|----|
| One adjacency matrix | `build_graph_from_adj_mat()` | Detect communities from existing connections |
| Adjacency matrix and module labels | `build_graph_from_adj_mat_module()` | Use the `Modularity` column of `node_annotation` |
| Several adjacency matrices for the same features | `build_graph_from_consensus()` | Combine results from multiple inference methods |
| Edge list | `build_graph_from_df()` | Detect communities from `from`, `to` and optional `weight` columns |
| Edge list and module labels | `build_graph_from_module()` | Use the `Modularity` column of `node_annotation` |
| Separate node and edge tables | `build_graph_from_node_edge()` | Keep every listed node, including isolated nodes |
| An igraph object | `build_graph_from_igraph()` | Reuse vertex module labels or detect communities |

For example, the bundled protein interaction data have separate tables for proteins and interactions. Keep all proteins in the node table, even those without an interaction.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8</pre></td><td valign="top" style="padding:0;border:0">

``` r
data(
  "ppi_example",         # Protein annotations and interactions
  package = "ggNetView"  # Load the bundled example before attaching the package
)
ppi_graph <- ggNetView::build_graph_from_node_edge(
  node = ppi_example$annotation,  # Protein IDs and group labels
  edge = ppi_example$ppi          # Interaction endpoints and weights
)
```

</td></tr></table>

### Specialized inputs and plots

| Input | Function | When to use it |
|----|----|----|
| WGCNA topological overlap (TOM) edges and modules | `build_graph_from_wgcna()` | Supply long-format edges and a module table with `ID` and `Module` |
| STRING interaction file or data frame | `build_graph_from_stringdb()` | Build a protein interaction network from STRING scores |
| GO enrichment results from clusterProfiler | `build_graph_from_enrichGO()` | Connect ontology categories to enriched GO terms |
| Edge list and node composition data | `build_graph_from_pie()` | Prepare a network with pie charts as nodes |

## Example 1. Building and plotting a network

### Load the packages

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3</pre></td><td valign="top" style="padding:0;border:0">

``` r
library(ggplot2)     # Plot and export the figures
library(ggnewscale)  # Use separate color scales for layers
library(ggNetView)   # Load the network functions and datasets
```

</td></tr></table>

### Inspect the data

The three abundance tables show raw counts, rarefied counts and relative abundance after rarefaction. The graph uses `otu_rare_relative`.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("otu_tab")    # Raw feature counts
otu_tab[1:5, 1:5]  # Preview the first five rows and columns
```

</td></tr></table>

    #>        KO1  KO2  KO3  KO4  KO5
    #> ASV_1 1113 1968  816 1372 1062
    #> ASV_2 1922 1227 2355 2218 2885
    #> ASV_3  568  460  899  902 1226
    #> ASV_4 1433  400  535  759 1287
    #> ASV_6  882  673  819  888 1475

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("otu_rare")    # Counts after rarefaction
otu_rare[1:5, 1:5]  # Preview the first five rows and columns
```

</td></tr></table>

    #>        KO1  KO2  KO3  KO4  KO5
    #> ASV_1  992 1636  604 1084  806
    #> ASV_2 1725 1018 1814 1743 2196
    #> ASV_3  520  389  687  701  932
    #> ASV_4 1280  328  425  580 1004
    #> ASV_6  794  557  633  706 1142

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("otu_rare_relative")    # Relative abundances after rarefaction
otu_rare_relative[1:5, 1:5]  # Preview the first five rows and columns
```

</td></tr></table>

    #>              KO1        KO2        KO3        KO4        KO5
    #> ASV_1 0.03306667 0.05453333 0.02013333 0.03613333 0.02686667
    #> ASV_2 0.05750000 0.03393333 0.06046667 0.05810000 0.07320000
    #> ASV_3 0.01733333 0.01296667 0.02290000 0.02336667 0.03106667
    #> ASV_4 0.04266667 0.01093333 0.01416667 0.01933333 0.03346667
    #> ASV_6 0.02646667 0.01856667 0.02110000 0.02353333 0.03806667

The first column of `tax_tab`, `OTUID`, matches the row names of the abundance table.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("tax_tab")    # Taxonomy keyed by feature ID
tax_tab[1:5, 1:5]  # Preview the first five rows and columns
```

</td></tr></table>

    #> # A tibble: 5 × 5
    #>   OTUID  Kingdom  Phylum          Class          Order
    #>   <chr>  <chr>    <chr>           <chr>          <chr>
    #> 1 ASV_2  Archaea  Thaumarchaeota  Unassigned     Nitrososphaerales
    #> 2 ASV_3  Bacteria Verrucomicrobia Spartobacteria Unassigned
    #> 3 ASV_31 Bacteria Actinobacteria  Actinobacteria Actinomycetales
    #> 4 ASV_27 Archaea  Thaumarchaeota  Unassigned     Nitrososphaerales
    #> 5 ASV_9  Bacteria Unassigned      Unassigned     Unassigned

### Build the graph

Keep pairs with an absolute Pearson correlation of at least 0.7 and a Benjamini–Hochberg adjusted p-value below 0.05. The argument name `transfrom.method` follows the package API. Use `"none"` here because the input already contains relative abundances.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12</pre></td><td valign="top" style="padding:0;border:0">

``` r
obj <- build_graph_from_mat(
  mat = otu_rare_relative,    # Features in rows, samples in columns
  transfrom.method = "none",  # Keep the supplied relative abundances
  method = "WGCNA",           # Compute correlations with WGCNA
  cor.method = "pearson",     # Use Pearson correlations
  proc = "BH",                # Control the false discovery rate with BH
  r.threshold = 0.7,          # Minimum absolute correlation for an edge
  p.threshold = 0.05,         # Require an adjusted p-value below 0.05
  node_annotation = tax_tab   # Match feature IDs in the first taxonomy column
)

obj
```

</td></tr></table>

<details><summary>Show R output</summary>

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

</details>

### Plot the network

Both plots use `layout_module = "adjacent"` to keep nodes from the same module close together. The first uses `layout = "gephi"` to place nodes on concentric rings.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17</pre></td><td valign="top" style="padding:0;border:0">

``` r
p1 <- ggNetView(
  graph_obj = obj,             # Network from relative abundances
  layout = "gephi",            # Arrange positions on concentric rings
  layout_module = "adjacent",  # Keep nodes from each module together
  group_by = "Modularity",     # Group nodes by module ID
  center = FALSE,              # Allow a random starting point
  shrink = 0.9,                # Retain 90% of each module's spread

  node_fill = "Modularity",    # Color nodes by module
  node_size_range = c(1, 5),   # Scale point size by degree
  node_jitter = FALSE,         # Skip random position offsets

  edge_alpha = 0.2,            # Keep edges faint so nodes stand out
  edge_color = "#d9d9d9"       # Draw the edges in light gray
)

p1
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-8-1.png" alt="Network with nodes colored by module and gray edges" width="100%" style="display: block; margin: auto;" />

Change only `layout` to `"pack"` to arrange the same nodes in a compact disk. The colors still identify the same modules. See the [layout gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html) for more options.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17</pre></td><td valign="top" style="padding:0;border:0">

``` r
p1_pack <- ggNetView(
  graph_obj = obj,             # Network from relative abundances
  layout = "pack",             # Fill a disk with node positions
  layout_module = "adjacent",  # Keep nodes from each module together
  group_by = "Modularity",     # Group nodes by module ID
  center = FALSE,              # Allow a random starting point
  shrink = 0.9,                # Retain 90% of each module's spread

  node_fill = "Modularity",    # Color nodes by module
  node_size_range = c(1, 5),   # Scale point size by degree
  node_jitter = FALSE,         # Skip random position offsets

  edge_alpha = 0.2,            # Keep edges faint so nodes stand out
  edge_color = "#d9d9d9"       # Draw the edges in light gray
)

p1_pack
```

</td></tr></table>

<img src="man/figures/README-pack-adjacent-1.png" alt="Network packed into a disk with neighboring nodes from the same module shown in the same color" width="100%" style="display: block; margin: auto;" />

Save the two plots as separate PDFs in the `Output` directory.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19</pre></td><td valign="top" style="padding:0;border:0">

``` r
dir.create(
  "Output",             # Folder for the exported figures
  recursive = TRUE,     # Create missing parent directories
  showWarnings = FALSE  # Stay quiet if the directory already exists
)

ggsave(
  filename = "Output/p1.pdf",  # Save the plot as a PDF
  plot = p1,                   # Export the ring layout
  height = 10,                 # Page height in inches
  width = 10                   # Page width in inches
)

ggsave(
  filename = "Output/p1_pack.pdf",  # Save the plot as a PDF
  plot = p1_pack,                   # Export the packed disk
  height = 10,                      # Page height in inches
  width = 10                        # Page width in inches
)
```

</td></tr></table>

### Shared colors for ForceAtlas2 and WGCNA

The next two layouts use the same 1,951 nodes, 8,732 edges and module assignments as the ring and disk layouts above. Run this block once to give each module the same color in both plots.

The 15 main modules each have a distinct color. Edges within a module share its color, so you can follow the gray-blue links between groups. Gray nodes belong to smaller modules grouped under `Others`.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32</pre></td><td valign="top" style="padding:0;border:0">

``` r
module_colors <- setNames(
  c(  # Colors for modules 1 to 15 and Others
    "#2367AB", "#EF8F20", "#009C8D", "#DB4662", "#785BB9",
    "#28ACCE", "#BF509D", "#67A03D", "#F0693C", "#98664C",
    "#464CA2", "#C49323", "#207764", "#8F458D", "#9EBF42", "#A3B3C3"
  ),
  c(1:15, "Others")  # Match the palette to the group names
)

link_colors <- c(
  module_colors,       # Match edges within each group to its nodes
  between = "#465F7B"  # Draw links between groups in gray-blue
)

# Give each edge a color group without changing the original graph.
links <- igraph::as_edgelist(
  obj,           # Read the original network
  names = FALSE  # Return numeric vertex indices
)
module <- as.character(igraph::V(obj)$Modularity)  # Module ID per node
left <- module[links[, 1]]                         # First endpoint
right <- module[links[, 2]]                        # Second endpoint

module_graph <- igraph::set_edge_attr(
  obj,              # Read the original network
  "link_group",     # Name the new edge attribute
  value = ifelse(   # Set one color group per edge
    left == right,  # Compare endpoint groups
    left,           # Use the shared group ID if they match
    "between"       # Otherwise use the cross-group color
  )
)
```

</td></tr></table>

### ForceAtlas2 and automatic node spacing

In ForceAtlas2, connected nodes attract each other and all nodes repel each other. The [shared colors](#shared-colors-for-forceatlas2-and-wgcna) let you follow connections between the densely linked parts of each module.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31</pre></td><td valign="top" style="padding:0;border:0">

``` r
p_fa2 <- ggNetView(
  graph_obj = module_graph,           # Use the graph with edge color groups
  layout = "forceatlas2",             # Balance attraction and repulsion
  seed = 28,                          # Reproduce the initial node positions
  iterations = 800,                   # Run 800 force updates
  strong_gravity = TRUE,              # Pull distant nodes inward more strongly
  gravity = 0.125,                    # Control the strength of the inward pull
  group_by = "Modularity",            # Group nodes by module ID
  module_strength = 0.25,             # Pull nodes toward their module centers

  node_fill = "Modularity",           # Color nodes by module
  node_fill_values = module_colors,   # Match colors to module IDs
  node_size_range = c(0.75, 2.15),    # Scale point size by degree
  node_color = "white",               # Use white borders between nodes
  node_stroke = 0.16,                 # Set the width of the node borders

  edge_color = "link_group",          # Color links by their endpoint groups
  edge_color_values = link_colors,    # Use the shared edge palette
  edge_width = 0.16,                  # Set the line width for all edges
  edge_alpha = 0.16,                  # Keep edges faint so nodes stand out

  prevent_overlap = TRUE,             # Separate nodes when the plot is drawn
  overlap_padding = 0.25              # Leave a 0.25 mm gap between node borders
) +
  labs(title = NULL) +                # Omit the automatic title
  theme(
    legend.position = "none",         # Hide the legend for this dense network
    plot.margin = margin(0, 0, 0, 0)  # Remove the outer plot margins
  )

p_fa2
```

</td></tr></table>

<img src="man/figures/README-forceatlas2-1.png" alt="ForceAtlas2 layout with nodes sized by degree, colored links within modules and gray-blue links between groups" width="100%" style="display: block; margin: auto;" />

`module_strength = 0.25` adds a gentle pull toward the center of each assigned module. Try `0.5` for tighter groups or `0` to let the layout ignore module labels. See `?forceatlas2` for gravity, repulsion and LinLog settings.

You can also use `prevent_overlap = TRUE` with other layouts. After any jitter, ggNetView uses the panel dimensions, node sizes and strokes to separate nodes. Here the requested gap is 0.25 mm. Saving the same plot at a new size recalculates that spacing without repeating the simulation.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggsave(
  filename = "Output/forceatlas2-small.pdf",  # Save the plot as a PDF
  plot = p_fa2,                               # Reuse the ForceAtlas2 plot
  height = 12,                                # Set the page height
  width = 12,                                 # Set the page width
  units = "cm"                                # Use centimeters for both sides
)

ggsave(
  filename = "Output/forceatlas2-large.pdf",  # Save the plot as a PDF
  plot = p_fa2,                               # Reuse the ForceAtlas2 plot
  height = 18,                                # Set the page height
  width = 18,                                 # Set the page width
  units = "cm"                                # Use centimeters for both sides
)
```

</td></tr></table>

Leave `overlap_span_mm` unset for automatic spacing. If the panel is too small, reduce `node_size_range` or enlarge the output. See `?ggNetView` for fixed coordinates and `return_layout`.

### Grouped layouts and density maps

Use `multipartite_linear` for one column per group and `circular_modules_centered` to keep one group in the middle. With `core_periphery`, high-scoring nodes appear near the centre and ties share a radius. Keep the returned layout to draw a density map at the same coordinates.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Arrange each module in a column.
ggNetView(
  obj,                             # Reuse the network from Example 1
  layout = "multipartite_linear",  # Draw one column per group
  node_order = "name",             # Sort names from top to bottom
  edge_curve = TRUE,               # Curve links between columns
  node_size_range = c(1, 3)        # Scale point size by degree
)

# Place the largest module in the center.
ggNetView(
  obj,                                   # Keep the same nodes and edges
  layout = "circular_modules_centered",  # Surround the center with modules
  inner_shrink = 0.75,                   # Tighten each group inside its disk
  module_label = "M",                    # Prefix each module ID with M
  module_label_layout = "above",         # Put titles above the modules
  network_outline = FALSE,               # Omit the outer network circle
  module_label_size = 3                  # Set the title size in mm
)

# Use the same positions for the network and the density map.
net <- ggNetView(
  obj,                           # Use the original network
  layout = "core_periphery",     # Place high scores near the center
  core_by = "Strength",          # Rank nodes by strength
  node_size = "Strength",        # Give stronger nodes larger points
  node_label = "top1",           # Label a top-degree node in each module
  node_label_size = "Strength",  # Scale text size by strength
  return_layout = TRUE           # Keep the plot and its coordinates
)

net$plot  # Draw the network before reusing its positions

ggnetview_density(
  net,                 # Reuse the core-periphery coordinates
  weight = "Strength"  # Let stronger nodes contribute more density
)
```

</td></tr></table>

The density map reuses the grouping, labels and positions in `net`. Use `node_label = NULL` to hide the labels or add a network layer with `ggnetview_density(net, weight = "Strength", edge_alpha = 0.15)`. When using automatic node separation, draw `net$plot` first or set a fixed `overlap_span_mm` in `ggNetView()`.

The [layout gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html) shows how to choose the central group, change column spacing and adjust the density map.

### WGCNA with ordered modules

Use `layout = "WGCNA"` to lay out each module independently and pack the modules into disks. Each disk has an area proportional to its node count. With `layout_module = "order"`, ggNetView places the largest modules first and `Others` last. The gray-blue edges show connections between disks, but they do not determine how close the disks are.

This example reuses the [same graph and colors](#shared-colors-for-forceatlas2-and-wgcna). You can use this layout with a graph built from a feature matrix, even without a WGCNA results file.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30</pre></td><td valign="top" style="padding:0;border:0">

``` r
p_wgcna <- ggNetView(
  graph_obj = module_graph,           # Reuse the ForceAtlas2 input graph
  layout = "WGCNA",                   # Lay out each module in its own disk
  layout_module = "order",            # Assign larger modules to larger disks
  group_by = "Modularity",            # Keep the original module assignments
  seed = 1115,                        # Repeat the layout inside each disk
  inner_shrink = 0.95,                # Leave space inside each disk
  angle = 38,                         # Rotate the packed disks by 38 degrees

  node_fill = "Modularity",           # Color nodes by module
  node_fill_values = module_colors,   # Match the ForceAtlas2 palette
  node_size_range = c(0.75, 2.15),    # Match the ForceAtlas2 size scale
  node_color = "white",               # Use white borders between nodes
  node_stroke = 0.16,                 # Set the width of the node borders

  edge_color = "link_group",          # Distinguish cross-group links
  edge_color_values = link_colors,    # Use the shared edge palette
  edge_width = 0.16,                  # Set the line width for all edges
  edge_alpha = 0.13,                  # Soften the edges inside dense disks

  prevent_overlap = TRUE,             # Separate nodes when the plot is drawn
  overlap_padding = 0.32              # Leave a 0.32 mm gap between node borders
) +
  labs(title = NULL) +                # Omit the automatic title
  theme(
    legend.position = "none",         # Hide the legend for this dense network
    plot.margin = margin(0, 0, 0, 0)  # Remove the outer plot margins
  )

p_wgcna
```

</td></tr></table>

<img src="man/figures/README-wgcna-order-1.png" alt="WGCNA layout with modules packed by size, gray-blue edges between modules and smaller modules grouped in gray" width="100%" style="display: block; margin: auto;" />

### Module outlines

`ggNetView()` leaves module outlines off by default. Set `module_outline = TRUE` to draw the default **spline** boundary around each eligible module. In this plot, edge colors show the sign of the correlation and labels identify modules.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21</pre></td><td valign="top" style="padding:0;border:0">

``` r
p2 <- ggNetView(
  graph_obj = obj,                # Network from relative abundances
  layout = "gephi",               # Arrange positions on concentric rings
  layout_module = "adjacent",     # Keep nodes from each module together
  group_by = "Modularity",        # Group nodes by module ID
  center = FALSE,                 # Allow a random starting point
  shrink = 0.9,                   # Retain 90% of each module's spread

  node_fill = "Modularity",       # Color nodes by module
  node_size_range = c(1, 5),      # Scale point size by degree
  node_jitter = TRUE,             # Add small offsets to node positions
  node_jitter_sd = 0.15,          # Set the spread of the offsets

  edge_color = "corr_direction",  # Color edges by correlation sign
  edge_alpha = 0.2,               # Keep edges faint so nodes stand out

  module_outline = TRUE,          # Outline each main module
  module_label = TRUE             # Show the module names
)

p2
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-9-1.png" alt="Labeled modules with spline boundaries and edges colored by correlation sign" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggsave(
  filename = "Output/p2.pdf",  # Save the plot as a PDF
  plot = p2,                   # Export the module outlines
  height = 15,                 # Page height in inches
  width = 15                   # Page width in inches
)
```

</td></tr></table>

| `module_outline_method` | Boundary | Tuning |
|----|----|----|
| `"spline"` (default) | A smooth curve around each module | `module_outline_q` sets the radial quantile |
| `"kde"` | A density contour that can split into several regions | `module_outline_q` sets coverage and `module_outline_bandwidth` controls smoothing |
| `"mascarade"` | Boundaries computed jointly by `mascarade::generateMask()`, including separate regions and holes | Ignores the quantile and bandwidth settings |

`module_outline_expand` scales each polygon about its centroid. Set it to `1` to keep the boundaries estimated jointly by `"mascarade"`. Larger values can make neighboring outlines overlap. The dashed lines trace dense regions, so some nodes can fall outside their module’s outline.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggNetView(
  graph_obj = obj,                      # Network from relative abundances
  layout = "gephi",                     # Arrange positions on concentric rings
  layout_module = "adjacent",           # Keep nodes from each module together

  node_size_range = c(1, 4),            # Keep dense groups of nodes readable
  module_outline = TRUE,                # Outline each main module
  module_outline_method = "mascarade",  # Estimate all module boundaries jointly
  module_outline_expand = 1,            # Leave the joint boundaries unscaled
  module_outline_linetype = 2,          # Use dashed boundaries
  module_outline_width = 0.65,          # Use thin outlines between modules
  module_outline_alpha = 0.25           # Keep nodes visible through the fill
)
```

</td></tr></table>

<img src="man/figures/README-mascarade-outline-1.png" alt="Joint module boundaries drawn with dashed lines using mascarade" width="100%" style="display: block; margin: auto;" />

`ggNetView_multi_link()` draws circles by default. Set `module_outline = "manual"` there to use the selected method. `network_outline` controls the outer boundary of the entire network separately.

### Color nodes by taxonomy

Keep the module labels and boundaries while mapping the node fill to `Phylum`.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22</pre></td><td valign="top" style="padding:0;border:0">

``` r
p3 <- ggNetView(
  graph_obj = obj,                   # Network from relative abundances
  layout = "gephi",                  # Arrange positions on concentric rings
  layout_module = "adjacent",        # Keep nodes from each module together
  group_by = "Modularity",           # Group nodes by module ID
  center = FALSE,                    # Allow a random starting point
  shrink = 0.9,                      # Retain 90% of each module's spread

  node_fill = "Phylum",              # Color nodes by phylum
  node_size_range = c(1, 5),         # Scale point size by degree
  node_jitter = TRUE,                # Add small offsets to node positions
  node_jitter_sd = 0.15,             # Set the spread of the offsets

  edge_color = "corr_direction",     # Color edges by correlation sign
  edge_alpha = 0.2,                  # Keep edges faint so nodes stand out

  module_outline = TRUE,             # Outline each main module
  module_outline_method = "spline",  # Smooth each module outline
  module_label = TRUE                # Show the module names
)

p3
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-10-1.png" alt="Nodes filled by phylum within labeled modules" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggsave(
  filename = "Output/p3.pdf",  # Save the plot as a PDF
  plot = p3,                   # Export the phylum fills
  height = 15,                 # Page height in inches
  width = 15                   # Page width in inches
)
```

</td></tr></table>

Map both the fill and the border of each node to `Phylum`.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23</pre></td><td valign="top" style="padding:0;border:0">

``` r
p4 <- ggNetView(
  graph_obj = obj,                   # Network from relative abundances
  layout = "gephi",                  # Arrange positions on concentric rings
  layout_module = "adjacent",        # Keep nodes from each module together
  group_by = "Modularity",           # Group nodes by module ID
  center = FALSE,                    # Allow a random starting point
  shrink = 0.9,                      # Retain 90% of each module's spread

  node_fill = "Phylum",              # Color nodes by phylum
  node_color = "Phylum",             # Match the border to the phylum
  node_size_range = c(1, 5),         # Scale point size by degree
  node_jitter = TRUE,                # Add small offsets to node positions
  node_jitter_sd = 0.15,             # Set the spread of the offsets

  edge_color = "corr_direction",     # Color edges by correlation sign
  edge_alpha = 0.2,                  # Keep edges faint so nodes stand out

  module_outline = TRUE,             # Outline each main module
  module_outline_method = "spline",  # Smooth each module outline
  module_label = TRUE                # Show the module names
)

p4
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-11-1.png" alt="Node fills and borders colored by phylum" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggsave(
  filename = "Output/p4.pdf",  # Save the plot as a PDF
  plot = p4,                   # Export the phylum fills and borders
  height = 15,                 # Page height in inches
  width = 15                   # Page width in inches
)
```

</td></tr></table>

### Label high-degree nodes

Use `node_label = "top1"` to label one node with the highest degree in each group. `module_label` controls the module labels independently.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23</pre></td><td valign="top" style="padding:0;border:0">

``` r
p5 <- ggNetView(
  graph_obj = obj,                   # Network from relative abundances
  layout = "gephi",                  # Arrange positions on concentric rings
  layout_module = "adjacent",        # Keep nodes from each module together
  group_by = "Modularity",           # Group nodes by module ID
  center = FALSE,                    # Allow a random starting point
  shrink = 0.9,                      # Retain 90% of each module's spread

  node_fill = "Modularity",          # Color nodes by module
  node_size_range = c(1, 5),         # Scale point size by degree
  node_jitter = TRUE,                # Add small offsets to node positions
  node_jitter_sd = 0.15,             # Set the spread of the offsets

  edge_color = "corr_direction",     # Color edges by correlation sign
  edge_alpha = 0.2,                  # Keep edges faint so nodes stand out

  module_outline = TRUE,             # Outline each main module
  module_outline_method = "spline",  # Smooth each module outline
  module_label = TRUE,               # Show the module names
  node_label = "top1"                # Label each module's top-degree node
)

p5
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-12-1.png" alt="Module labels and one highest-degree node label per group" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6</pre></td><td valign="top" style="padding:0;border:0">

``` r
ggsave(
  filename = "Output/p5.pdf",  # Save the plot as a PDF
  plot = p5,                   # Export the labeled network
  height = 15,                 # Page height in inches
  width = 15                   # Page width in inches
)
```

</td></tr></table>

### Circular dendrogram

Use `layout = "dendrogram"` to show a hierarchy. In this example, follow a branch from **Proteins** through module **A** to protein **A1**. The 104 branches record membership. The 200 protein interactions in `ppi_module$ppi` stay in the original dataset.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47&#10;48</pre></td><td valign="top" style="padding:0;border:0">

``` r
library(ggNetView)

data("ppi_module")  # Protein interactions and module assignments

members <- ppi_module$annotation      # One row per protein
groups <- unique(members$Modularity)  # One branch per module

# Each row points from a parent to a child.
branches <- rbind(
  data.frame(
    from = "Proteins",  # Start at the root
    to = groups         # Connect it to every module
  ),
  data.frame(
    from = members$Modularity,  # Start at each protein's module
    to = members$node           # End at its protein ID
  )
)

vertices <- data.frame(
  name = c("Proteins", groups, members$node),       # Unique node IDs
  type = c("Proteins", groups, members$Modularity)  # Color by module
)

tree <- tidygraph::tbl_graph(
  nodes = vertices,   # Root, modules and proteins
  edges = branches,   # Parent-child relationships
  directed = TRUE,    # Follow each branch from parent to child
  node_key = "name"   # Match edge endpoints to node IDs
)

# Check that every branch points away from a single root.
stopifnot(igraph::is_tree(tree, mode = "out"))

ggNetView(
  tree,                    # Use the membership tree
  layout = "dendrogram",   # Place protein leaves on the outer circle
  node_color_values = c(   # Match the palette to the node types
    Proteins = "#304358",
    A = "#10669E",
    B = "#B85814",
    C = "#007D66",
    D = "#BD3455"
  ),
  node_alpha = 0.28,       # Soften the nodes
  edge_alpha = 0.34        # Keep overlapping branches visible
) +
  ggplot2::theme(legend.position = "none")  # Hide the color legend
```

</td></tr></table>

<img src="man/figures/README-dendrogram-1.png" alt="Circular tree with four modules A to D containing 10, 20, 30 and 40 proteins respectively" width="100%" style="display: block; margin: auto;" />

If you already have a parent–child table, you can skip `vertices` and use `tidygraph::as_tbl_graph(branches, directed = TRUE)`. For an undirected network, build the tree from its module assignments as shown in the [layout gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html#circular-dendrogram). To display the original interactions, use a network layout such as `"gephi"`.

## Example 2. Extracting a subgraph

Select module `"1"` from `obj` in Example 1 and inspect the components returned by `get_subgraph()`.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4</pre></td><td valign="top" style="padding:0;border:0">

``` r
Sub_module_1 <- get_subgraph(
  graph_obj = obj,     # Reuse the network from Example 1
  select_module = "1"  # Keep module 1 and its internal edges
)
```

</td></tr></table>

<details><summary>Show R output</summary>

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

</details>

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1</pre></td><td valign="top" style="padding:0;border:0">

``` r
names(Sub_module_1)  # Inspect the returned components
```

</td></tr></table>

    #> [1] "sub_graph_all"    "stat_module"      "sub_graph_select"

## Example 3. Species and environmental variables

Use `gglink_heatmaps()` to link eight species variables to four groups of environmental variables. These two tables have samples in rows. This example uses Pearson correlations and displays the first plot with straight links.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("Envdf_4st")  # Environmental variables by sample
data("Spedf")      # Species measurements by sample
```

</td></tr></table>

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27</pre></td><td valign="top" style="padding:0;border:0">

``` r
out1 <- gglink_heatmaps(
  env = Envdf_4st,                  # Environmental measurements by sample
  spec = Spedf,                     # Species measurements by sample
  env_select = list(                # Group environmental columns by panel
    Env01 = 1:14,                   # Upper-right panel
    Env02 = 15:28,                  # Lower-right panel
    Env03 = 29:42,                  # Upper-left panel
    Env04 = 43:56                   # Lower-left panel
  ),
  spec_select = list(               # Choose species for the central network
    Spec01 = 1:8                    # Select the first eight species
  ),

  relation_method = "correlation",  # Link each species to each variable
  spec_layout = "circle_outline",   # Arrange the species on a circle
  cor.method = "pearson",           # Use Pearson correlations
  cor.use = "pairwise",             # Use available samples for each pair

  HeatmapLabelOrient = 45,          # Tilt column labels by 45 degrees
  r = 6,                            # Set the species circle radius
  distance = 1,                     # Leave a gap around the network
  orientation = c(                  # Match the order of env_select
    "top_right", "bottom_right", "top_left", "bottom_left"
  )
)

out1[[1]]  # Show straight links
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-15-1.png" alt="Pearson correlations between species and four groups of environmental variables" width="100%" style="display: block; margin: auto;" />

## Example 4. Filtering links and changing colors

Reuse `Envdf_4st` and `Spedf` from Example 3. Keep links with p-values at or below 0.05, choose a color scale for each environmental block and display the second plot with curved links.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35</pre></td><td valign="top" style="padding:0;border:0">

``` r
out2 <- gglink_heatmaps(
  env = Envdf_4st,                  # Environmental measurements by sample
  spec = Spedf,                     # Species measurements by sample
  env_select = list(                # Group environmental columns by panel
    Env01 = 1:14,                   # Upper-right panel
    Env03 = 29:40,                  # Upper-left panel
    Env04 = 43:50                   # Lower-left panel
  ),
  spec_select = list(               # Choose species for the central network
    Spec01 = 1:8                    # Select the first eight species
  ),

  relation_method = "correlation",  # Link each species to each variable
  spec_layout = "circle_outline",   # Arrange the species on a circle
  cor.method = "pearson",           # Use Pearson correlations
  cor.use = "pairwise",             # Use available samples for each pair
  drop_nonsig = TRUE,               # Draw only links with p <= 0.05

  HeatmapColorBar = list(           # Set low and high colors for each panel
    c("#2166ac", "#b2182b"),        # Color range for Env01
    c("#1b7837", "#762a83"),        # Color range for Env03
    c("#4393c3", "#d6604d")         # Color range for Env04
  ),
  HeatmapPointFill = "#8c6bb1",     # Color link endpoints on the heatmaps
  CorePointFill = "#225ea8",        # Color the central species nodes

  HeatmapLabelOrient = 45,          # Tilt column labels by 45 degrees
  r = 6,                            # Set the species circle radius
  distance = 1,                     # Leave a gap around the network
  orientation = c(                  # Match the order of env_select
    "top_right", "top_left", "bottom_left"
  )
)

out2[[2]]  # Show curved links
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-16-1.png" alt="Curved links for significant correlations with three environmental groups" width="100%" style="display: block; margin: auto;" />

## Example 5. Modules and the environment

Build a network with a 0.75 correlation cutoff. The first two plots compare `center = TRUE` and `center = FALSE`. With adjacent placement, this changes where the first module starts.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("otu_rare_relative")  # Relative abundances after rarefaction
data("tax_tab")            # Taxonomy keyed by feature ID
data("Envdf_4st_2")        # Environmental data for the same samples

graph_obj <- build_graph_from_mat(
  mat = otu_rare_relative,        # Features in rows, samples in columns
  transfrom.method = "none",      # Keep the original relative abundances
  node_annotation = tax_tab,      # Match feature IDs to tax_tab$OTUID

  p.threshold = 0.05,             # Require an adjusted p-value below 0.05
  r.threshold = 0.75,             # Minimum absolute correlation for an edge
  method = "WGCNA",               # Compute correlations with WGCNA
  proc = "BH",                    # Control the false discovery rate

  module.method = "Fast_greedy",  # Find modules by greedy optimization
  top_modules = 15,               # Keep the 15 largest modules distinct
  seed = 1115                     # Reproduce module assignments
)

graph_obj  # Inspect the network before analysis

# Place the first module near the center.
p_sub <- ggNetView(
  graph_obj = graph_obj,       # Reuse the network built above
  layout = "gephi",            # Place nodes on concentric rings
  center = TRUE,               # Start the first module near the center
  layout_module = "adjacent",  # Keep nodes from each module together
  group_by = "Modularity",     # Keep the original module assignments
  node_fill = "Modularity"     # Color nodes by module
)

p_sub
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-17-1.png" alt="Network with a central starting position" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Change only the starting position.
p_sub2 <- ggNetView(
  graph_obj = graph_obj,       # Reuse the network built above
  layout = "gephi",            # Place nodes on concentric rings
  center = FALSE,              # Start the first module at random
  layout_module = "adjacent",  # Keep nodes from each module together
  group_by = "Modularity",     # Keep the original module assignments
  node_fill = "Modularity"     # Color nodes by module
)

p_sub2
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-17-2.png" alt="Network with a random starting position" width="100%" style="display: block; margin: auto;" />

<details><summary>Show R output</summary>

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

</details>

Both plots use `module_strength = 0.5` to bring nodes closer to their own module centers. Then `module_outline_method = "mascarade"` estimates all module boundaries together. These settings affect only the plot.

`res[[1]]` shows correlations between module eigengenes (first principal components) and environmental variables with straight links. `res2[[2]]` shows Mantel test results with curved links. By default, each Mantel test compares distances based on all features in one module with distances for one environmental variable. Both `res[[3]]` and `res2[[3]]` contain the full results before significance filtering.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47&#10;48&#10;49&#10;50</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Correlate each module's first principal component with the environment.
res <- ggnetview_modularity_heatmaps(
  graph_obj = graph_obj,                # Reuse the network built above
  env = Envdf_4st_2,                    # Environmental measurements by sample
  otu_mat = otu_rare_relative,          # Match sample columns to rows of env
  env_select = list(                    # Group environmental columns by panel
    Env01 = 1:14,                       # Upper-right panel
    Env02 = 15:28,                      # Lower-right panel
    Env03 = 29:42,                      # Upper-left panel
    Env04 = 43:56                       # Lower-left panel
  ),

  drop_nonsig = TRUE,                   # Draw only links with p <= 0.05
  r = 35,                               # Set the radius of the central network
  distance = 5,                         # Leave a gap around the network
  HeatmapLabelOrient = 45,              # Tilt column labels by 45 degrees
  HeatmapLabelSize = 4,                 # Use small labels for long names

  module_index = "eigengene",           # Use PC1 for each module
  relation_method = "correlation",      # Link eigengenes to each variable

  HeatmapColorBar = list(               # Set low and high colors for each panel
    c("#2166ac", "#b2182b"),            # Color range for Env01
    c("#1b7837", "#762a83"),            # Color range for Env02
    c("#4393c3", "#d6604d"),            # Color range for Env03
    c("#92c5de", "#f4a582")             # Color range for Env04
  ),

  layout = "gephi",                     # Place nodes on concentric rings
  layout_module = "adjacent",           # Keep nodes from each module together
  k_nn = 12,                            # Use the 12 nearest layout positions
  module_strength = 0.5,                # Favor tighter module groups
  shrink = 0.65,                        # Keep 65% of the within-module spread

  node_jitter = TRUE,                   # Add small random offsets to nodes
  node_jitter_sd = 0.1,                 # Set the jitter standard deviation
  node_size = 2,                        # Use one size for all nodes
  node_stroke = 0.25,                   # Give nodes a thin border

  module_outline = TRUE,                # Outline each main module
  module_outline_method = "mascarade",  # Estimate all module boundaries jointly
  module_outline_expand = 1,            # Leave the joint boundaries unscaled
  module_outline_width = 0.65,          # Use thin outlines between modules

  HeatmapScale = 1.5,                   # Enlarge the heatmaps by 50%
  network_outline = TRUE,               # Circle the entire network
  module_label = FALSE                  # Hide labels to leave room for links
)

res[[1]]  # Show correlations with straight links
```

</td></tr></table>

<img src="man/figures/README-module-heatmaps-1.png" alt="Environmental correlations with module eigengenes" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47&#10;48&#10;49&#10;50</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Compare distances computed from all features in each module.
res2 <- ggnetview_modularity_heatmaps(
  graph_obj = graph_obj,                # Reuse the network built above
  env = Envdf_4st_2,                    # Environmental measurements by sample
  otu_mat = otu_rare_relative,          # Match sample columns to rows of env
  env_select = list(                    # Group environmental columns by panel
    Env01 = 1:14,                       # Upper-right panel
    Env02 = 15:28,                      # Lower-right panel
    Env03 = 29:42,                      # Upper-left panel
    Env04 = 43:56                       # Lower-left panel
  ),

  drop_nonsig = TRUE,                   # Draw only links with p <= 0.05
  r = 35,                               # Set the radius of the central network
  distance = 5,                         # Leave a gap around the network
  HeatmapLabelOrient = 45,              # Tilt column labels by 45 degrees
  HeatmapLabelSize = 4,                 # Use small labels for long names

  module_index = "abundance",           # Sum abundances for the module summary
  relation_method = "mantel",           # Compare sample distance matrices

  HeatmapColorBar = list(               # Set low and high colors for each panel
    c("#2166ac", "#b2182b"),            # Color range for Env01
    c("#1b7837", "#762a83"),            # Color range for Env02
    c("#4393c3", "#d6604d"),            # Color range for Env03
    c("#92c5de", "#f4a582")             # Color range for Env04
  ),

  layout = "gephi",                     # Place nodes on concentric rings
  layout_module = "adjacent",           # Keep nodes from each module together
  k_nn = 12,                            # Use the 12 nearest layout positions
  module_strength = 0.5,                # Favor tighter module groups
  shrink = 0.65,                        # Keep 65% of the within-module spread

  node_jitter = TRUE,                   # Add small random offsets to nodes
  node_jitter_sd = 0.1,                 # Set the jitter standard deviation
  node_size = 2,                        # Use one size for all nodes
  node_stroke = 0.25,                   # Give nodes a thin border

  module_outline = TRUE,                # Outline each main module
  module_outline_method = "mascarade",  # Estimate all module boundaries jointly
  module_outline_expand = 1,            # Leave the joint boundaries unscaled
  module_outline_width = 0.65,          # Use thin outlines between modules

  HeatmapScale = 1.5,                   # Enlarge the heatmaps by 50%
  network_outline = TRUE,               # Circle the entire network
  module_label = FALSE                  # Hide labels to leave room for links
)

res2[[2]]  # Show Mantel results with curved links
```

</td></tr></table>

<img src="man/figures/README-module-heatmaps-2.png" alt="Module Mantel tests with curved links" width="100%" style="display: block; margin: auto;" />

## Example 6. Comparing networks across groups

`ggNetView_multi_link()` uses `otu_sample` to split the samples from Example 1 into groups. It builds a network for each group and arranges the networks around a circle. The first call preserves their relative sizes. Inspect `out1$info` for module overlap across groups.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33</pre></td><td valign="top" style="padding:0;border:0">

``` r
data("otu_sample")  # Sample IDs and their group assignments

out1 <- ggNetView_multi_link(
  mat = otu_rare_relative,        # Features in rows, samples in columns
  group_info = otu_sample,        # Match each sample to its network group
  transfrom.method = "none",      # Keep the original relative abundances

  r.threshold = 0.7,              # Minimum absolute correlation for an edge
  p.threshold = 0.05,             # Require an adjusted p-value below 0.05
  method = "WGCNA",               # Compute correlations with WGCNA
  cor.method = "pearson",         # Use Pearson correlations
  proc = "BH",                    # Control the false discovery rate

  module.method = "Fast_greedy",  # Find modules by greedy optimization
  layout_module = "adjacent",     # Keep nodes from each module together
  center = TRUE,                  # Start the first module near the center
  top_modules = 15,               # Keep the 15 largest modules distinct
  layout = "gephi",               # Place nodes on concentric rings
  shrink = 0.5,                   # Keep 50% of the within-module spread

  scale_groups = FALSE,           # Preserve relative network sizes
  node_jitter = TRUE,             # Add small random offsets to nodes
  node_jitter_sd = 0.3,           # Set the jitter standard deviation

  anchor_dist = 30,               # Set the radius of the group circle
  group_label_offset = 4,         # Position labels above the groups
  seed = 1115,                    # Reproduce the group layouts
  orientation = "up",             # Orient the layout upward
  angle = 0                       # Apply no additional rotation
)

p1 <- out1[["p"]]  # Extract the plot with relative sizes
p1
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-18-1.png" alt="Linked group networks retaining their relative sizes" width="100%" style="display: block; margin: auto;" />

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1</pre></td><td valign="top" style="padding:0;border:0">

``` r
out1$info  # Inspect module overlap across groups
```

</td></tr></table>

<details><summary>Show R output</summary>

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

</details>

Set `scale_groups = TRUE` to put the groups on a common scale. The smaller anchor distance, label offset and jitter match the new scale.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30</pre></td><td valign="top" style="padding:0;border:0">

``` r
out2 <- ggNetView_multi_link(
  mat = otu_rare_relative,        # Features in rows, samples in columns
  group_info = otu_sample,        # Match each sample to its network group
  transfrom.method = "none",      # Keep the original relative abundances

  r.threshold = 0.7,              # Minimum absolute correlation for an edge
  p.threshold = 0.05,             # Require an adjusted p-value below 0.05
  method = "WGCNA",               # Compute correlations with WGCNA
  cor.method = "pearson",         # Use Pearson correlations
  proc = "BH",                    # Control the false discovery rate

  module.method = "Fast_greedy",  # Find modules by greedy optimization
  layout_module = "adjacent",     # Keep nodes from each module together
  center = TRUE,                  # Start the first module near the center
  top_modules = 15,               # Keep the 15 largest modules distinct
  layout = "gephi",               # Place nodes on concentric rings
  shrink = 0.5,                   # Keep 50% of the within-module spread

  scale_groups = TRUE,            # Put all groups on the same scale
  node_jitter = TRUE,             # Add small random offsets to nodes
  node_jitter_sd = 0.01,          # Set the jitter standard deviation

  anchor_dist = 1,                # Set the radius of the group circle
  seed = 1115,                    # Reproduce the group layouts
  orientation = "up",             # Orient the layout upward
  angle = 0                       # Apply no additional rotation
)

p2 <- out2[["p"]]  # Extract the plot with a common scale
p2
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-19-1.png" alt="Linked group networks on a common scale" width="100%" style="display: block; margin: auto;" />

## Example 7. Network topology and robustness

This network uses a Bonferroni correction. Pass the same abundance matrix, thresholds and correction to `get_network_topology()` to calculate cohesion, robustness and stability. The random-network comparison leaves some of these fields empty by design.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30</pre></td><td valign="top" style="padding:0;border:0">

``` r
graph_obj <- build_graph_from_mat(
  mat = otu_rare_relative,    # Features in rows, samples in columns
  transfrom.method = "none",  # Keep the original relative abundances
  method = "WGCNA",           # Compute correlations with WGCNA

  proc = "bonferroni",        # Apply the Bonferroni correction
  r.threshold = 0.7,          # Minimum absolute correlation for an edge
  p.threshold = 0.05,         # Require an adjusted p-value below 0.05

  node_annotation = tax_tab,  # Match feature IDs to tax_tab$OTUID
  top_modules = 15,           # Keep the 15 largest modules distinct
  seed = 1115                 # Reproduce module assignments
)

graph_obj  # Inspect the network before analysis

topology_with_mat <- get_network_topology(
  graph_obj = graph_obj,      # Reuse the network built above
  mat = otu_rare_relative,    # Features in rows, samples in columns
  transfrom.method = "none",  # Keep the original relative abundances
  method = "WGCNA",           # Compute correlations with WGCNA

  proc = "bonferroni",        # Apply the Bonferroni correction
  r.threshold = 0.7,          # Match the cutoff used to build the graph
  p.threshold = 0.05,         # Require an adjusted p-value below 0.05

  bootstrap = 100             # Run 100 robustness and random-network trials
)

topology_with_mat  # Compare observed and random networks
```

</td></tr></table>

<details><summary>Show R output</summary>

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

</details>

## Example 8. Zi-Pi node roles

Return to `obj` from Example 1. The within-module degree z-score (Zi) and participation coefficient (Pi) separate peripheral nodes, connectors, module hubs and network hubs. The role counts show why the upper-right quadrant is empty for this dataset.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37</pre></td><td valign="top" style="padding:0;border:0">

``` r
nodes_bulk <- get_graph_nodes(obj)      # Read node attributes from Example 1
adj_mat <- get_graph_adjacency(obj)     # Get the matching adjacency matrix

role_palette <- c(
  "Peripherals" = "#377eb8",  # Low Zi and low Pi
  "Connectors" = "#4daf4a",   # Low Zi and high Pi
  "Module hubs" = "#e41a1c",  # High Zi and low Pi
  "Network hubs" = "#ff7f00"  # High Zi and high Pi
)

zp <- ggnetview_zipi(
  nodes_bulk = nodes_bulk,        # Node table with IDs, modules and degrees
  z_bulk_mat = adj_mat,           # Treat nonzero entries as edges
  modularity_col = "Modularity",  # Read module IDs from this column
  degree_col = "Degree",          # Check the supplied degree column

  zi_threshold = 2.5,             # Zi cutoff for hubs
  pi_threshold = 0.62,            # Pi cutoff for cross-module roles
  na.rm = FALSE,                  # Keep undefined scores in the result

  point_colors = role_palette,    # Color points by their assigned roles
  bg_colors = c(                  # Shade the four role regions
    "Peripherals" = "#f0f0f0",    # Low Zi and low Pi
    "Connectors" = "#d9f0d3",     # Low Zi and high Pi
    "Module hubs" = "#fde0dd",    # High Zi and low Pi
    "Network hubs" = "#fee8c8"    # High Zi and high Pi
  ),
  label_colors = role_palette,    # Match role labels to their point colors
  label_size = 5,                 # Set the role label size
  bg_alpha = 0.35                 # Keep the backgrounds translucent
)

class(zp)            # Check the result type
names(zp)            # Locate the data and plot components
table(zp$data$type)  # Count nodes assigned to each role

zp$plot  # Display the four node roles
```

</td></tr></table>

<img src="man/figures/README-unnamed-chunk-21-1.png" alt="Node roles classified by within-module degree and participation coefficient" width="100%" style="display: block; margin: auto;" />

    #> [1] "list"
    #> [1] "data" "plot"
    #>
    #>  Peripherals   Connectors  Module hubs Network hubs
    #>         1901            8           42            0

## Example 9. Selecting a correlation threshold

`ggNetView_RMT()` scans candidate absolute correlation cutoffs using random matrix theory (RMT). It scores the eigenvalue spacing distribution and the effective matrix size at each cutoff. The full scan on `otu_rare_relative` can take several minutes.

Use `out$chosen_threshold` as a candidate for `r.threshold` in `build_graph_from_mat()`. Check the scores in `out$scores` before choosing a cutoff for your own data.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22</pre></td><td valign="top" style="padding:0;border:0">

``` r
out <- ggNetView_RMT(
  mat = otu_rare_relative,     # Features in rows, samples in columns
  transfrom.method = "none",   # Keep the original relative abundances
  method = "WGCNA",            # Compute correlations with WGCNA
  cor.method = "pearson",      # Use Pearson correlations

  unfold.method = "gaussian",  # Unfold eigenvalues with a Gaussian kernel
  bandwidth = "nrd0",          # Use the nrd0 bandwidth rule
  nr.fit.points = 20,          # Only used for spline unfolding

  discard.outliers = TRUE,     # Use the IQR to filter eigenvalue outliers
  discard.zeros = TRUE,        # Drop features with no remaining links
  min.mat.dim = 40,            # Stop when fewer than 40 features remain
  max.ev.spacing = 3,          # Score eigenvalue spacings up to 3

  save_plots = FALSE,          # Skip diagnostic PNG files
  out_dir = "RMT_plots",       # Destination if plot saving is enabled
  verbose = TRUE,              # Report scan progress in the R console
  seed = 1115                  # Fix the random seed for this scan
)

out$chosen_threshold  # Read the candidate absolute correlation cutoff
```

</td></tr></table>

    #> [1] 0.82

## Example 10. Comparing family removal across networks

Which bacterial or archaeal family has the largest effect on connectivity in each network? Select the 80 most abundant ASVs across all 18 samples, then build a separate network for each group. Each group has six samples. The unadjusted edge filter makes this an exploratory comparison.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39</pre></td><td valign="top" style="padding:0;border:0">

``` r
library(ggNetView)
library(ggplot2)

data("otu_rare_relative")  # ASVs by sample
data("otu_sample")         # Sample IDs and group labels
data("tax_tab")            # Taxonomy for each ASV

# Select the same 80 ASVs for all three groups.
mat <- as.matrix(otu_rare_relative)
mat <- mat[order(rowSums(mat), decreasing = TRUE)[1:80], , drop = FALSE]
taxa <- tax_tab[tax_tab$OTUID %in% rownames(mat), ]
groups <- c("WT", "KO", "OE")

# Build one network per group and name it after the group.
graphs <- setNames(
  lapply(groups, function(group) {
    ids <- otu_sample$Sample[otu_sample$Group == group]

    build_graph_from_mat(
      mat = mat[, ids, drop = FALSE],  # Use this group's six samples
      method = "cor",                  # Estimate correlations with psych
      cor.method = "spearman",         # Correlate ranks across samples
      r.threshold = 0.6,               # Require an absolute correlation >= 0.6
      p.threshold = 0.05,              # Retain pairs with raw P < 0.05
      proc = "none",                   # Skip multiple testing correction
      node_annotation = taxa,          # Attach family names to nodes
      module.method = "Fast_greedy",   # Detect modules by modularity gain
      seed = 1115                      # Reproduce the network fit
    )
  }),
  groups
)

removal <- get_network_perturbation(
  graph_obj_list = graphs,  # Start with the three intact networks
  strategy = "group",       # Remove all nodes in one group at a time
  group_by = "Family",      # Group nodes by taxonomic family
  target = "all"            # Test each family separately
)
```

</td></tr></table>

Each removal starts from the intact group network. The table in `removal$topology` gives the number of removed nodes (`n_removed`) and the values before and after removal. Plot `relative_loss` to compare changes against each network’s own starting value. A positive value means connectivity fell. A negative value means it rose.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47&#10;48&#10;49&#10;50&#10;51&#10;52&#10;53&#10;54&#10;55&#10;56&#10;57&#10;58&#10;59&#10;60&#10;61</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Compare only successful removals for the same topology metric.
loss <- subset(
  removal$topology,
  metric == "Natural_connectivity" & status == "ok"
)
loss$network <- factor(loss$network, levels = groups)         # WT, KO, then OE
loss$family <- reorder(loss$target, loss$relative_loss, max)  # Largest first
pct <- scales::label_percent(accuracy = 0.1)                  # One decimal

p_loss <- ggplot(loss, aes(relative_loss, family, colour = network)) +
  facet_grid(cols = vars(network)) +  # One panel per network
  geom_vline(
    xintercept = 0,     # Mark unchanged connectivity
    colour = "grey65",  # Keep the baseline neutral across groups
    linewidth = 0.4     # Use a finer line than the loss segments
  ) +
  geom_segment(
    aes(
      x = 0,                 # Start from intact connectivity
      xend = relative_loss,  # End at the loss after removal
      yend = family          # Stay on the same family row
    ),
    linewidth = 1.1          # Draw a thicker line than the baseline
  ) +
  geom_point(size = 3) +  # Mark the endpoint of each segment
  geom_text(
    aes(label = pct(relative_loss)),  # Show each change as a percentage
    hjust = 0,                        # Align the left edge of each label
    nudge_x = 0.018,                  # Leave a gap after the point
    size = 3.5,                       # Set label size in mm
    colour = "#22384A"                # Use dark text in every panel
  ) +
  scale_colour_manual(
    values = c(  # Match colors to the three network names
      WT = "#1667A3",
      KO = "#C95028",
      OE = "#008374"
    )
  ) +
  scale_x_continuous(
    labels = scales::label_percent(),        # Format the axis as percentages
    breaks = (0:3) / 10,                     # Mark 0%, 10%, 20% and 30%
    expand = expansion(add = c(0.02, 0.13))  # Reserve space for labels
  ) +
  labs(
    x = "Relative loss of natural connectivity after family removal",
    y = NULL  # Family names identify the rows
  ) +
  theme_minimal(base_size = 12) +  # Set the base font size in points
  theme(
    legend.position = "none",                     # Group names are in titles
    panel.grid.minor = element_blank(),           # Keep major grid lines
    axis.title.x = element_text(
      margin = margin(t = 8)                      # Pad below tick labels
    ),
    panel.grid.major.y = element_blank(),         # Hide horizontal grid lines
    strip.text = element_text(face = "bold"),     # Emphasize network names
    axis.text = element_text(colour = "#22384A")  # Match percentage labels
  )

p_loss
```

</td></tr></table>

<img src="man/figures/README-family-removal-1.png" alt="Relative loss of natural connectivity after removing one family at a time. Loss is greatest for Nitrososphaeraceae in WT and OE and Gaiellaceae in KO." width="100%" style="display: block; margin: auto;" />

Removing Nitrososphaeraceae produces the largest drop in WT and OE. In KO, removing nine Gaiellaceae nodes reduces natural connectivity by 16.0%. Removing just one Cryptosporangiaceae node reduces it by 15.6%.

To compare each loss with random removals of the same number of nodes, add `null_model = "random"` to the call above and inspect `SES` and `FDR` in `removal$topology`. These comparisons apply within each network. See `vignette("network-turnover", package = "ggNetView")` for degree matching and sample-level tests of group differences.

## Example 11. Checking edge and node stability

If we had collected fewer samples, which edges would we recover? Would the same nodes still have the most neighbors? Unlike the node removal in [Example 10](#example-10-comparing-family-removal-across-networks), this analysis rebuilds the network from subsets of the sample columns.

Use the bundled `otu_NatureWater` table. Convert counts to relative abundances using each sample’s full total, then keep the same 100 most abundant features for every fit.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9</pre></td><td valign="top" style="padding:0;border:0">

``` r
library(ggNetView)
library(ggplot2)

data("otu_NatureWater")  # ASV counts with one sample per column

# Divide by each sample's total before selecting the 100 most abundant ASVs.
counts <- as.matrix(otu_NatureWater)
rel <- sweep(counts, 2, colSums(counts), "/")
water <- rel[order(rowMeans(rel), decreasing = TRUE)[1:100], , drop = FALSE]
```

</td></tr></table>

Keep the absolute Spearman correlation cutoff at 0.35 and the BH-adjusted P value below 0.05. Each of the 100 draws takes 948 of the 1,186 samples without replacement. This example treats columns as independent. For repeated measurements, resample at the level of the independent experimental unit.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22</pre></td><td valign="top" style="padding:0;border:0">

``` r
stable <- get_network_stability(
  mat = water,              # Use the same 100 ASVs in every draw
  method = "WGCNA",         # Estimate pairwise correlations with WGCNA
  cor.method = "spearman",  # Correlate ranks across samples
  r.threshold = 0.35,       # Require an absolute correlation >= 0.35
  p.threshold = 0.05,       # Require an adjusted P value below 0.05
  proc = "BH",              # Adjust for multiple tests within each fit
  bootstrap = 100,          # Rebuild the network 100 times
  fraction = 0.8,           # Use 80% of the sample columns per draw
  replace = FALSE,          # Sample without replacement
  seed = 1115               # Reproduce the same subsamples
)

# Count full-network edges that recur in at least 90% of valid draws.
edges <- subset(stable$edge_info, selected)
c(
  full_network = nrow(edges),       # Count all full-sample edges
  recovered_at_least_90_pct = sum(  # Count the subset above the benchmark
    edges$selection_frequency >= 0.90,
    na.rm = TRUE  # Exclude edges with no valid draws
  )
)
```

</td></tr></table>

    #>              full_network recovered_at_least_90_pct
    #>                       309                       258

`ggnetview_stability()` returns a ggplot. Highlight the least frequently recovered edge from the full network and track the eight nodes with the highest full-sample degrees.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Highlight the least frequently recovered edge from the full network.
least <- edges[which.min(edges$selection_frequency), ]

p_edges <- ggnetview_stability(
  stable,           # Reuse the subsampling results
  metric = "edges"  # Plot selection frequency against correlation
) +
  geom_hline(
    yintercept = 0.90,    # Mark the 90% recurrence benchmark
    linetype = "dotted",  # Distinguish it from correlation cutoffs
    colour = "#45647C"    # Use a muted reference line
  ) +
  geom_point(
    data = least,      # Highlight just this pair
    shape = 21,        # Use a circle with a separate fill
    fill = "#CB5426",  # Mark the selected pair in orange
    size = 3           # Enlarge its point
  ) +
  geom_text(
    data = least,  # Label only the highlighted pair
    aes(
      label = sprintf(
        "%s / %s   %.0f%%",  # Show both ASVs and their edge frequency
        from, to, 100 * selection_frequency
      )
    ),
    hjust = 1,          # Right-align the label
    nudge_x = -0.03,    # Place it to the left of the point
    colour = "#A23D1B"  # Match the orange highlight
  ) +
  labs(
    title = "Edge recurrence",
    x = "Full-sample Spearman correlation"
  )

p_ranks <- ggnetview_stability(
  stable,           # Use the same draws as the edge plot
  metric = "rank",  # Compare degree ranks across subsamples
  top_n = 8         # Take the eight highest full-sample degrees
) +
  labs(title = "Degree ranks across subsamples") +
  theme(legend.position = "bottom")  # Place the ASV key below the plot

patchwork::wrap_plots(
  p_edges, p_ranks,
  widths = c(1.15, 1)  # Give the edge label more space
)
```

</td></tr></table>

<img src="man/figures/README-sample-stability-1.png" alt="ASV37 and ASV47 are connected in 45 percent of subsamples. The degree ranks of ASV17 and ASV19 vary less than those of ASV68 and ASV77." width="100%" style="display: block; margin: auto;" />

- **Edges.** The left panel includes pairs selected in the full network or in at least one draw. Of the 309 full-network edges, 258 reach the dotted 90% line. The ASV37–ASV47 correlation is 0.351, just above the cutoff, and the edge appears in 45 of 100 draws. Selection frequency is `n_selected / n_valid`. The 90% line is a descriptive benchmark.
- **Nodes.** Bars span the 2.5th to 97.5th percentiles of degree rank across draws in which each node is present. ASV17 has a median rank of 1. ASV68 and ASV77 tie in the full network but vary widely across draws.

## Example 12. Testing sensitivity to the correlation cutoff

Keep all samples and the same `water` matrix from [Example 11](#example-11-checking-edge-and-node-stability). Change only the absolute correlation cutoff. The scan estimates correlations once, applies the same BH adjustment across all 4,950 pairs and drops isolated nodes at each cutoff.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14</pre></td><td valign="top" style="padding:0;border:0">

``` r
scan <- get_network_sensitivity(
  mat = water,                               # Keep all samples from Example 11
  method = "WGCNA",                          # Estimate correlations once
  cor.method = "spearman",                   # Correlate ranks across samples
  r.threshold = seq(0.25, 0.50, by = 0.05),  # Test six absolute cutoffs
  p.threshold = 0.05,                        # Keep adjusted P < 0.05
  proc = "BH",                               # Adjust across all 4,950 pairs
  seed = 1115                                # Reproduce module detection
)

# Inspect network size, connectivity and leading nodes at each cutoff.
scan$summary[, c(
  "r.threshold", "nodes", "edges", "components", "highest_nodes"
)]
```

</td></tr></table>

    #>   r.threshold nodes edges components highest_nodes
    #> 1        0.25   100   909          1         ASV17
    #> 2        0.30    96   545          1         ASV17
    #> 3        0.35    91   309          1         ASV17
    #> 4        0.40    80   165          1         ASV19
    #> 5        0.45    68    82          5         ASV19
    #> 6        0.50    43    39          8         ASV19

Plot the edge count beside the ranks of the two nodes that each reach first place. The numbers next to the points give each node’s degree. Tied nodes share a rank.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Count the edges retained at each cutoff.
p_count <- ggplot(scan$summary, aes(r.threshold, edges)) +
  geom_col(
    width = 0.032,    # Leave space between adjacent cutoffs
    fill = "#1667A3"  # Use a single color for edge counts
  ) +
  scale_x_continuous(
    breaks = scan$summary$r.threshold  # Mark all six tested cutoffs
  ) +
  geom_text(
    aes(label = edges),  # Print the edge count above each bar
    vjust = -0.5,        # Lift the count above the bar
    colour = "#213E4D"   # Use dark text on white
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))  # Leave room above the tallest bar
  ) +
  labs(
    title = "Edges retained",
    x = "Absolute correlation threshold",
    y = "Edges"
  ) +
  theme_classic(base_size = 12)  # Use a 12-point base font

p_hubs <- ggnetview_stability(
  scan,             # Reuse all six network fits
  metric = "rank",  # Track degree ranks as the cutoff changes
  top_n = 2         # Choose two nodes by their best rank across cutoffs
) +
  geom_text(
    aes(
      label = Degree,                   # Report the neighbor count
      vjust = ifelse(rank == 1, -1, 2)  # Label rank 1 above and rank 2 below
    ),
    colour = "#213E4D",  # Match the edge count labels
    show.legend = FALSE  # Keep text out of the node legend
  ) +
  scale_x_continuous(
    breaks = scan$summary$r.threshold  # Mark all six tested cutoffs
  ) +
  coord_cartesian(ylim = c(0.8, 2.2)) +  # Focus on the first two ranks
  labs(title = "Degree rank and neighbor count") +
  theme(legend.position = "bottom")  # Place the ASV key below the plot

patchwork::wrap_plots(p_count, p_hubs)
```

</td></tr></table>

<img src="man/figures/README-cutoff-sensitivity-1.png" alt="Stricter correlation cutoffs reduce the edge count from 909 to 39. ASV19 overtakes ASV17 between cutoffs of 0.35 and 0.40." width="100%" style="display: block; margin: auto;" />

Raising the cutoff from 0.35 to 0.40 leaves 165 of 309 edges. ASV17 loses nine neighbors (19 to 10), while ASV19 loses six (17 to 11). ASV19 moves into first place even though its degree falls. A node can rank consistently across subsamples at one cutoff and still change rank when the cutoff changes.

See `vignette("network-comparison", package = "ggNetView")` for edge statistics and comparisons between groups.

## Example 13. Comparing WT and KO correlations

Do the same ASVs show different associations in WT and KO? Select the 20 ASVs with the highest mean relative abundance across the 12 samples before comparing groups. For each of the 190 pairs, `get_differential_network()` computes the Spearman correlation in KO minus the correlation in WT.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27</pre></td><td valign="top" style="padding:0;border:0">

``` r
library(ggNetView)
library(ggplot2)

data("otu_rare_relative")  # ASVs by sample
data("otu_sample")         # Sample IDs and group labels

# Select the 20 most abundant ASVs across both groups together.
groups <- c("WT", "KO")  # Reference group first
ids <- otu_sample$Sample[otu_sample$Group %in% groups]
otu <- as.matrix(otu_rare_relative[, ids, drop = FALSE])
otu <- otu[order(rowMeans(otu), decreasing = TRUE)[1:20], , drop = FALSE]

delta <- get_differential_network(
  mat = otu,                # Use the same 20 ASVs in WT and KO
  group_info = otu_sample,  # Match sample IDs to their groups
  groups = groups,          # Subtract WT correlations from KO correlations
  cor.method = "spearman",  # Correlate ranks within each group
  proc = "BH",              # Adjust across all 190 pairs
  p.threshold = 0.05,       # Flag adjusted P values below 0.05
  permutations = 999,       # Allow all 924 distinct label assignments
  bootstrap = 499,          # Estimate intervals from 499 resamples
  seed = 1115               # Reproduce the bootstrap draws
)

tests <- delta$edge_info  # Keep all tested pairs, including nonsignificant ones
delta$sample_counts
delta$settings[c("permutation_type", "permutations")]
```

</td></tr></table>

    #> WT KO
    #>  6  6
    #> $permutation_type
    #> [1] "exact"
    #>
    #> $permutations
    #> [1] 924

With six samples per group, there are only `choose(12, 6) = 924` ways to assign the labels. The budget of 999 covers all of them, so the test enumerates each assignment once. This assumes sample labels are exchangeable under the null. The 499 bootstrap draws supply separate, pointwise intervals in `tests$ci_low` and `tests$ci_high`.

The scatter plot labels the three largest absolute changes. The network normally shows only pairs that pass the adjusted P value threshold. Use `significant_only = FALSE` with `top_n = 20` for an exploratory view. This display choice leaves all 190 pairs in the Benjamini–Hochberg (BH) correction.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23</pre></td><td valign="top" style="padding:0;border:0">

``` r
p_scatter <- ggnetview_differential(
  delta,             # Use the WT and KO comparison
  type = "scatter",  # Plot KO correlations against WT correlations
  top_n = 3          # Label the three largest absolute changes
) +
  labs(
    title = "Correlations in WT and KO",
    subtitle = NULL  # Use the shared subtitle for both panels
  )

net <- ggnetview_differential(
  delta,                             # Reuse the same comparison
  type = "network",                  # Draw ASVs and their associations
  layout = "circle",                 # Arrange ASVs on a circle
  significant_only = FALSE,          # Include nonsignificant pairs for display
  top_n = 20,                        # Show the 20 largest absolute changes
  return_layout = TRUE,              # Keep coordinates for the labels
  node_size_range = c(1.9, 5),       # Scale node size by degree
  node_stroke = 0.3,                 # Draw a thin border around each node
  node_color = "white",              # Separate nodes from connecting lines
  edge_width_range = c(0.38, 1.35),  # Thicken edges with larger changes
  edge_alpha = 0.8                   # Keep overlapping edges visible
)
```

</td></tr></table>

Use the returned coordinates to place each ASV name just outside the circle.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Center labels at the poles and align the rest away from the circle.
xy <- net$layout_data$graph_ly_final
xy$align <- ifelse(abs(xy$x) < 0.1, 0.5, ifelse(xy$x > 0, 0, 1))

p_network <- net$plot +
  ggplot2::geom_text(
    data = xy,  # Use the positions returned by ggNetView
    aes(
      x * 1.115, y * 1.145,  # Move labels just outside the circle
      label = name,          # Show each ASV identifier
      hjust = align          # Align by side of the circle
    ),
    inherit.aes = FALSE,  # Use only the mappings above
    colour = "#18394E",   # Match the panel titles
    size = 3.15           # Fit the ASV names around the circle
  ) +
  expand_limits(
    x = c(-1.46, 1.46),  # Reserve space for the side labels
    y = c(-1.27, 1.27)   # Keep the top and bottom labels visible
  ) +
  labs(
    title = "Exploratory network of the 20 largest changes",
    subtitle = NULL  # Use the shared subtitle for both panels
  ) +
  theme(legend.position = "none")  # Explain the colors in the shared caption
```

</td></tr></table>

Combine the two ggplot2 panels with `patchwork`. The title reports the test result for all 190 pairs.

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1&#10;2&#10;3&#10;4&#10;5&#10;6&#10;7&#10;8&#10;9&#10;10&#10;11&#10;12&#10;13&#10;14&#10;15&#10;16&#10;17&#10;18&#10;19&#10;20&#10;21&#10;22&#10;23&#10;24&#10;25&#10;26&#10;27&#10;28&#10;29&#10;30&#10;31&#10;32&#10;33&#10;34&#10;35&#10;36&#10;37&#10;38&#10;39&#10;40&#10;41&#10;42&#10;43&#10;44&#10;45&#10;46&#10;47&#10;48&#10;49&#10;50&#10;51&#10;52&#10;53&#10;54&#10;55&#10;56</pre></td><td valign="top" style="padding:0;border:0">

``` r
# Check that both panels can be edited with ggplot2.
stopifnot(inherits(p_scatter, "ggplot"), inherits(p_network, "ggplot"))
panel <- theme(
  plot.title = element_text(
    size = 12,          # Match the two panel titles
    face = "bold",      # Emphasize each panel heading
    colour = "#18394E"  # Use the same blue as the ASV labels
  )
)

p_diff <- patchwork::wrap_plots(
  p_scatter + panel,
  p_network + panel,
  widths = c(1, 1.13)  # Give the ASV labels extra space
) +
  patchwork::plot_annotation(
    title = sprintf(  # Count significant pairs across all tests
      "WT vs KO   |   %d of %d pairs have BH-adjusted P < %.2f",
      sum(tests$significant, na.rm = TRUE),
      nrow(tests),
      delta$settings$p.threshold
    ),
    subtitle = sprintf(  # Report group sizes and label assignments
      paste0(
        "WT (n = %d)   /   KO (n = %d)   /   %d ASVs   /   ",
        "%d assignments   /   Minimum adjusted P = %.3f"
      ),
      delta$sample_counts["WT"],
      delta$sample_counts["KO"],
      nrow(otu),
      delta$settings$permutations,
      min(tests$p_adjusted, na.rm = TRUE)
    ),
    caption = paste0(  # Explain how to read the sign of the change
      "KO minus WT. Orange indicates an increase in correlation ",
      "and blue a decrease."
    ),
    theme = theme(
      plot.title = element_text(
        face = "bold",      # Highlight the test result
        size = 18,          # Make it larger than the panel titles
        colour = "#18394E"  # Match the color of the panel titles
      ),
      plot.subtitle = element_text(
        colour = "#526C7C",     # Use a lighter color for study details
        margin = margin(b = 8)  # Leave space above the panels
      ),
      plot.caption = element_text(
        colour = "#526C7C",    # Match the subtitle
        hjust = 0              # Align the caption with the title
      ),
      plot.margin = margin(12, 16, 12, 16)  # Pad the combined plot in points
    )
  )

p_diff
```

</td></tr></table>

<img src="man/figures/README-wt-ko-differential-1.png" alt="WT versus KO correlations for 190 ASV pairs and a circular network of the 20 largest absolute changes. No pair passes the BH-adjusted 0.05 threshold." width="100%" style="display: block; margin: auto;" />

The correlation between `ASV_14` and `ASV_13` changes from −0.943 in WT to 0.771 in KO. Even with this reversal, the smallest adjusted P value across all pairs is 0.503. **None of the 190 pairs passes the 0.05 threshold.**

On the right, thicker edges indicate larger absolute changes. The 20th and 21st pairs tie at 1.20 in absolute change, so the first of the two in `tests` is shown. All 20 nodes stay visible, including four without a displayed edge. Both `p_scatter` and `p_network` are editable ggplot2 objects. Use `ggsave("WT-KO.png", p_diff, width = 10.9, height = 6.55, dpi = 300)` to export the combined figure.

## Session information

<details>

<summary>

R version, platform and packages used for these examples
</summary>

<table class="readme-code" role="presentation" style="display:table;table-layout:fixed;width:100%"><tr style="border:0"><td valign="top" align="right" aria-hidden="true" style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none"><pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">1</pre></td><td valign="top" style="padding:0;border:0">

``` r
sessionInfo()  # Record the R session and package versions
```

</td></tr></table>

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
    #> [1] future_1.70.0    ggNetView_0.5.0  ggnewscale_0.5.2 ggplot2_4.0.3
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
    #>  [88] tidyr_1.3.2            colorspace_2.1-3       patchwork_1.3.2
    #>  [91] nlme_3.1-169           ggforce_0.5.0          htmlTable_2.5.0
    #>  [94] Formula_1.2-5          cli_3.6.6              spatstat.sparse_3.2-0
    #>  [97] textshaping_1.0.5      mascarade_0.4.4        viridisLite_0.4.3
    #> [100] dplyr_1.2.1            gtable_0.3.6           dynamicTreeCut_1.63-1
    #> [103] digest_0.6.39          ggrepel_0.9.8          htmlwidgets_1.6.4
    #> [106] farver_2.1.2           memoise_2.0.1          htmltools_0.5.9
    #> [109] lifecycle_1.0.5        MASS_7.3-65

</details>

[GitHub repository](https://github.com/Jiawang1209/ggNetView) · [User manual](https://jiawang1209.github.io/ggNetView-manual/) · [Report an issue](https://github.com/Jiawang1209/ggNetView/issues)

<h4 align="center">

©微信公众号 RPython
</h4>
