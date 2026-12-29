# ggNetView

**ggNetView** is an R package for building, analyzing and plotting
biological networks. Start with a feature table or combine several
datasets, identify modules, and compare their associations with
environmental variables. The plots are ggplot objects you can customize
and export.

[User manual](https://jiawang1209.github.io/ggNetView-manual/) ·
[GitHub](https://github.com/Jiawang1209/ggNetView) · [Software archive
on Zenodo](https://doi.org/10.5281/zenodo.20175075) · [Release
notes](https://jiawang1209.github.io/ggNetView/NEWS.md)

## Citation

Liu, Y., & Wang, C. (2026). ggNetView: An R package for reproducible
biological network analysis and visualization. *Methods in Ecology and
Evolution*, 17, 3405–3417. <https://doi.org/10.1111/2041-210x.70446>

Run `citation("ggNetView")` in R for the reference and BibTeX entry.

## Quick start

[Install ggNetView](#installation), [choose a graph
builder](#choosing-a-graph-builder), then follow [Example
1](#example-1-building-and-plotting-a-network) from the bundled data to
a PDF. The examples share a single R session.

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

Use **R 4.2 or later** and a C++ toolchain for source installation.
These examples use ggNetView 0.5.0. To install this exact checkout, run
`R CMD INSTALL .` in the project directory after installing the
[dependencies](https://jiawang1209.github.io/ggNetView/DESCRIPTION).

To install the latest version from GitHub, choose **one** of the
following commands in R.

**With devtools**

[TABLE]

**With remotes**

[TABLE]

Install dependencies separately or add optional tools

To prepare an R library in advance, install any missing dependencies
from CRAN. If WGCNA reports missing Bioconductor dependencies, install
`impute` and `preprocessCore` with BiocManager first.

[TABLE]

The following packages support optional analyses, vignettes and tests.
This README uses `ragg` to render the plots in Examples 5 and 10–13.

[TABLE]

## Choosing a graph builder

ggNetView exports **15** functions in the `build_graph_from_*` family.
Choose one based on your input and whether you already have module
assignments.

### Feature matrices

Arrange **features in rows** and **samples in columns**. Give each
feature a unique ID across all matrices. If you supply
`node_annotation`, put these IDs in its first column.

| Input | Function | How modules are assigned |
|----|----|----|
| One matrix | [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md) | Detect communities in a single network |
| Two matrices with the same samples | [`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md) | Detect communities across both feature sets |
| Two matrices with known modules | [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md) | Read the `Modularity` column of `node_annotation` |
| Two or more matrices | [`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md) | Align shared samples and detect communities across feature sets |

The two-matrix and multi-matrix builders default to Pearson correlations
between matrices with both filters off. Set `edge_scope = "all"` to
include within-matrix pairs. Set `r.threshold` for absolute correlation
and `p.threshold` for adjusted p-values. The adjustment specified by
`proc` applies to all unique pairs in scope before filtering.

These four builders support `"cor"`, `"WGCNA"`, `"Hmisc"`, `"SPARCC"`
and `"SpiecEasi"`. SPIEC-EASI keeps nonzero model estimates and ignores
`r.threshold`, `p.threshold` and `proc`. It returns no pairwise
p-values. For multiple inputs, use `transfrom.method` to specify one
transformation per matrix. Inspect `matrix_source` on nodes and
`p_value` and `p_adjusted` on edges. See [Example
1](#example-1-building-and-plotting-a-network) for a single matrix and
the [network construction
guide](https://jiawang1209.github.io/ggNetView/articles/correlation-networks.html)
for multiple matrices.

### Adjacency matrices and existing networks

| Input | Function | When to use it |
|----|----|----|
| One adjacency matrix | [`build_graph_from_adj_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_adj_mat.md) | Detect communities from existing connections |
| Adjacency matrix and module labels | [`build_graph_from_adj_mat_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_adj_mat_module.md) | Use the `Modularity` column of `node_annotation` |
| Several adjacency matrices for the same features | [`build_graph_from_consensus()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_consensus.md) | Combine results from multiple inference methods |
| Edge list | [`build_graph_from_df()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_df.md) | Detect communities from `from`, `to` and optional `weight` columns |
| Edge list and module labels | [`build_graph_from_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_module.md) | Use the `Modularity` column of `node_annotation` |
| Separate node and edge tables | [`build_graph_from_node_edge()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_node_edge.md) | Keep every listed node, including isolated nodes |
| An igraph object | [`build_graph_from_igraph()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_igraph.md) | Reuse vertex module labels or detect communities |

For example, the bundled protein interaction data have separate tables
for proteins and interactions. Keep all proteins in the node table, even
those without an interaction.

[TABLE]

### Specialized inputs and plots

| Input | Function | When to use it |
|----|----|----|
| WGCNA topological overlap (TOM) edges and modules | [`build_graph_from_wgcna()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_wgcna.md) | Supply long-format edges and a module table with `ID` and `Module` |
| STRING interaction file or data frame | [`build_graph_from_stringdb()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_stringdb.md) | Build a protein interaction network from STRING scores |
| GO enrichment results from clusterProfiler | [`build_graph_from_enrichGO()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_enrichGO.md) | Connect ontology categories to enriched GO terms |
| Edge list and node composition data | [`build_graph_from_pie()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_pie.md) | Prepare a network with pie charts as nodes |

## Example 1. Building and plotting a network

### Load the packages

[TABLE]

### Inspect the data

The three abundance tables show raw counts, rarefied counts and relative
abundance after rarefaction. The graph uses `otu_rare_relative`.

[TABLE]

``` R
#>        KO1  KO2  KO3  KO4  KO5
#> ASV_1 1113 1968  816 1372 1062
#> ASV_2 1922 1227 2355 2218 2885
#> ASV_3  568  460  899  902 1226
#> ASV_4 1433  400  535  759 1287
#> ASV_6  882  673  819  888 1475
```

[TABLE]

``` R
#>        KO1  KO2  KO3  KO4  KO5
#> ASV_1  992 1636  604 1084  806
#> ASV_2 1725 1018 1814 1743 2196
#> ASV_3  520  389  687  701  932
#> ASV_4 1280  328  425  580 1004
#> ASV_6  794  557  633  706 1142
```

[TABLE]

``` R
#>              KO1        KO2        KO3        KO4        KO5
#> ASV_1 0.03306667 0.05453333 0.02013333 0.03613333 0.02686667
#> ASV_2 0.05750000 0.03393333 0.06046667 0.05810000 0.07320000
#> ASV_3 0.01733333 0.01296667 0.02290000 0.02336667 0.03106667
#> ASV_4 0.04266667 0.01093333 0.01416667 0.01933333 0.03346667
#> ASV_6 0.02646667 0.01856667 0.02110000 0.02353333 0.03806667
```

The first column of `tax_tab`, `OTUID`, matches the row names of the
abundance table.

[TABLE]

``` R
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

Keep pairs with an absolute Pearson correlation of at least 0.7 and a
Benjamini–Hochberg adjusted p-value below 0.05. The argument name
`transfrom.method` follows the package API. Use `"none"` here because
the input already contains relative abundances.

[TABLE]

Show R output

``` R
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

Both plots use `layout_module = "adjacent"` to keep nodes from the same
module close together. The first uses `layout = "gephi"` to place nodes
on concentric rings.

[TABLE]

![Network with nodes colored by module and gray
edges](reference/figures/README-unnamed-chunk-8-1.png)

Change only `layout` to `"pack"` to arrange the same nodes in a compact
disk. The colors still identify the same modules. See the [layout
gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html)
for more options.

[TABLE]

![Network packed into a disk with neighboring nodes from the same module
shown in the same color](reference/figures/README-pack-adjacent-1.png)

Save the two plots as separate PDFs in the `Output` directory.

[TABLE]

### Shared colors for ForceAtlas2 and WGCNA

The next two layouts use the same 1,951 nodes, 8,732 edges and module
assignments as the ring and disk layouts above. Run this block once to
give each module the same color in both plots.

The 15 main modules each have a distinct color. Edges within a module
share its color, so you can follow the gray-blue links between groups.
Gray nodes belong to smaller modules grouped under `Others`.

[TABLE]

### ForceAtlas2 and automatic node spacing

In ForceAtlas2, connected nodes attract each other and all nodes repel
each other. The [shared
colors](#shared-colors-for-forceatlas2-and-wgcna) let you follow
connections between the densely linked parts of each module.

[TABLE]

![ForceAtlas2 layout with nodes sized by degree, colored links within
modules and gray-blue links between
groups](reference/figures/README-forceatlas2-1.png)

`module_strength = 0.25` adds a gentle pull toward the center of each
assigned module. Try `0.5` for tighter groups or `0` to let the layout
ignore module labels. See
[`?forceatlas2`](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
for gravity, repulsion and LinLog settings.

You can also use `prevent_overlap = TRUE` with other layouts. After any
jitter, ggNetView uses the panel dimensions, node sizes and strokes to
separate nodes. Here the requested gap is 0.25 mm. Saving the same plot
at a new size recalculates that spacing without repeating the
simulation.

[TABLE]

Leave `overlap_span_mm` unset for automatic spacing. If the panel is too
small, reduce `node_size_range` or enlarge the output. See
[`?ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
for fixed coordinates and `return_layout`.

### Grouped layouts and density maps

Use `multipartite_linear` for one column per group and
`circular_modules_centered` to keep one group in the middle. With
`core_periphery`, high-scoring nodes appear near the centre and ties
share a radius. Keep the returned layout to draw a density map at the
same coordinates.

[TABLE]

The density map reuses the grouping, labels and positions in `net`. Use
`node_label = NULL` to hide the labels or add a network layer with
`ggnetview_density(net, weight = "Strength", edge_alpha = 0.15)`. When
using automatic node separation, draw `net$plot` first or set a fixed
`overlap_span_mm` in
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

The [layout
gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html)
shows how to choose the central group, change column spacing and adjust
the density map.

### WGCNA with ordered modules

Use `layout = "WGCNA"` to lay out each module independently and pack the
modules into disks. Each disk has an area proportional to its node
count. With `layout_module = "order"`, ggNetView places the largest
modules first and `Others` last. The gray-blue edges show connections
between disks, but they do not determine how close the disks are.

This example reuses the [same graph and
colors](#shared-colors-for-forceatlas2-and-wgcna). You can use this
layout with a graph built from a feature matrix, even without a WGCNA
results file.

[TABLE]

![WGCNA layout with modules packed by size, gray-blue edges between
modules and smaller modules grouped in
gray](reference/figures/README-wgcna-order-1.png)

### Module outlines

[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
leaves module outlines off by default. Set `module_outline = TRUE` to
draw the default **spline** boundary around each eligible module. In
this plot, edge colors show the sign of the correlation and labels
identify modules.

[TABLE]

![Labeled modules with spline boundaries and edges colored by
correlation sign](reference/figures/README-unnamed-chunk-9-1.png)

[TABLE]

| `module_outline_method` | Boundary | Tuning |
|----|----|----|
| `"spline"` (default) | A smooth curve around each module | `module_outline_q` sets the radial quantile |
| `"kde"` | A density contour that can split into several regions | `module_outline_q` sets coverage and `module_outline_bandwidth` controls smoothing |
| `"mascarade"` | Boundaries computed jointly by [`mascarade::generateMask()`](https://alserglab.github.io/mascarade/reference/generateMask.html), including separate regions and holes | Ignores the quantile and bandwidth settings |

`module_outline_expand` scales each polygon about its centroid. Set it
to `1` to keep the boundaries estimated jointly by `"mascarade"`. Larger
values can make neighboring outlines overlap. The dashed lines trace
dense regions, so some nodes can fall outside their module’s outline.

[TABLE]

![Joint module boundaries drawn with dashed lines using
mascarade](reference/figures/README-mascarade-outline-1.png)

[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
draws circles by default. Set `module_outline = "manual"` there to use
the selected method. `network_outline` controls the outer boundary of
the entire network separately.

### Color nodes by taxonomy

Keep the module labels and boundaries while mapping the node fill to
`Phylum`.

[TABLE]

![Nodes filled by phylum within labeled
modules](reference/figures/README-unnamed-chunk-10-1.png)

[TABLE]

Map both the fill and the border of each node to `Phylum`.

[TABLE]

![Node fills and borders colored by
phylum](reference/figures/README-unnamed-chunk-11-1.png)

[TABLE]

### Label high-degree nodes

Use `node_label = "top1"` to label one node with the highest degree in
each group. `module_label` controls the module labels independently.

[TABLE]

![Module labels and one highest-degree node label per
group](reference/figures/README-unnamed-chunk-12-1.png)

[TABLE]

### Circular dendrogram

Use `layout = "dendrogram"` to show a hierarchy. In this example, follow
a branch from **Proteins** through module **A** to protein **A1**. The
104 branches record membership. The 200 protein interactions in
`ppi_module$ppi` stay in the original dataset.

[TABLE]

![Circular tree with four modules A to D containing 10, 20, 30 and 40
proteins respectively](reference/figures/README-dendrogram-1.png)

If you already have a parent–child table, you can skip `vertices` and
use `tidygraph::as_tbl_graph(branches, directed = TRUE)`. For an
undirected network, build the tree from its module assignments as shown
in the [layout
gallery](https://jiawang1209.github.io/ggNetView/articles/layout-gallery.html#circular-dendrogram).
To display the original interactions, use a network layout such as
`"gephi"`.

## Example 2. Extracting a subgraph

Select module `"1"` from `obj` in Example 1 and inspect the components
returned by
[`get_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/get_subgraph.md).

[TABLE]

Show R output

``` R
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
```

[TABLE]

``` R
#> [1] "sub_graph_all"    "stat_module"      "sub_graph_select"
```

## Example 3. Species and environmental variables

Use
[`gglink_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmaps.md)
to link eight species variables to four groups of environmental
variables. These two tables have samples in rows. This example uses
Pearson correlations and displays the first plot with straight links.

[TABLE]

[TABLE]

![Pearson correlations between species and four groups of environmental
variables](reference/figures/README-unnamed-chunk-15-1.png)

## Example 4. Filtering links and changing colors

Reuse `Envdf_4st` and `Spedf` from Example 3. Keep links with p-values
at or below 0.05, choose a color scale for each environmental block and
display the second plot with curved links.

[TABLE]

![Curved links for significant correlations with three environmental
groups](reference/figures/README-unnamed-chunk-16-1.png)

## Example 5. Modules and the environment

Build a network with a 0.75 correlation cutoff. The first two plots
compare `center = TRUE` and `center = FALSE`. With adjacent placement,
this changes where the first module starts.

[TABLE]

![Network with a central starting
position](reference/figures/README-unnamed-chunk-17-1.png)

[TABLE]

![Network with a random starting
position](reference/figures/README-unnamed-chunk-17-2.png)

Show R output

``` R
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

Both plots use `module_strength = 0.5` to bring nodes closer to their
own module centers. Then `module_outline_method = "mascarade"` estimates
all module boundaries together. These settings affect only the plot.

`res[[1]]` shows correlations between module eigengenes (first principal
components) and environmental variables with straight links. `res2[[2]]`
shows Mantel test results with curved links. By default, each Mantel
test compares distances based on all features in one module with
distances for one environmental variable. Both `res[[3]]` and
`res2[[3]]` contain the full results before significance filtering.

[TABLE]

![Environmental correlations with module
eigengenes](reference/figures/README-module-heatmaps-1.png)

[TABLE]

![Module Mantel tests with curved
links](reference/figures/README-module-heatmaps-2.png)

## Example 6. Comparing networks across groups

[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
uses `otu_sample` to split the samples from Example 1 into groups. It
builds a network for each group and arranges the networks around a
circle. The first call preserves their relative sizes. Inspect
`out1$info` for module overlap across groups.

[TABLE]

![Linked group networks retaining their relative
sizes](reference/figures/README-unnamed-chunk-18-1.png)

[TABLE]

Show R output

``` R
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

Set `scale_groups = TRUE` to put the groups on a common scale. The
smaller anchor distance, label offset and jitter match the new scale.

[TABLE]

![Linked group networks on a common
scale](reference/figures/README-unnamed-chunk-19-1.png)

## Example 7. Network topology and robustness

This network uses a Bonferroni correction. Pass the same abundance
matrix, thresholds and correction to
[`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
to calculate cohesion, robustness and stability. The random-network
comparison leaves some of these fields empty by design.

[TABLE]

Show R output

``` R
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
```

## Example 8. Zi-Pi node roles

Return to `obj` from Example 1. The within-module degree z-score (Zi)
and participation coefficient (Pi) separate peripheral nodes,
connectors, module hubs and network hubs. The role counts show why the
upper-right quadrant is empty for this dataset.

[TABLE]

![Node roles classified by within-module degree and participation
coefficient](reference/figures/README-unnamed-chunk-21-1.png)

``` R
#> [1] "list"
#> [1] "data" "plot"
#>
#>  Peripherals   Connectors  Module hubs Network hubs
#>         1901            8           42            0
```

## Example 9. Selecting a correlation threshold

[`ggNetView_RMT()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_RMT.md)
scans candidate absolute correlation cutoffs using random matrix theory
(RMT). It scores the eigenvalue spacing distribution and the effective
matrix size at each cutoff. The full scan on `otu_rare_relative` can
take several minutes.

Use `out$chosen_threshold` as a candidate for `r.threshold` in
[`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).
Check the scores in `out$scores` before choosing a cutoff for your own
data.

[TABLE]

``` R
#> [1] 0.82
```

## Example 10. Comparing family removal across networks

Which bacterial or archaeal family has the largest effect on
connectivity in each network? Select the 80 most abundant ASVs across
all 18 samples, then build a separate network for each group. Each group
has six samples. The unadjusted edge filter makes this an exploratory
comparison.

[TABLE]

Each removal starts from the intact group network. The table in
`removal$topology` gives the number of removed nodes (`n_removed`) and
the values before and after removal. Plot `relative_loss` to compare
changes against each network’s own starting value. A positive value
means connectivity fell. A negative value means it rose.

[TABLE]

![Relative loss of natural connectivity after removing one family at a
time. Loss is greatest for Nitrososphaeraceae in WT and OE and
Gaiellaceae in KO.](reference/figures/README-family-removal-1.png)

Removing Nitrososphaeraceae produces the largest drop in WT and OE. In
KO, removing nine Gaiellaceae nodes reduces natural connectivity by
16.0%. Removing just one Cryptosporangiaceae node reduces it by 15.6%.

To compare each loss with random removals of the same number of nodes,
add `null_model = "random"` to the call above and inspect `SES` and
`FDR` in `removal$topology`. These comparisons apply within each
network. See
[`vignette("network-turnover", package = "ggNetView")`](https://jiawang1209.github.io/ggNetView/articles/network-turnover.md)
for degree matching and sample-level tests of group differences.

## Example 11. Checking edge and node stability

If we had collected fewer samples, which edges would we recover? Would
the same nodes still have the most neighbors? Unlike the node removal in
[Example 10](#example-10-comparing-family-removal-across-networks), this
analysis rebuilds the network from subsets of the sample columns.

Use the bundled `otu_NatureWater` table. Convert counts to relative
abundances using each sample’s full total, then keep the same 100 most
abundant features for every fit.

[TABLE]

Keep the absolute Spearman correlation cutoff at 0.35 and the
BH-adjusted P value below 0.05. Each of the 100 draws takes 948 of the
1,186 samples without replacement. This example treats columns as
independent. For repeated measurements, resample at the level of the
independent experimental unit.

[TABLE]

``` R
#>              full_network recovered_at_least_90_pct
#>                       309                       258
```

[`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md)
returns a ggplot. Highlight the least frequently recovered edge from the
full network and track the eight nodes with the highest full-sample
degrees.

[TABLE]

![ASV37 and ASV47 are connected in 45 percent of subsamples. The degree
ranks of ASV17 and ASV19 vary less than those of ASV68 and
ASV77.](reference/figures/README-sample-stability-1.png)

- **Edges.** The left panel includes pairs selected in the full network
  or in at least one draw. Of the 309 full-network edges, 258 reach the
  dotted 90% line. The ASV37–ASV47 correlation is 0.351, just above the
  cutoff, and the edge appears in 45 of 100 draws. Selection frequency
  is `n_selected / n_valid`. The 90% line is a descriptive benchmark.
- **Nodes.** Bars span the 2.5th to 97.5th percentiles of degree rank
  across draws in which each node is present. ASV17 has a median rank
  of 1. ASV68 and ASV77 tie in the full network but vary widely across
  draws.

## Example 12. Testing sensitivity to the correlation cutoff

Keep all samples and the same `water` matrix from [Example
11](#example-11-checking-edge-and-node-stability). Change only the
absolute correlation cutoff. The scan estimates correlations once,
applies the same BH adjustment across all 4,950 pairs and drops isolated
nodes at each cutoff.

[TABLE]

``` R
#>   r.threshold nodes edges components highest_nodes
#> 1        0.25   100   909          1         ASV17
#> 2        0.30    96   545          1         ASV17
#> 3        0.35    91   309          1         ASV17
#> 4        0.40    80   165          1         ASV19
#> 5        0.45    68    82          5         ASV19
#> 6        0.50    43    39          8         ASV19
```

Plot the edge count beside the ranks of the two nodes that each reach
first place. The numbers next to the points give each node’s degree.
Tied nodes share a rank.

[TABLE]

![Stricter correlation cutoffs reduce the edge count from 909 to 39.
ASV19 overtakes ASV17 between cutoffs of 0.35 and
0.40.](reference/figures/README-cutoff-sensitivity-1.png)

Raising the cutoff from 0.35 to 0.40 leaves 165 of 309 edges. ASV17
loses nine neighbors (19 to 10), while ASV19 loses six (17 to 11). ASV19
moves into first place even though its degree falls. A node can rank
consistently across subsamples at one cutoff and still change rank when
the cutoff changes.

See
[`vignette("network-comparison", package = "ggNetView")`](https://jiawang1209.github.io/ggNetView/articles/network-comparison.md)
for edge statistics and comparisons between groups.

## Example 13. Comparing WT and KO correlations

Do the same ASVs show different associations in WT and KO? Select the 20
ASVs with the highest mean relative abundance across the 12 samples
before comparing groups. For each of the 190 pairs,
[`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md)
computes the Spearman correlation in KO minus the correlation in WT.

[TABLE]

``` R
#> WT KO
#>  6  6
#> $permutation_type
#> [1] "exact"
#>
#> $permutations
#> [1] 924
```

With six samples per group, there are only `choose(12, 6) = 924` ways to
assign the labels. The budget of 999 covers all of them, so the test
enumerates each assignment once. This assumes sample labels are
exchangeable under the null. The 499 bootstrap draws supply separate,
pointwise intervals in `tests$ci_low` and `tests$ci_high`.

The scatter plot labels the three largest absolute changes. The network
normally shows only pairs that pass the adjusted P value threshold. Use
`significant_only = FALSE` with `top_n = 20` for an exploratory view.
This display choice leaves all 190 pairs in the Benjamini–Hochberg (BH)
correction.

[TABLE]

Use the returned coordinates to place each ASV name just outside the
circle.

[TABLE]

Combine the two ggplot2 panels with `patchwork`. The title reports the
test result for all 190 pairs.

[TABLE]

![WT versus KO correlations for 190 ASV pairs and a circular network of
the 20 largest absolute changes. No pair passes the BH-adjusted 0.05
threshold.](reference/figures/README-wt-ko-differential-1.png)

The correlation between `ASV_14` and `ASV_13` changes from −0.943 in WT
to 0.771 in KO. Even with this reversal, the smallest adjusted P value
across all pairs is 0.503. **None of the 190 pairs passes the 0.05
threshold.**

On the right, thicker edges indicate larger absolute changes. The 20th
and 21st pairs tie at 1.20 in absolute change, so the first of the two
in `tests` is shown. All 20 nodes stay visible, including four without a
displayed edge. Both `p_scatter` and `p_network` are editable ggplot2
objects. Use
`ggsave("WT-KO.png", p_diff, width = 10.9, height = 6.55, dpi = 300)` to
export the combined figure.

## Session information

R version, platform and packages used for these examples

[TABLE]

``` R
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
```

[GitHub repository](https://github.com/Jiawang1209/ggNetView) · [User
manual](https://jiawang1209.github.io/ggNetView-manual/) · [Report an
issue](https://github.com/Jiawang1209/ggNetView/issues)

#### ©微信公众号 RPython
