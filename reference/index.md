# Package index

## Network builders

Construct a tidygraph network object from various input types. All
builders return a module-annotated graph ready for
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

- [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md)
  : Build a correlation-based network from a matrix
- [`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md)
  : Build a network from two feature matrices
- [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md)
  : Build a two-matrix network with user-supplied modules
- [`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md)
  : Build a network from two or more feature matrices
- [`build_graph_from_adj_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_adj_mat.md)
  : Build a correlation-based network from a adjacency matrix
- [`build_graph_from_adj_mat_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_adj_mat_module.md)
  : Build a graph object from a adjacency matrix and module Info
- [`build_graph_from_df()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_df.md)
  : Build a graph object from a data frame
- [`build_graph_from_igraph()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_igraph.md)
  : Build a graph object from a graph object
- [`build_graph_from_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_module.md)
  : Build a graph object from a data frame and module Info
- [`build_graph_from_wgcna()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_wgcna.md)
  : Build a graph object from WGCNA result
- [`build_graph_from_pie()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_pie.md)
  : Build a pie graph object from a data frame
- [`build_graph_from_enrichGO()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_enrichGO.md)
  : Build a graph object from GO enrichment analysis
- [`build_graph_from_consensus()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_consensus.md)
  : Build a consensus graph object from multiple adjacency matrices
- [`build_graph_from_node_edge()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_node_edge.md)
  : Build a graph object from separate node and edge tables
- [`build_graph_from_stringdb()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_stringdb.md)
  : Build a graph object from a STRING database export

## Visualisation

Plot networks, heatmaps, and multi-network comparisons.

- [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  : Visualize a network with custom layouts
- [`forceatlas2`](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
  [`ForceAtlas2`](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
  [`create_layout_forceatlas2`](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
  : ForceAtlas2 network layout
- [`ggnetview_density()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_density.md)
  : Draw a weighted density map at network node positions
- [`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md)
  : Plot a threshold scan or sample resampling analysis
- [`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md)
  : Plot differences in correlations or network topology between two
  groups
- [`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md)
  : Visualize network with custom layouts in different samples
- [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  : Visualize multiple networks and show the connections between them to
  highlight key members within the networks
- [`gglink_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmaps.md)
  : Multi-orientation species-environment correlation / Mantel heatmap
- [`gglink_heatmaps_2()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmaps_2.md)
  : Visualize multi-orientation environmental-species correlation
  heatmaps (adaptive sizing)
- [`gglink_heatmap_triple()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmap_triple.md)
  : Visualize multi-orientation environmental-species correlation
  heatmaps2
- [`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
  : Network + module-environment heatmaps with shared Mantel API
- [`ggnetview_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_subgraph.md)
  : Visualize a network with a magnified (zoomed) module subgraph
- [`ggnetview_zipi()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_zipi.md)
  : Compute Zi-Pi (within-module connectivity and participation
  coefficient)
- [`ggnetview_perturbation_curve()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_perturbation_curve.md)
  : Plot a network perturbation (attack) curve
- [`ggnetview_perturbation_heatmap()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_perturbation_heatmap.md)
  : Compare the effects of node removals across networks
- [`ggnetview_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_role_transition.md)
  : Visualize node role transitions between networks

## Network analysis

Compute topology metrics, extract subgraphs, and perform statistical
tests.

- [`get_network_sensitivity()`](https://jiawang1209.github.io/ggNetView/reference/get_network_sensitivity.md)
  : Scan absolute correlation thresholds on a single network
- [`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md)
  : Estimate network stability by resampling independent samples
- [`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md)
  : Compare correlations across groups by permuting sample labels
- [`get_differential_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_topology.md)
  : Compare network topology across groups by permuting sample labels
- [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
  : Create network topology
- [`get_network_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology_parallel.md)
  : Create network topology in parallel
- [`get_sample_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph.md)
  : Extract sample-level subgraphs from a graph object
- [`get_sample_subgraph_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph_topology.md)
  : Create sample-level subgraph topology from a global network
- [`get_sample_subgraph_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph_topology_parallel.md)
  : Create sample-level subgraph topology in parallel
- [`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md)
  : Structural perturbation ("virtual attack") of a network
- [`get_node_robustness()`](https://jiawang1209.github.io/ggNetView/reference/get_node_robustness.md)
  : Leave-one-node-out structural robustness
- [`get_network_critical_point()`](https://jiawang1209.github.io/ggNetView/reference/get_network_critical_point.md)
  : Locate a loss threshold or a change in the slope of an attack curve
- [`get_network_overlap()`](https://jiawang1209.github.io/ggNetView/reference/get_network_overlap.md)
  : Compare network membership and extract shared and exclusive
  subnetworks
- [`get_network_rewiring()`](https://jiawang1209.github.io/ggNetView/reference/get_network_rewiring.md)
  : Separate edge changes among shared nodes from node turnover
- [`get_module_preservation()`](https://jiawang1209.github.io/ggNetView/reference/get_module_preservation.md)
  : Compare module membership, internal density and hubs between graphs
- [`get_node_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/get_node_role_transition.md)
  : Track node roles across networks
- [`get_node_influence()`](https://jiawang1209.github.io/ggNetView/reference/get_node_influence.md)
  : Propagate a virtual perturbation from source node(s) across the
  network
- [`get_node_centrality()`](https://jiawang1209.github.io/ggNetView/reference/get_node_centrality.md)
  : Compute per-node centralities and attach them to a graph object
- [`get_node_ivi()`](https://jiawang1209.github.io/ggNetView/reference/get_node_ivi.md)
  : Compute the Integrated Value of Influence (IVI) per node
- [`press_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/press_perturbation.md)
  : Press-perturbation (sustained-disturbance) analysis
- [`ggNetView_RMT()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_RMT.md)
  : One-shot, non-interactive RMT threshold scan with auto selection
- [`mantel_pairwise()`](https://jiawang1209.github.io/ggNetView/reference/mantel_utils.md)
  [`mantel_between_blocks()`](https://jiawang1209.github.io/ggNetView/reference/mantel_utils.md)
  [`mantel_block_vs_col()`](https://jiawang1209.github.io/ggNetView/reference/mantel_utils.md)
  : Mantel test utilities for species-environment distance matrix
  correlation

## Correlation & inference engines

Low-level correlation and network-inference functions powered by Rcpp.
These are called internally by the builders but can also be used
directly.

- [`sparcc_matrix_rcpp()`](https://jiawang1209.github.io/ggNetView/reference/sparcc_matrix_rcpp.md)
  : SparCC correlation matrix (Rcpp implementation)
- [`sparcc_pvalue_rcpp()`](https://jiawang1209.github.io/ggNetView/reference/sparcc_pvalue_rcpp.md)
  : SparCC p-value matrix (Rcpp implementation)
- [`spieceasi_matrix_rcpp()`](https://jiawang1209.github.io/ggNetView/reference/spieceasi_matrix_rcpp.md)
  : SPIEC-EASI matrix (Rcpp implementation)

## Graph utilities

Extract, transform, reorder, and export graph components.

- [`get_graph_nodes()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_nodes.md)
  : Extract node table from graph object
- [`get_graph_adjacency()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_adjacency.md)
  : Extract adjacency matrix from graph object
- [`get_info_from_graph()`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md)
  : Extract node and edge information from graph object
- [`get_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/get_subgraph.md)
  : Extract subgrah from graph object
- [`order_graph()`](https://jiawang1209.github.io/ggNetView/reference/order_graph.md)
  : Reorder the Modularity from graph object
- [`update_graph_modules()`](https://jiawang1209.github.io/ggNetView/reference/update_graph_modules.md)
  : Update module names in an existing graph object
- [`update_graph_modules2()`](https://jiawang1209.github.io/ggNetView/reference/update_graph_modules2.md)
  : Update module assignments from an existing column in graph object
- [`export_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/export_ggnetview.md)
  : Save a ggNetView with sensible defaults
- [`trans_adjacency_matrix_to_df()`](https://jiawang1209.github.io/ggNetView/reference/trans_adjacency_matrix_to_df.md)
  : Trans adjacency matrix to edge data frame
- [`trans_TOM_in_WGCNA()`](https://jiawang1209.github.io/ggNetView/reference/trans_TOM_in_WGCNA.md)
  : Translate TOM matrin to create graph object
- [`angle_utils`](https://jiawang1209.github.io/ggNetView/reference/angle_utils.md)
  : Angle helpers for ggNetView layout parameters
- [`deg()`](https://jiawang1209.github.io/ggNetView/reference/deg.md) :
  Convert degrees to radians

## Themes & scales

ggplot2 theme and colour/fill scale helpers for consistent network
aesthetics.

- [`theme_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/theme_ggnetview.md)
  : ggNetView Theme
- [`scale_color_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/scale_color_ggnetview.md)
  : Custom discrete color scale for ggNetView
- [`scale_fill_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/scale_fill_ggnetview.md)
  : Custom discrete fill scale for ggNetView
- [`get_palette()`](https://jiawang1209.github.io/ggNetView/reference/get_palette.md)
  : Generate a named color palette for discrete classes

## Datasets

Bundled example data used throughout the documentation, vignettes and
`\examples`.

- [`otu_tab`](https://jiawang1209.github.io/ggNetView/reference/otu_tab.md)
  : Example OTU abundance table
- [`otu_rare`](https://jiawang1209.github.io/ggNetView/reference/otu_rare.md)
  : Rarefied OTU abundance table
- [`otu_rare_relative`](https://jiawang1209.github.io/ggNetView/reference/otu_rare_relative.md)
  : Relative-abundance OTU table
- [`otu_sample`](https://jiawang1209.github.io/ggNetView/reference/otu_sample.md)
  : Sample metadata for the OTU example
- [`tax_tab`](https://jiawang1209.github.io/ggNetView/reference/tax_tab.md)
  : Taxonomy annotation table
- [`otu_NatureWater`](https://jiawang1209.github.io/ggNetView/reference/otu_NatureWater.md)
  : Larger OTU table from a published water-quality study
- [`tax_NatureWater`](https://jiawang1209.github.io/ggNetView/reference/tax_NatureWater.md)
  : Taxonomy table for \[otu_NatureWater\]
- [`BASV_tab`](https://jiawang1209.github.io/ggNetView/reference/BASV_tab.md)
  : Bacterial ASV demonstration table
- [`FASV_tab`](https://jiawang1209.github.io/ggNetView/reference/FASV_tab.md)
  : Fungal ASV demonstration table
- [`Spedf`](https://jiawang1209.github.io/ggNetView/reference/Spedf.md)
  : Species composition table for link-heatmap examples
- [`Envdf`](https://jiawang1209.github.io/ggNetView/reference/Envdf.md)
  : Environmental variables (single block)
- [`Envdf_4st`](https://jiawang1209.github.io/ggNetView/reference/Envdf_4st.md)
  : Environmental variables across four sampling stages
- [`Envdf_4st_2`](https://jiawang1209.github.io/ggNetView/reference/Envdf_4st_2.md)
  : Alternative four-stage environmental dataset
- [`adjacency_matrix_example`](https://jiawang1209.github.io/ggNetView/reference/adjacency_matrix_example.md)
  : Pre-computed adjacency matrix
- [`double_mat_node_df`](https://jiawang1209.github.io/ggNetView/reference/double_mat_node_df.md)
  : Two-block node table for double-matrix examples
- [`double_mat_node_df_with_modularity`](https://jiawang1209.github.io/ggNetView/reference/double_mat_node_df_with_modularity.md)
  : Two-block node table with pre-computed modularity
- [`ppi_example`](https://jiawang1209.github.io/ggNetView/reference/ppi_example.md)
  : Protein-protein interaction example
- [`ppi_module`](https://jiawang1209.github.io/ggNetView/reference/ppi_module.md)
  : Protein-protein interaction example with module assignment

## Re-exports

- [`` `%>%` ``](https://jiawang1209.github.io/ggNetView/reference/pipe.md)
  : Pipe operator
