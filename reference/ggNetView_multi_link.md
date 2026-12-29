# Visualize multiple networks and show the connections between them to highlight key members within the networks

Provide either `(mat, group_info)` or `graph_obj_list` as input. When
`graph_obj_list` is provided, `mat` and `group_info` are ignored.

## Usage

``` r
ggNetView_multi_link(
  mat = NULL,
  group_info = NULL,
  graph_obj_list = NULL,
  transfrom.method = c("none", "scale", "center", "log2", "log10", "ln", "rrarefy",
    "rrarefy_relative"),
  r.threshold = 0.7,
  p.threshold = 0.05,
  method = c("WGCNA", "SpiecEasi", "SPARCC", "cor"),
  cor.method = c("pearson", "kendall", "spearman"),
  proc = c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"),
  sig_by = c("pvalue", "FDR"),
  module.method = c("Fast_greedy", "Walktrap", "Edge_betweenness", "Spinglass"),
  SpiecEasi.method = c("mb", "glasso"),
  sparcc_R = 20,
  node_annotation = NULL,
  top_modules = 15,
  layout = NULL,
  node_add = 7,
  r = 1,
  center = TRUE,
  idx = NULL,
  shrink = 1,
  inner_shrink = 1,
  k_nn = 12,
  push_others_delta = 0,
  layout_module = c("random", "adjacent", "order"),
  group_by = "Modularity",
  node_fill = "Modularity",
  node_fill_values = NULL,
  node_color_values = NULL,
  node_size_range = c(1, 5),
  node_jitter = FALSE,
  node_jitter_sd = 0.01,
  edge_color = "grey70",
  edge_color_values = NULL,
  edge_alpha = 0.25,
  edge_curve = FALSE,
  edge_curvature = 0.12,
  edge_curve_adaptive = TRUE,
  edge_curve_adaptive_range = c(0.7, 1.3),
  edge_curve_adaptive_bins = 7,
  module_outline = "circle",
  module_outline_q = 0.88,
  module_outline_expand = 1.02,
  module_outline_bandwidth = 1,
  module_outline_method = c("spline", "kde", "mascarade"),
  module_outline_width = 1.25,
  module_outline_linetype = 2,
  module_outline_alpha = 0.5,
  link_level = "Module",
  link_curve = FALSE,
  link_curvature = 0.2,
  link_curve_mode = "outward",
  link_curve_adaptive = TRUE,
  link_curve_adaptive_range = c(0.7, 1.3),
  link_curve_adaptive_bins = 7,
  link_color_node = NULL,
  link_color_module = NULL,
  link_width_node = 1,
  link_width_module = 1,
  link_linetype_node = 2,
  link_linetype_module = 1,
  link_alpha_node = 0.25,
  link_alpha_module = 0.5,
  drop_others = FALSE,
  calculate_topology = FALSE,
  comparisons = TRUE,
  comparisons_groups = NULL,
  order = NULL,
  group_layout = "circle",
  scale_groups = TRUE,
  orientation = "up",
  angle = 0,
  anchor_dist = 6,
  layout_anchor_dist = NULL,
  nrow = NULL,
  ncol = NULL,
  sine_period = 4,
  group_label_offset = 0.2,
  group_label_size = 4,
  network_outline = FALSE,
  network_outline_expand = 2,
  network_outline_color = "grey50",
  network_outline_fill = NULL,
  network_outline_fill_alpha = 0.2,
  network_outline_linetype = 1,
  network_outline_width = 0.5,
  seed = 1115,
  ring_n = deprecated(),
  layout.module = deprecated(),
  group.by = deprecated(),
  fill.by = deprecated(),
  fill = deprecated(),
  color = deprecated(),
  pointsize = deprecated(),
  jitter = deprecated(),
  jitter_sd = deprecated(),
  mapping_line = deprecated(),
  linealpha = deprecated(),
  linecolor = deprecated(),
  inner_curve = deprecated(),
  inner_curvature = deprecated(),
  inner_curve_adaptive = deprecated(),
  inner_curve_adaptive_range = deprecated(),
  inner_curve_adaptive_bins = deprecated(),
  add_outer = deprecated(),
  q_outer = deprecated(),
  expand_outer = deprecated(),
  bandwidth_scale = deprecated(),
  outerwidth = deprecated(),
  outerlinetype = deprecated(),
  outeralpha = deprecated(),
  link_linewidth_node = deprecated(),
  link_linewidth_module = deprecated(),
  link_linealpha_node = deprecated(),
  link_linealpha_module = deprecated(),
  dropOthers = deprecated(),
  label_offset = deprecated(),
  label_size = deprecated(),
  add_group_outer = deprecated(),
  add_group_outer_expand = deprecated(),
  add_group_outer_color = deprecated(),
  add_group_outer_fill = deprecated(),
  add_group_outer_fill_alpha = deprecated(),
  add_group_outer_linetype = deprecated(),
  add_group_outer_linewidth = deprecated(),
  module_strength = 0,
  prevent_overlap = FALSE,
  overlap_padding = 0.1,
  overlap_span_mm = NULL,
  iterations = NULL,
  gravity = 1,
  scaling_ratio = 2,
  linlog = FALSE,
  strong_gravity = FALSE,
  node_order = NULL,
  center_module = NULL,
  core_by = NULL,
  layout_reference = NULL
)
```

## Arguments

- mat:

  Numeric matrix. Required when `graph_obj_list` is `NULL`. A numeric
  matrix with variables (e.g. genes, taxa) in rows and samples in
  columns.

- group_info:

  DataFrame. Required when `graph_obj_list` is `NULL`. The group
  information contains: Sample and Group. If Sample or Group contain
  underscores (`_`), they are automatically replaced with hyphens (`-`)
  to avoid parsing issues; `mat` column names, `order`, and
  `comparisons_groups` are updated accordingly.

- graph_obj_list:

  Named list of `tbl_graph` objects. Alternative to `mat` and
  `group_info`. Each element is a graph object (e.g. from
  `build_graph_from_mat` or `build_graph_from_df`). List names define
  group names (e.g. `list(WT = g1, KO = g2)`). When provided, `mat` and
  `group_info` are ignored. Enables custom pre-built networks.

- transfrom.method:

  Character. Data transformation methods applied before correlation
  analysis. Options include: "none" (raw data), "scale" (z-score
  standardization), "center" (mean centering only), "log2" (log2
  transfrom), "log10" (log10 transfrom), "ln" (natural transfrom ),
  "rrarefy" (random rarefaction using
  [`vegan::rrarefy`](https://vegandevs.github.io/vegan/reference/rarefy.html)),
  "rrarefy_relative" (rarefy then convert to relative abundance).

- r.threshold:

  Numeric. Correlation coefficient threshold; edges are kept only if
  \|r\| \>= r.threshold.

- p.threshold:

  Numeric. \#' Significance threshold for correlations; edges are kept
  only if p \< p.threshold.

- method:

  Character. Relationship analysis methods. Options include: "WGCNA",
  "SpiecEasi", "SPARCC" and "cor".

- cor.method:

  Character. Correlation analysis method. Options include "pearson",
  "kendall", and "spearman".

- proc:

  Character. Correlation p-value adjustment methods. Options include:
  "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", and
  "none".

- sig_by:

  Character (default `"pvalue"`). Which column decides whether a
  between-module comparison is kept (\< 0.05): the raw `"pvalue"`
  (default; preserves historical behaviour) or the BH-adjusted `"FDR"`
  column. The `FDR` is Benjamini-Hochberg adjusted *within each
  group-pair's* module-vs-module comparison grid (as computed by
  `compare_modules_by_overlap()`), not pooled globally across all
  group-pairs; use `"FDR"` to damp false positives from the many module
  comparisons made within a pair.

- module.method:

  Character. Network community detection (module identification) method.
  Options include "Fast_greedy", "Walktrap", "Edge_betweenness", and
  "Spinglass".

- SpiecEasi.method:

  Character. Method used in `SpiecEasi` network inference; options
  include "mb" and "glasso".

- sparcc_R:

  Integer. Number of bootstrap/permutation replicates for SparCC
  p-values (when `method = "SPARCC"`). Default 20.

- node_annotation:

  Data frame. Optional node annotation table, containing metadata such
  as taxonomy or functional categories.

- top_modules:

  Integer. Number of top-ranked modules to retain for downstream
  visualization or analysis.

- layout:

  Layout name for each network without a reference. Use `"forceatlas2"`
  for
  [forceatlas2](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
  edge attraction and repulsion, `"gephi"` for concentric rings or
  `"pack"` for packed positions. See
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  for other choices, including `"multipartite_linear"`,
  `"circular_modules_centered"` and `"core_periphery"`.

- node_add:

  Integer (default = 7). Number of nodes to add in each layer of the
  layout.

- r:

  Numeric (default = 1). Radius increment for concentric or layered
  layouts.

- center:

  Logical (default = TRUE). Whether to place a node at the center of the
  layout.

- idx:

  Optional. Index of nodes to be emphasized or centered in the layout

- shrink:

  Non-negative multiplier for within-group spread, default `1`. With
  ForceAtlas2 or positive `module_strength`, `0.9` contracts offsets by
  ten percent after attraction and before jitter. This leaves the
  network anchors unchanged.

- inner_shrink:

  Numeric (default = 1). Intra-module compactness for `"WGCNA"` and
  `"circular_modules_centered"`. See
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  for details. Ignored by other layouts.

- k_nn:

  Numeric (default = 12). Number of nearest neighbors used to build the
  local adjacency graph.

- push_others_delta:

  Numeric (default = 0). Radial offset applied to the "Others" module to
  move it outwards.

- layout_module:

  Character, default `"random"`. Use `"adjacent"` for neighbouring
  positions or `"order"` for ordered blocks and rings. For columns,
  centred modules and radial scores, `"order"` prioritises high-degree
  nodes within each column, disc or radial band, as in
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).
  ForceAtlas2 keeps its computed vertex positions.

- group_by:

  Character (default = "Modularity"). Node column used for visual module
  outlines and optional module attraction. It must be present in every
  network.

- node_fill:

  Character (default = "Modularity"). Node fill: a node column name, or
  a single fixed colour. Numeric columns use a gradient; discrete
  columns use node_fill_values or the default palette.

- node_fill_values:

  Named vector of colors for node/module fill (e.g.
  `c("M1" = "red", "M2" = "blue")`). If `NULL` (default), uses viridis
  discrete fill scale (`scale_fill_viridis_d`); if provided, uses
  `scale_fill_manual(values = node_fill_values)`.

- node_color_values:

  Color setting for node/module border. Supports either a single color
  string (fixed border color) or a named vector (module-to-color
  mapping, similar to `node_fill_values`). If `NULL`, mapped borders use
  viridis discrete color scale (`scale_color_viridis_d`).

- node_size_range:

  Numeric vector of length 2 (default = `c(1, 5)`). The range of point
  size when mapping `Degree` to size. First value is minimum size,
  second is maximum size.

- node_jitter:

  Logical, default `FALSE`. Add random offsets during layout and again
  when placing networks. See the section on layout controls for multiple
  networks.

- node_jitter_sd:

  Non-negative standard deviation of the random offsets in the
  coordinate units of each step, default `0.01`.

- edge_color:

  Character (default = "grey70"). Within-group edge colour: an edge
  column name (mapping; `"corr_direction"` colours positive/negative
  edges red/blue and adds the counts to the group label) or a single
  colour (constant).

- edge_color_values:

  Named colour vector or NULL (default = NULL). Manual palette for a
  categorical `edge_color` mapping.

- edge_alpha:

  Integer (default = 0.25). Change line alpha.

- edge_curve:

  Logical (default = FALSE). Whether to draw within-group edges as
  curves.

- edge_curvature:

  Numeric (default = 0.12). Curvature for within-group edges when
  `edge_curve = TRUE`.

- edge_curve_adaptive:

  Logical (default = TRUE). Whether to adapt within-group edge curvature
  by edge length when `edge_curve = TRUE`.

- edge_curve_adaptive_range:

  Numeric vector of length 2 (default = c(0.7, 1.3)). Multipliers
  applied to `edge_curvature` for shortest and longest within-group
  edges.

- edge_curve_adaptive_bins:

  Integer (default = 7). Number of bins used to approximate per-edge
  adaptive curvature for within-group edges.

- module_outline:

  Logical or Character (default = "circle"). Add outer boundaries for
  matched modules. Supported values: `"circle"` (use
  [`ggforce::geom_mark_circle`](https://ggforce.data-imaginist.com/reference/geom_mark_circle.html)),
  `"manual"` (use smoothed polygon boundary like `ggNetView`), and
  `"none"` (disable). Logical `TRUE`/`FALSE` are accepted and mapped to
  `"circle"`/`"none"`.

- module_outline_q:

  Numeric (default = 0.88). Coverage of the outer boundary when
  `module_outline = "manual"`: the per-angle radius quantile for
  `"spline"`, or the HDR coverage for `"kde"`. Ignored by `"mascarade"`.

- module_outline_expand:

  Numeric (default = 1.02). Multiplicative scaling applied to each
  polygon from its own centroid when `module_outline = "manual"`.

- module_outline_bandwidth:

  Numeric (default = 1.0). (`module_outline_method = "kde"` only.)
  Multiplier on the robust normal-reference 2D KDE bandwidth used to
  build the outer boundary when `module_outline = "manual"`.

- module_outline_method:

  Character (default = "spline"). When `module_outline = "manual"`,
  `"spline"` draws rounded boundaries using smoothed polar quantiles.
  Choose `"kde"` for 2D KDE with HDR contours or `"mascarade"` to
  compute boundaries jointly using
  [`mascarade::generateMask()`](https://alserglab.github.io/mascarade/reference/generateMask.html).
  See
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

- module_outline_width:

  Numeric (default = 1.25). Line width for module outer boundaries.

- module_outline_linetype:

  Integer or character (default = 2). Linetype for module outer
  boundaries (e.g. 1 = solid, 2 = dashed).

- module_outline_alpha:

  Numeric (default = 0.5). Alpha for module outer boundaries.

- link_level:

  Character (default = "Module"). Cross-group link granularity. One of
  `"None"`, `"Module"`, `"Node"`, `"NodeinModule"`, `"Module&Node"`, or
  `"Module&Node2"`. `"None"` draws no cross-group links. `"Module"`
  links significant module matches (module centroids). `"Node"` links
  shared node names across groups. `"NodeinModule"` links both module
  centroids and nodes within significantly overlapping modules (module
  links show which modules overlap; node links show shared nodes).
  `"Module&Node"` draws both module-level links and node-level links.
  `"Module&Node2"` same as `"Module&Node"` but adds outer boundaries for
  all modules (not only matched ones).

- link_curve:

  Logical (default = FALSE). Whether to draw cross-group links as curves
  (`geom_curve`) instead of straight segments.

- link_curvature:

  Numeric (default = 0.2). Curvature used when `link_curve = TRUE`.

- link_curve_mode:

  Character (default = "outward"). Curve direction strategy used when
  `link_curve = TRUE`. `"outward"` bends links away from the global
  center. `"inward"` bends links toward the global center. `"cross"`
  follows a cross-axis rule: left links bend left, right links bend
  right, upper links bend up, and lower links bend down.

- link_curve_adaptive:

  Logical (default = TRUE). Whether to adapt link curvature by link
  length when `link_curve = TRUE`. Longer links get larger curvature and
  shorter links get smaller curvature.

- link_curve_adaptive_range:

  Numeric vector of length 2 (default = c(0.7, 1.3)). Multipliers
  applied to `link_curvature` for shortest and longest links. The first
  value is the minimum multiplier; the second is the maximum multiplier.

- link_curve_adaptive_bins:

  Integer (default = 7). Number of bins used to approximate per-link
  adaptive curvature.

- link_color_node:

  Character or NULL (default = NULL). Colors for node-to-node
  cross-group links. `NULL` = use default palette. A single value, named
  vector (e.g. `c("WT|KO" = "red")`), or unnamed vector (by pair index).

- link_color_module:

  Character or NULL (default = NULL). Colors for module-to-module
  cross-group links. Same rules as `link_color_node`.

- link_width_node:

  Numeric (default = 1). Line width for node-to-node cross-group links.
  Single value or vector (by pair index/named).

- link_width_module:

  Numeric (default = 1). Line width for module-to-module cross-group
  links. Single value or vector.

- link_linetype_node:

  Integer or character (default = 2). Linetype for node-to-node
  cross-group links (e.g. 2 = dashed, 1 = solid). Single value or
  vector.

- link_linetype_module:

  Integer or character (default = 1). Linetype for module-to-module
  cross-group links. Single value or vector.

- link_alpha_node:

  Numeric (default = 0.25). Alpha (transparency) for node-to-node
  cross-group links. Single value or vector.

- link_alpha_module:

  Numeric (default = 0.5). Alpha (transparency) for module-to-module
  cross-group links. Single value or vector.

- drop_others:

  Logical (default = FALSE). If TRUE, remove nodes in the `"Others"`
  module from each group's `graph_obj` before layout and plotting. The
  three grouped layouts use `group_by` for this decision and require at
  least one visible node per network. This is a display-only switch: the
  module-overlap comparison always runs on the complete network
  (including `"Others"` nodes), so the set of cross-group module links
  is identical for `drop_others = TRUE` and `FALSE`; only the plotted
  nodes differ. Note that `"Others"` is a display bucket for every
  module ranked below `top_modules`, not a community, and never takes
  part in module links.

- calculate_topology:

  Logical (default = FALSE). Whether to compute topology for each group
  using
  [`get_network_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology_parallel.md)
  and
  [`get_sample_subgraph_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph_topology_parallel.md).

- comparisons:

  Logical (default = TRUE). Whether to perform cross-group comparisons
  and draw links. If `FALSE`, no module overlap or node comparison is
  done, and no cross-group links are drawn.

- comparisons_groups:

  List or NULL (default = NULL). When `comparisons = TRUE`, constrains
  which group pairs are compared. Each element must be a length-2
  character vector, e.g. `list(c("WT", "OE"), c("WT", "KO"))`. Group
  names must exist in `group_info$Group` or `names(graph_obj_list)`. If
  `NULL`, all pairwise group comparisons are performed.

- order:

  Character vector or NULL (default = NULL). Order of groups for layout
  positions. Groups are placed evenly on a circle: 1st = top, 2nd = next
  clockwise, etc. (e.g. 3 groups = triangle, 4 = square). Must contain
  all unique groups from `group_info$Group` or `names(graph_obj_list)`
  exactly once. If `NULL`, uses `unique(group_info$Group)` or
  `names(graph_obj_list)` order (first occurrence).

- group_layout:

  Character (default = "circle"). Arrangement of groups in the
  multi-group plot. `"circle"`: groups placed evenly on a circle
  (default). `"row"`: groups in a grid, filled row-by-row; uses `nrow`
  and `ncol`. `"column"`: groups in a grid, filled column-by-column;
  uses `nrow` and `ncol`. `"square"`: 4 groups at corners of a square
  (top-left, top-right, bottom-right, bottom-left). `"diamond"`: 4
  groups at top, right, bottom, left (like a rotated square).
  `"triangle"`: 3 groups at vertices of an upright triangle (point up).
  `"triangle_down"`: 3 groups at vertices of an inverted triangle (point
  down). `"snake"`: groups in a grid with snake-like ordering; first row
  left-to-right, second row right-to-left, third row left-to-right, etc.
  Uses `nrow` and `ncol`. `"snake_vertical"`: groups along a smooth sine
  curve; uses `sine_period`. `"snake_vertical_sin"`: same as
  `"snake_vertical"`. `"snake_vertical_cos"`: groups along a smooth
  cosine curve; uses `sine_period`. `"snake_vertical_neg_sin"`: smooth
  `-sin` curve. `"snake_vertical_neg_cos"`: smooth `-cos` curve.
  `"sin"`: vertex-only; group 1 at center; groups 2+ alternate peaks and
  troughs. `"cos"`: vertex-only; group 1 at peak; groups 2+ alternate
  peak and trough. `"-sin"`: vertex-only; group 1 at center; groups 2+
  alternate down, up. `"-cos"`: vertex-only; group 1 at trough; groups
  2+ alternate trough and peak. `"center_pairs"`: group 1 at center
  (y=0); remaining groups form pairs on peak (y=1) and trough (y=-1),
  with one `anchor_dist` gap between center and first pair. Pairs
  alternate right/left of center. If a pair has only one group, it goes
  on top (peak). Empty pair slots keep their positions.

- scale_groups:

  Logical (default = TRUE). Whether to normalize each group to a
  comparable coordinate scale before placing groups on anchors for
  cross-group visual comparison.

- orientation:

  Character string. Custom orientation; one of
  "up","down","left","right".

- angle:

  Integer (default = 0). Change orientation angle.

- anchor_dist:

  Numeric (default = 6). Distance between groups when placing each group
  network on the outer circle in `ggNetView_multi_link`.

- layout_anchor_dist:

  Numeric (default = NULL). Anchor distance passed to the single-group
  layout function (module spacing within each group). With ForceAtlas2
  and `scale_groups = TRUE`, this positive value sets half the initial
  span before group normalization. If `NULL`, it falls back to
  `anchor_dist`.

- nrow:

  Integer (default = NULL). Number of rows. Used by: (1)
  `group_layout = "row"`, `"column"`, or `"snake"` for group grid; (2)
  layout functions like `"consensus_module_equal_gephi"` for module
  grid.

- ncol:

  Integer (default = NULL). Number of columns. Used by: (1)
  `group_layout = "row"`, `"column"`, or `"snake"` for group grid; (2)
  layout functions like `"consensus_module_equal_gephi"` for module
  grid.

- sine_period:

  Numeric (default = 4). Groups per wavelength for `snake_vertical*`;
  ignored for `sin`, `cos`, `-sin`, `-cos`.

- group_label_offset:

  Numeric (default = 0.2). Vertical offset of group labels above each
  group's layout (added to max y).

- group_label_size:

  Numeric (default = 4). Font size for group labels (Group, Node, Edge,
  etc.).

- network_outline:

  Logical (default = FALSE). Whether to add a circle boundary around
  each group (mimics
  [`ggforce::geom_mark_circle`](https://ggforce.data-imaginist.com/reference/geom_mark_circle.html)).

- network_outline_expand:

  Numeric (default = 2). Expansion in mm for the group circle to account
  for point size; passed to `geom_mark_circle(expand = ...)`.

- network_outline_color:

  Character (default = "grey50"). Color of the group outer circle
  border. A single value applies to all groups; a named vector maps
  group names to colors (e.g. `c("WT" = "blue", "KO" = "red")`); an
  unnamed vector is used by index (recycled if needed).

- network_outline_fill:

  Character or NULL (default = NULL). Fill color of the group outer
  circle. `NULL` = no fill (transparent). A single value, named vector,
  or unnamed vector works like `network_outline_color`.

- network_outline_fill_alpha:

  Numeric (default = 0.2). Alpha (transparency) of the group outer
  circle fill; 0 = fully transparent, 1 = opaque.

- network_outline_linetype:

  Integer or character (default = 1). Linetype of the group outer circle
  (e.g. 1 = solid, 2 = dashed).

- network_outline_width:

  Numeric (default = 0.5). Line width of the group outer circle.

- seed:

  Integer (default = 1115). Random seed for reproducibility.

- ring_n, layout.module, group.by, fill.by, fill, color, pointsize,
  jitter, jitter_sd, mapping_line, linealpha, linecolor, inner_curve,
  inner_curvature, inner_curve_adaptive, inner_curve_adaptive_range,
  inner_curve_adaptive_bins, add_outer, q_outer, expand_outer,
  bandwidth_scale, outerwidth, outerlinetype, outeralpha,
  link_linewidth_node, link_linewidth_module, link_linealpha_node,
  link_linealpha_module, dropOthers, label_offset, label_size,
  add_group_outer, add_group_outer_expand, add_group_outer_color,
  add_group_outer_fill, add_group_outer_fill_alpha,
  add_group_outer_linetype, add_group_outer_linewidth:

  **\[deprecated\]** Pre-0.2.0 argument names, kept for backward
  compatibility. They emit a deprecation warning and are forwarded to
  the new argument (same renaming scheme as
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md);
  in addition `inner_curve*` -\> `edge_curve*`, `link_linewidth_*` -\>
  `link_width_*`, `link_linealpha_*` -\> `link_alpha_*`,
  `label_offset`/`label_size` -\> `group_label_offset`/
  `group_label_size`).

- module_strength:

  Non-negative number, default `0` (off). Try `0.5` to bring members of
  each `group_by` category together within a network. Missing labels and
  `"Others"` receive no group pull. ForceAtlas2 applies attraction
  during the simulation. Other layouts adjust positions after assignment
  as in
  [`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

- prevent_overlap:

  Logical, default `FALSE`. Estimate circular diameters from the plotted
  node sizes and strokes, then separate colliding nodes within each
  network at draw time. Labels, links and collisions between networks
  are excluded.

- overlap_padding:

  Non-negative extra gap between point boundaries in millimetres,
  default `0.1`. With `prevent_overlap = TRUE`, set this to `0` to allow
  points to touch.

- overlap_span_mm:

  Leave at `NULL` (default) to adapt to window redraws and
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
  sizes. A positive number fixes the estimated longer axis of one
  network in millimetres. This selects the original calculation before
  network placement, so subsequent scaling or jitter can change the gap.

- iterations:

  Positive integer iteration limit. The default `NULL` uses 1000 steps
  for `"forceatlas2"` and preserves each other engine's default.
  Supported by `"forceatlas2"`, `"fr"`, `"fr1"`, `"fr2"`, `"kk"`,
  `"stress"` and the local Fruchterman-Reingold runs in `"WGCNA"` and
  `"circular_modules_centered"`. Leave `NULL` for other layouts.

- gravity:

  Non-negative number, default `1`. Controls the ForceAtlas2 pull
  towards the origin. Use `0` to disable gravity.

- scaling_ratio:

  Positive number, default `2`. Larger values increase ForceAtlas2
  repulsion between nodes. Final plot size is set separately.

- linlog:

  Logical, default `FALSE`. Use `TRUE` for logarithmic ForceAtlas2 edge
  attraction, reducing the pull of long edges compared with the default
  linear model.

- strong_gravity:

  Logical, default `FALSE`. With `TRUE`, ForceAtlas2 gravity grows with
  distance from the origin. Try `gravity = 0.025` in this mode. Only
  `"forceatlas2"` accepts non-default values of `gravity`,
  `scaling_ratio`, `linlog` and `strong_gravity`.

- node_order:

  Optional node column for `"multipartite_linear"`. Values increase from
  top to bottom. Ties follow vertex order. An explicit column takes
  precedence over `layout_module = "order"`.

- center_module:

  Group name for `"circular_modules_centered"`. Numeric IDs are matched
  as names. The default `NULL` selects the largest group excluding
  `"Others"` when possible. Ties follow group order.

- core_by:

  Numeric node column for `"core_periphery"`. The default `NULL` uses
  `"Degree"`. Use `"Strength"` or another finite numeric column such as
  a centrality score or a keyword frequency.

- layout_reference:

  Optional coordinates shared by all groups, supplied as a
  `ggNetView(..., return_layout = TRUE)` result, its `layout_data` or a
  data frame with unique `name` IDs and numeric `x` and `y`. Omit
  `layout` in this case. Each group retains its own nodes and edges. The
  same scaling and centring are applied before moving networks to their
  group anchors. With `scale_groups = FALSE` only the anchor translation
  is applied. Use a named `node_fill_values` palette for consistent
  classes.

## Value

A list containing plot, module-overlap info, link info, group graphs,
and optional topology results. With automatic separation the coordinates
in `link_info` describe the layout before device-specific adjustments.

## Layout controls for multiple networks

`layout` places nodes within each network. `group_layout` positions the
networks relative to one another. Each network uses the same settings
for module attraction, shrink, jitter and node separation. These
settings change the drawing only. Module overlap statistics and
cross-network module links still use the original `Modularity` field.

With `prevent_overlap = TRUE`, each network uses its own share of the
final panel after placement and jitter. Network edges and links follow
the adjusted coordinates. Increase `anchor_dist` if separate networks
overlap, or enlarge the plot if individual networks have too little
space.

## See also

[`ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md),
[forceatlas2](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md).

## Examples

``` r
ig <- igraph::make_graph("Zachary")
igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
g1 <- build_graph_from_igraph(ig)
#> The max module in network is 3 we use the 3  modules for next analysis
g2 <- build_graph_from_igraph(igraph::delete_edges(ig, 1:3))
#> The max module in network is 3 we use the 3  modules for next analysis
out <- ggNetView_multi_link(
  graph_obj_list = list(A = g1, B = g2), layout = "forceatlas2",
  iterations = 300, module_strength = 0.5, shrink = 0.9,
  node_size_range = c(1, 3), node_jitter = FALSE,
  prevent_overlap = TRUE, overlap_padding = 0.1,
  comparisons = FALSE, anchor_dist = 1.5
)
#> Scale for size is already present.
#> Adding another scale for size, which will replace the existing scale.
out$p


if (FALSE) { # \dontrun{
# Provide either `mat` + `group_info` or a pre-built `graph_obj_list`.
p <- ggNetView_multi_link(
  mat        = mat,
  group_info = group_info,
  method     = "cor"
)
} # }
```
