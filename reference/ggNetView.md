# Visualize a network with custom layouts

`ggNetView()` renders a `tbl_graph` produced by one of the
`build_graph_from_*()` builders with a deterministic, module-aware
layout.

Since ggNetView 0.2.0 the plotting arguments follow a tidyverse-style
`element_property` naming scheme: `node_*` for nodes, `edge_*` for
edges, `module_label_*` for module text labels, `module_outline_*` for
the per-module boundary and `network_outline_*` for the whole-network
circle. Every old argument name is still accepted with a deprecation
warning (see *Deprecated arguments* below).

## Usage

``` r
ggNetView(
  graph_obj,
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
  node_color = NULL,
  node_shape = 21,
  node_size = "Degree",
  node_size_range = c(1, 10),
  node_alpha = 1,
  node_stroke = 0.3,
  node_fill_values = NULL,
  node_color_values = NULL,
  node_jitter = FALSE,
  node_jitter_sd = 0.1,
  node_label = NULL,
  node_label_size = 5,
  show_edges = TRUE,
  edge_color = "grey70",
  edge_color_values = NULL,
  edge_width = 0.5,
  edge_width_range = c(0.2, 1.5),
  edge_linetype = 1,
  edge_alpha = 0.25,
  edge_curve = FALSE,
  edge_curvature = 0.25,
  module_label = FALSE,
  module_label_size = 10,
  module_label_segment_width = 1,
  module_label_segment_alpha = 1,
  module_label_layout = c("two_column", "two_column_follow", "label_circle", "above"),
  module_label_wrap = NULL,
  module_label_pad = 0.25,
  module_outline = FALSE,
  module_outline_method = c("spline", "kde", "mascarade"),
  module_outline_q = 0.88,
  module_outline_expand = 1.02,
  module_outline_bandwidth = 2,
  module_outline_width = 1,
  module_outline_linetype = 1,
  module_outline_alpha = 0.5,
  network_outline = FALSE,
  network_outline_expand = 2,
  network_outline_color = "grey50",
  network_outline_fill = NULL,
  network_outline_fill_alpha = 0.2,
  network_outline_linetype = 1,
  network_outline_width = 0.5,
  hide_others = FALSE,
  drop_others = FALSE,
  orientation = "up",
  angle = 0,
  scale = TRUE,
  anchor_dist = 6,
  nrow = NULL,
  ncol = NULL,
  seed = 1115,
  scale_radius = NULL,
  return_layout = FALSE,
  fill.by = deprecated(),
  color.by = deprecated(),
  shape = deprecated(),
  pointsize = deprecated(),
  pointalpha = deprecated(),
  pointstroke = deprecated(),
  fill = deprecated(),
  color = deprecated(),
  jitter = deprecated(),
  jitter_sd = deprecated(),
  pointlabel = deprecated(),
  pointlabelsize = deprecated(),
  nodelabsize = deprecated(),
  ring_n = deprecated(),
  plot_line = deprecated(),
  linecolor = deprecated(),
  mapping_line = deprecated(),
  linealpha = deprecated(),
  curve = deprecated(),
  curvature = deprecated(),
  label = deprecated(),
  labelsize = deprecated(),
  labelsegmentsize = deprecated(),
  labelsegmentalpha = deprecated(),
  label_layout = deprecated(),
  label_wrap_width = deprecated(),
  label_outer_pad = deprecated(),
  add_outer = deprecated(),
  q_outer = deprecated(),
  expand_outer = deprecated(),
  bandwidth_scale = deprecated(),
  outerwidth = deprecated(),
  outerlinetype = deprecated(),
  outeralpha = deprecated(),
  add_group_outer = deprecated(),
  add_group_outer_expand = deprecated(),
  add_group_outer_color = deprecated(),
  add_group_outer_fill = deprecated(),
  add_group_outer_fill_alpha = deprecated(),
  add_group_outer_linetype = deprecated(),
  add_group_outer_linewidth = deprecated(),
  layout.module = deprecated(),
  group.by = deprecated(),
  remove = deprecated(),
  dropOthers = deprecated(),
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
  node_label_size_range = c(2.5, 6),
  node_label_family = "",
  node_label_check_overlap = FALSE,
  layout_reference = NULL
)
```

## Arguments

- graph_obj:

  A `tbl_graph` from
  [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md)
  or any other `build_graph_from_*()` builder. For a dendrogram, you can
  also create a directed tree from a parent–child table with
  [`tidygraph::as_tbl_graph()`](https://tidygraph.data-imaginist.com/reference/tbl_graph.html).

- layout:

  Layout name when no reference is supplied. Use `"forceatlas2"` for the
  [ForceAtlas2](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
  simulation, `"gephi"` for concentric rings or `"pack"` for a packed
  disc of equal-sized positions. Use `"multipartite_linear"` for
  columns, `"circular_modules_centered"` for a central group and
  `"core_periphery"` for score ranks. For `"dendrogram"`, supply a
  directed tree with edges pointing from parents to children. To show
  module membership, create a separate tree from
  [`get_graph_nodes()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_nodes.md)
  with one root, a branch for each module and one leaf per member. The
  original association edges stay in the source network. See also
  [`build_graph_from_enrichGO()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_enrichGO.md).
  Other choices include `"fr"`, `"kk"`, `"stress"`, `"circle"`,
  `"square"`, `"square2"`, `"petal"`, `"petal2"`, `"heart_centered"`,
  `"diamond"`, `"star"`, `"star_concentric"`, `"rectangle"`,
  `"rightiso_layers"`, `"WGCNA"`, `"circlepack"`,
  `"bipartite_gephi_layout"`, `"tripartite_gephi_layout"`,
  `"circular_modules_*"`. An unknown name errors with the full list of
  available layouts.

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

  Optional. Index of nodes to be emphasized or centered in the layout.

- shrink:

  Non-negative multiplier for within-group spread. The default `1` keeps
  it unchanged. Use `0.9` for a ten percent contraction or a value above
  `1` to expand. With ForceAtlas2 or positive `module_strength` this
  scales the offsets after attraction. Otherwise the existing layout's
  module placement rules apply.

- inner_shrink:

  Numeric (default = 1). Compactness of the discs in `"WGCNA"` and
  `"circular_modules_centered"`. Controls how tightly nodes fill each
  module's allocated disc during the WGCNA bubble-pack layout: at `1`
  (default) nodes spread to fill 95 percent of the disc (original
  behaviour); smaller values (e.g. `0.65`) contract the FR/uniform fill
  toward each module centre, exposing hub/periphery structure and
  producing visible inter-module whitespace. Module disc centres and
  radii are invariant under `inner_shrink`; this parameter only affects
  the point cloud inside each module. The same control adjusts the local
  clouds of `"circular_modules_centered"`.

- k_nn:

  Numeric (default = 12). Number of nearest neighbors used to build the
  local adjacency graph for `layout_module = "adjacent"` / `"order"`.

- push_others_delta:

  Numeric (default = 0). Radial offset applied to the "Others" module to
  push it slightly outward from the rest of the network.

- layout_module:

  Character (default = `"random"`). How modules are arranged relative to
  each other:

  - `"random"`: modules are distributed more randomly and independently.

  - `"adjacent"`: modules are positioned close to each other, minimizing
    inter-module gaps.

  - `"order"`: modules are distributed by order; required by the
    geometric multipartite and `multirings` layouts.

  The three grouped layouts already place group members together.
  `"random"` and `"adjacent"` keep those positions. `"order"` places
  higher-degree nodes first within a group, from top to bottom in a
  column, from the centre outwards in a disc, or by angle within a
  radial band. `"forceatlas2"` and `"circlepack"` skip this step.

- group_by:

  Character (default = `"Modularity"`). Node column used to group nodes
  into modules (drives module labels and top-N node labels and optional
  module attraction). `"pie"` switches to the scatterpie rendering path,
  using numeric or logical node annotation columns as composition
  components and the existing ggraph layout backend. GO dendrograms and
  pie-builder outputs do not require modularity or degree columns.

- node_fill:

  Character (default = `"Modularity"`). Node fill: a node column name
  (mapping) or a single colour (constant). Categorical columns use
  [`scale_fill_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/scale_fill_ggnetview.md)
  (or `node_fill_values`); numeric columns use a blue-red gradient. For
  shapes without a fill slot (0-20) the mapping is applied to the point
  colour instead.

- node_color:

  Character or NULL (default = NULL). Node border colour: a node column
  name (mapping) or a single colour (constant). Numeric columns use
  [`scale_color_gradient()`](https://ggplot2.tidyverse.org/reference/scale_gradient.html),
  otherwise
  [`scale_color_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/scale_color_ggnetview.md)
  / `node_color_values`.

- node_shape:

  Integer or character (default = 21). ggplot2 point shape (constant) or
  a node column name (mapping; shapes 21-25 are cycled).

- node_size:

  Character or numeric (default = `"Degree"`). Node size: a numeric node
  column name (mapping, scaled to `node_size_range`) or a single number
  (constant size).

- node_size_range:

  Numeric length-2 (default = `c(1, 10)`). Size range used when
  `node_size` is a mapping.

- node_alpha:

  Numeric (default = 1). Node alpha.

- node_stroke:

  Numeric (default = 0.3). Node border width.

- node_fill_values:

  Named colour vector or NULL (default = NULL). Manual palette for a
  categorical `node_fill` mapping, e.g. `c("1" = "red", "2" = "blue")`.
  `NULL` uses
  [`scale_fill_ggnetview()`](https://jiawang1209.github.io/ggNetView/reference/scale_fill_ggnetview.md).
  When `node_fill` is a module field this palette is also used for
  module labels and module outlines.

- node_color_values:

  Named colour vector or NULL (default = NULL). Manual palette for a
  categorical `node_color` mapping.

- node_jitter:

  Logical, default `FALSE`. Add independent normal offsets to the two
  coordinates before optional overlap prevention.

- node_jitter_sd:

  Non-negative standard deviation of these offsets in layout units,
  default `0.1`. Only used when `node_jitter = TRUE`.

- node_label:

  Character or NULL (default = NULL). Text labels for the top-degree
  nodes within each module: `"topN"` (e.g. `"top1"`, `"top7"`) or
  `"ALL"`.

- node_label_size:

  Fixed text size in mm (default 5) or the name of a numeric node column
  to scale over the full visible network.

- show_edges:

  Logical (default = TRUE). Whether to draw edges.

- edge_color:

  Character (default = `"grey70"`). Edge colour: an edge column name
  (mapping) or a single colour (constant). `"corr_direction"` (added by
  the correlation builders) colours positive edges red and negative
  edges blue and adds the positive/negative counts to the title. Numeric
  columns use a blue-red gradient.

- edge_color_values:

  Named colour vector or NULL (default = NULL). Manual palette for a
  categorical `edge_color` mapping.

- edge_width:

  Character or numeric (default = 0.5). Edge line width: an edge column
  name (mapping, e.g. `"weight"`, scaled to `edge_width_range`) or a
  single number (constant).

- edge_width_range:

  Numeric length-2 (default = `c(0.2, 1.5)`). Line-width range used when
  `edge_width` is a mapping.

- edge_linetype:

  Character, integer or NULL (default = 1). Edge linetype: an edge
  column name (mapping) or a single linetype (constant).

- edge_alpha:

  Numeric (default = 0.25). Edge alpha.

- edge_curve:

  Logical (default = FALSE). Draw curved edges.

- edge_curvature:

  Numeric (default = 0.25). Curvature of curved edges.

- module_label:

  Logical or character (default = FALSE). Controls module text labels
  and the module legend prefix. `FALSE`: no module text labels, legend
  prefix `"Modularity"`. `TRUE`: draw labels, legend prefix
  `"Modularity"`. A string: draw labels and use that string as prefix
  for module text and legend labels.

- module_label_size:

  Module label size in millimetres. When omitted, boxed titles
  (`module_label_layout = "above"`) use 4 and all other placements use
  10.

- module_label_segment_width:

  Numeric (default = 1). Width of the module label leader segment.

- module_label_segment_alpha:

  Numeric (default = 1). Alpha of the module label leader segment.

- module_label_layout:

  Character (default = `"two_column"`). Strategy used to place module
  text labels when `module_label` is not `FALSE`. One of:

  - `"above"` draws a boxed title above each group except `"Others"`.
    Use `module_label = TRUE` or a prefix to show titles.
    `network_outline` independently controls the whole-network circle.
    `module_label_pad` controls the gap as a fraction of the group
    height, with a minimum reference height of one eighth of the network
    span.

  - `"two_column"` (default): modules whose centroid `x` is left of the
    network median go to a fixed left column, the rest to a fixed right
    column, with labels evenly distributed along `y`. Best for very
    crowded networks or layouts that read left-to-right (bipartite,
    grid).

  - `"two_column_follow"`: 360-degree ring layout with two-segment
    "L-shape" leaders. Modules are sorted by their actual angle from the
    network centroid and assigned angularly equispaced target angles
    around the full circle, so labels are evenly distributed around the
    network while preserving the angular neighbour order. Each label is
    projected onto an outer ellipse whose semi-axes are
    `(1 + module_label_pad)` times the network's half-width /
    half-height. The first leader leg runs from the module centroid to
    an elbow on the network boundary; the second leg is drawn by
    `ggrepel` from the label back to that elbow.

  - `"label_circle"`: like `"two_column_follow"` but every label sits at
    its module's true angle on the outer ellipse and `ggrepel` draws an
    L-shaped leader (`segment.square = TRUE`).

- module_label_wrap:

  Integer or NULL (default = NULL). If a positive integer, module text
  labels are wrapped to roughly that many characters per line via
  [`stringr::str_wrap()`](https://stringr.tidyverse.org/reference/str_wrap.html).

- module_label_pad:

  Numeric (default = 0.25). Fractional outward push of the label
  anchors: a multiple of the network's `x`-range (`"two_column"`) or the
  fractional enlargement of the outer label-anchor ellipse
  (`"two_column_follow"`, `"label_circle"`). Try `0.20` for a tight
  layout, `0.40` for more breathing room, `0.55+` when modules sit
  inside a thick `network_outline` ring or labels are long.

- module_outline:

  Logical (default = FALSE). Draw a smooth outer boundary around each
  module; the shape is chosen by `module_outline_method`.

- module_outline_method:

  Character (default = `"spline"`). In `"multipartite_linear"` the
  methods operate along the column axis with a small transverse width.
  The spline uses the quantiles of each half of the column. KDE keeps a
  positive bandwidth across the column. Mascarade fits all columns
  jointly after giving each column finite width. In the two radial
  layouts, small or collinear groups use a buffered hull, including a
  disc for a singleton. Other layouts retain their usual minimum group
  size.

  - `"spline"` draws a polar-quantile outline using
    [`smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html).
    Nodes are binned by angle around the module centroid, the
    `module_outline_q` quantile of their radius is taken per bin, and
    the radii are joined by a smooth closed curve. Gives one rounded
    blob per module (the behaviour of ggNetView \<= 0.2.0).

  - `"kde"` uses 2D kernel density estimation followed by a
    Highest-Density-Region (HDR) contour. It encloses the densest
    portion of each module; a module whose points fall into two
    well-separated clouds may produce two disconnected polygons, and
    modules with fewer than 10 nodes use a convex hull.

  - `"mascarade"` uses
    [`mascarade::generateMask()`](https://alserglab.github.io/mascarade/reference/generateMask.html)
    to compute module boundaries jointly. A module can have several
    separate regions and holes. If no contour is found for a module, a
    convex hull is used when possible. This setting does not affect
    `network_outline`.

- module_outline_q:

  Numeric (default = 0.88). Coverage of the module outline. For
  `"spline"`, the per-angle radius quantile; for `"kde"`, the HDR
  coverage (the contour is drawn at the density level whose iso-density
  region contains a fraction `module_outline_q` of the module's
  probability mass). Higher values are more inclusive in both cases.
  Ignored by `"mascarade"`.

- module_outline_expand:

  Numeric (default = 1.02). Multiplicative scaling applied to each
  outline polygon from its own centroid (\> 1 expands, \< 1 shrinks).
  Set to 1 to keep the original boundaries from
  [`mascarade::generateMask()`](https://alserglab.github.io/mascarade/reference/generateMask.html).
  Larger values can cause neighbouring polygons to overlap.

- module_outline_bandwidth:

  Numeric (default = 2). (`module_outline_method = "kde"` only.)
  Multiplier on the robust normal-reference 2D KDE bandwidth used to
  build the module outline (\> 1 smoother/wider, \< 1 tighter).

- module_outline_width:

  Numeric (default = 1). Module outline line width.

- module_outline_linetype:

  Integer or character (default = 1). Module outline linetype.

- module_outline_alpha:

  Numeric (default = 0.5). Module outline alpha.

- network_outline:

  Logical (default = FALSE). Draw a circle around the entire network
  (via
  [`ggforce::geom_mark_circle()`](https://ggforce.data-imaginist.com/reference/geom_mark_circle.html)).

- network_outline_expand:

  Numeric (default = 2). Expansion in mm of the network circle; passed
  to `geom_mark_circle(expand = )`.

- network_outline_color:

  Character (default = `"grey50"`). Border colour of the network circle.

- network_outline_fill:

  Character or NULL (default = NULL). Fill colour of the network circle;
  `NULL` = transparent.

- network_outline_fill_alpha:

  Numeric (default = 0.2). Fill alpha of the network circle.

- network_outline_linetype:

  Integer or character (default = 1). Linetype of the network circle.

- network_outline_width:

  Numeric (default = 0.5). Line width of the network circle.

- hide_others:

  Logical (default = FALSE). Hide the `"Others"` module at the
  visualization stage only (post-layout), so the layout of the remaining
  modules is unchanged.

- drop_others:

  Logical (default = FALSE). Remove `"Others"` nodes from `graph_obj`
  *before* layout, then recompute layout and plot from the reduced
  graph.

- orientation:

  Character string (default = `"up"`). Orientation for directional
  layouts: `"up"`, `"down"`, `"left"`, `"right"`.

- angle:

  Numeric rotation, default `0`. Absolute values up to `2 * pi` are in
  radians, larger ones in degrees. Use
  [`deg()`](https://jiawang1209.github.io/ggNetView/reference/deg.md) to
  specify small angles in degrees.

- scale:

  Logical (default = TRUE). Scale module radii for multipartite layouts.
  For ForceAtlas2, rescale the longer axis to `2 * anchor_dist` before
  rotation and adjustments.

- anchor_dist:

  Numeric (default = 6). Distance between modules in multipartite
  layouts. With ForceAtlas2 and `scale = TRUE`, this must be positive
  and sets half the initial span.

- nrow, ncol:

  Integer (default = NULL). Grid dimensions for
  `layout = "consensus_module_equal_gephi"` /
  `"consensus_module_gephi"`.

- seed:

  Integer (default = 1115). Random seed for reproducibility.

- scale_radius:

  Numeric or NULL (default = NULL). When non-NULL, scale the layout so
  the network fits within this radius. Used by
  [`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
  for coordinate alignment.

- return_layout:

  Logical (default = FALSE). When TRUE, return a list with `$plot`
  (ggplot) and `$layout_data` (`graph_ly_final`, `graph_obj`,
  `ggplot_data`, `module_centroids`) for downstream use (e.g. adding
  heatmaps and links). With automatic separation, `$layout_data`
  contains the coordinates after jitter and before device-specific
  adjustments. These stay unchanged across redraws.
  [`ggnetview_density()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_density.md)
  can also read the last drawn positions and reuse the grouping and node
  label settings. For fixed coordinates that include separation, set
  `prevent_overlap = TRUE` and supply a numeric `overlap_span_mm`. In
  edge plotting data, `from_id`, `from_x`, `from_y`, `to_id`, `to_x` and
  `to_y` are generated endpoint fields. Conflicting supplied edge
  attributes are retained with a unique `_edge` suffix. Other edge
  metadata and supplied node `id` values are preserved.

- fill.by, color.by, shape, pointsize, pointalpha, pointstroke, fill,
  color, jitter, jitter_sd, pointlabel, pointlabelsize, nodelabsize,
  ring_n, plot_line, linecolor, mapping_line, linealpha, curve,
  curvature, label, labelsize, labelsegmentsize, labelsegmentalpha,
  label_layout, label_wrap_width, label_outer_pad, add_outer, q_outer,
  expand_outer, bandwidth_scale, outerwidth, outerlinetype, outeralpha,
  add_group_outer, add_group_outer_expand, add_group_outer_color,
  add_group_outer_fill, add_group_outer_fill_alpha,
  add_group_outer_linetype, add_group_outer_linewidth, layout.module,
  group.by, remove, dropOthers:

  **\[deprecated\]** Old argument names kept for backward compatibility;
  see the *Deprecated arguments* section for the new name of each one.
  Using them emits a deprecation warning and the value is forwarded to
  the new argument.

- module_strength:

  Non-negative number. The default `0` disables extra attraction. Try
  `0.5` for an initial comparison. Larger values favour tighter groups.
  The effect depends on the layout and excludes missing group labels and
  `"Others"`.

  - `"forceatlas2"` pulls nodes towards moving group centres weighted by
    degree plus one. Other force layouts favour smaller changes to the
    original edge vectors while bringing group members together.

  - `"pack"`, `"grid"` and `"gephi"` exchange existing positions only
    when a swap improves grouping. A well grouped layout may stay
    unchanged.

  - Separate discs and blocks contract within each module region.
    `"multirings"` contracts groups along each ring.

  - `"core_periphery"` contracts angles within each group and radial
    band, preserving score radii. `"circular_modules_centered"` keeps
    each module centroid fixed.

  - `"dendrogram"` groups sibling leaves on their arcs. GO trees use
    `type` if the default `Modularity` column is absent. Positive
    attraction or enabled separation also activates leaf shrink and
    jitter on these trees.

- prevent_overlap:

  Logical, default `FALSE`. If `TRUE`, separate nodes after jitter. By
  default each redraw uses the current panel size and estimates circular
  diameters from the plotted point sizes and strokes. This works when
  resizing a graphics window that redraws the plot or saving it at a new
  size with
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).
  Force layouts with positive `module_strength` may first reserve space
  for crowded groups. Edges, labels and outlines follow the nodes but do
  not take part in collision detection. Non-circular symbols can still
  touch. If space runs out, enlarge the panel or reduce point sizes or
  padding.

- overlap_padding:

  Non-negative extra gap between point boundaries in millimetres,
  default `0.1`. With `prevent_overlap = TRUE`, set this to `0` to allow
  points to touch.

- overlap_span_mm:

  Leave at `NULL` (default) for automatic separation in the network's
  Cartesian panel. A positive number requests a fixed layout calculated
  once, using this length in millimetres for the longer network axis.
  For example, `180` reproduces the fixed 18 cm estimate. This option
  never sets the size of the output file.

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

- node_label_size_range:

  Two text sizes in mm for mapped labels.

- node_label_family:

  Font family for node labels and local group titles.

- node_label_check_overlap:

  If `TRUE`, suppress overlapping text at draw time. Mapped labels are
  drawn largest first. Defaults to `FALSE`.

- layout_reference:

  A `ggNetView()` result with `return_layout = TRUE`, its `layout_data`
  or a data frame containing unique `name` IDs and finite numeric `x`
  and `y` coordinates. Omit `layout` when using a reference. Layout
  generation and module placement are skipped. Apply position
  adjustments to the reference before reusing it.

## Value

A ggplot object, or when `return_layout = TRUE`, a list with `$plot` and
`$layout_data`.

## Columns, centred modules and radial scores

These three layouts assign positions directly to vertices. They respect
the levels of a factor supplied in `group_by` (including the module
order set by
[`order_graph()`](https://jiawang1209.github.io/ggNetView/reference/order_graph.md)).
Other columns follow first appearance. Unused levels are dropped and
`"Others"` comes last. Colours and sizes remain independent of the
layout, and original module assignments are retained.

- `"multipartite_linear"` places each group in a vertical column,
  separated by `anchor_dist`. The longest column has step `r`. With
  `scale = TRUE`, shorter columns span the same height. With `FALSE`,
  all columns use step `r`. Singletons sit at mid-height. With
  `prevent_overlap = TRUE`, collision adjustment follows the column axis
  when columns are separated and unjittered. Allow enough panel height
  to fit the largest group.

- `"circular_modules_centered"` places the chosen group in the middle
  and the remaining groups clockwise from the top. Within each group,
  local Fruchterman-Reingold positions or a seeded disc fill use a
  radius of `sqrt(n) * r`, where `n` is the group size. With
  `scale = FALSE` all groups use the largest radius. The outer ring
  expands beyond `anchor_dist` when needed to leave space between discs.

- `"core_periphery"` uses descending score ranks. Let `p` be the
  fractional rank from zero to one. Radius is proportional to
  `sqrt(p * (2 - p))`, giving more space near the centre. Ties share
  their average rank. `center = FALSE` leaves the origin unoccupied.
  Members of each group are adjacent within radial bands. The nominal
  outer radius is `ceiling(sqrt(2 * n / node_add)) * r` for `n` nodes.
  This visual ranking does not estimate a statistical core-periphery
  model.

In these layouts `hide_others` and `drop_others` refer to `group_by`. If
filtering would remove every node, the call stops with a message. `idx`,
`k_nn` and `push_others_delta` belong to the separate module assignment
step and have no effect here. Only the column and centred layouts use
`anchor_dist` and `scale`. Only the radial layout uses `center` and
`node_add`. Use `inner_shrink` or `iterations` for centred modules.
Jitter and overlap prevention can move the final nodes.

For a matching density map, pass the result of `return_layout = TRUE` to
[`ggnetview_density()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_density.md).
With automatic separation draw the network first, or choose a fixed
`overlap_span_mm` for reproducible coordinates.

## Comparing networks at fixed positions

Draw a reference containing every node to be compared with
`return_layout = TRUE`. Pass it to `layout_reference` for each target. A
node present only in the reference leaves empty space. Isolated nodes in
the target are still drawn. If no nodes remain, an empty panel keeps the
same bounds. Missing coordinates, duplicate IDs and blank IDs are
errors. All edges and node attributes come from the target.

A full result shares the original panel bounds, including space for
module labels. A coordinate table uses the range of its x and y columns.
Use the same output dimensions for a side-by-side comparison. If the
reference uses automatic separation, draw its plot first or create the
reference with a numeric `overlap_span_mm`.

A numeric `node_size` column present in both tables uses the reference
limits. Values outside those limits use the nearest size with a warning.
The same size mapping also inherits `node_size_range` unless overridden.
Use a stable group annotation and named `node_fill_values` in every
panel when group colours have a shared meaning. Independently inferred
modules may have unrelated IDs even if their numbers are identical.

## Layout adjustments

For the edge-based layout use
[ForceAtlas2](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md).
To adjust an existing layout, keep its name and enable the controls you
need. The defaults `module_strength = 0`, `prevent_overlap = FALSE` and
`iterations = NULL` preserve the original behaviour of existing layouts.

1.  `module_strength` brings members of the same `group_by` category
    together. ForceAtlas2 applies this pull during simulation. Other
    layouts adjust their initial positions after module assignment.

2.  `shrink` scales the spread within each group. With `"WGCNA"`,
    `inner_shrink` first sets how much of each disc the initial layout
    fills.

3.  `node_jitter` adds random offsets in layout units. Use a fixed
    `seed` for reproducible comparisons.

4.  `prevent_overlap` separates points using their estimated plotted
    sizes. This step can loosen tight clusters or move points off a ring
    or grid.

These controls affect coordinates only. The graph's edges and module
assignments are unchanged. The `group_by = "pie"` renderer does not
support ForceAtlas2, module attraction, iteration limits or node
separation.

## Saving the same network at different sizes

With `prevent_overlap = TRUE` and the default `overlap_span_mm = NULL`,
save the same plot object with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
at each target size. ggNetView measures the space left for the network
after margins, titles and legends. Resizing a window that redraws the
plot also updates the spacing. Scaling an existing image keeps its
original node positions.

Automatic spacing uses a single Cartesian panel per plot. Separate plots
in a
[`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md)
composition each use their own panel. To overlay a custom layer at the
exact returned coordinates, use a numeric `overlap_span_mm` for a fixed
layout.

## Column name or literal value

`node_fill`, `node_color`, `node_shape`, `node_size`, `edge_color`,
`edge_width` and `edge_linetype` accept **either** the name of a column
in the node / edge table of `graph_obj` (an aesthetic *mapping*) **or**
a literal value (a fixed colour, shape code, size, ...). A single string
that matches a column name is treated as a mapping; anything else is
used as a constant.

## Deprecated arguments

**\[deprecated\]** The following arguments were renamed in 0.2.0 and
will be removed in a future release. Old names keep working but emit a
[`lifecycle::deprecate_warn()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html)
message.

|  |  |
|----|----|
| Old | New |
| `fill.by` | `node_fill` |
| `color.by` | `node_color` |
| `shape` | `node_shape` |
| `pointsize` | `node_size_range` |
| `pointalpha` | `node_alpha` |
| `pointstroke` | `node_stroke` |
| `fill` | `node_fill_values` |
| `color` | `node_color_values` + `edge_color_values` |
| `jitter`, `jitter_sd` | `node_jitter`, `node_jitter_sd` |
| `pointlabel`, `pointlabelsize` | `node_label`, `node_label_size` |
| `plot_line` | `show_edges` |
| `linecolor`, `mapping_line` | `edge_color` (`mapping_line = TRUE` is `edge_color = "corr_direction"`) |
| `linealpha` | `edge_alpha` |
| `curve`, `curvature` | `edge_curve`, `edge_curvature` |
| `label`, `labelsize` | `module_label`, `module_label_size` |
| `labelsegmentsize`, `labelsegmentalpha` | `module_label_segment_width`, `module_label_segment_alpha` |
| `label_layout`, `label_wrap_width`, `label_outer_pad` | `module_label_layout`, `module_label_wrap`, `module_label_pad` |
| `add_outer`, `q_outer`, `expand_outer`, `bandwidth_scale` | `module_outline`, `module_outline_q`, `module_outline_expand`, `module_outline_bandwidth` |
| `outerwidth`, `outerlinetype`, `outeralpha` | `module_outline_width`, `module_outline_linetype`, `module_outline_alpha` |
| `add_group_outer*` | `network_outline*` (`..._linewidth` is `network_outline_width`) |
| `layout.module`, `group.by` | `layout_module`, `group_by` |
| `remove`, `dropOthers` | `hide_others`, `drop_others` |
| `ring_n`, `nodelabsize` | removed (they had no effect) |

## See also

[ForceAtlas2](https://jiawang1209.github.io/ggNetView/reference/forceatlas2.md)
for the force model and examples,
[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
for multiple networks.

## Examples

``` r
# Draw a circular tree from a parent-child table.
branches <- data.frame(
  from = c("All", "All", "M1", "M1", "M2", "M2"),
  to = c("M1", "M2", "ASV1", "ASV2", "ASV3", "ASV4")
)
tree <- tidygraph::as_tbl_graph(branches, directed = TRUE)
stopifnot(igraph::is_tree(tree, mode = "out"))
ggNetView(tree, layout = "dendrogram", node_alpha = 0.2) +
  ggplot2::theme(legend.position = "none")


# Apply the four adjustments to an existing geometric layout.
ig <- igraph::make_graph("Zachary")
igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
g <- build_graph_from_igraph(ig)
#> The max module in network is 3 we use the 3  modules for next analysis
ggNetView(g, layout = "pack", layout_module = "adjacent", k_nn = 33,
          module_strength = 0.5, shrink = 0.9,
          node_jitter = TRUE, node_jitter_sd = 0.02, seed = 1115,
          node_size_range = c(1, 5), prevent_overlap = TRUE,
          overlap_padding = 0.1)


# Compare networks at identical coordinates, matching vertices by name.
ref <- ggNetView(g, layout = "pack", return_layout = TRUE)
g2 <- build_graph_from_igraph(igraph::delete_edges(ig, 1:3))
#> The max module in network is 3 we use the 3  modules for next analysis
ggNetView(g2, layout_reference = ref, node_fill = "steelblue")


# Use the same controls with a force-directed layout.
p <- ggNetView(g, layout = "forceatlas2", iterations = 300, seed = 1115,
               module_strength = 0.5, shrink = 0.9,
               node_jitter = TRUE, node_jitter_sd = 0.02,
               node_size_range = c(1, 5), prevent_overlap = TRUE)
p


# Reuse p at two sizes. Only the final spacing depends on the panel.
for (side in c(12, 18)) {
  ggplot2::ggsave(tempfile(fileext = ".pdf"), plot = p,
                  width = side, height = side, units = "cm")
}

# \donttest{
library(ggNetView)
data("otu_rare_relative")
data("tax_tab")

graph_obj <- build_graph_from_mat(
  mat = otu_rare_relative, transfrom.method = "none",
  r.threshold = 0.7, p.threshold = 0.05, method = "WGCNA",
  cor.method = "pearson", proc = "bonferroni",
  module.method = "Fast_greedy", node_annotation = tax_tab,
  top_modules = 15, seed = 1115
)

# tidyverse-style arguments (>= 0.2.0)
ggNetView(graph_obj, layout = "gephi",
          node_fill = "Modularity", node_shape = 21,
          edge_color = "corr_direction", edge_width = "weight",
          module_label = TRUE)


# solid shapes (no fill slot): the fill mapping is applied to colour
ggNetView(graph_obj, layout = "gephi", node_shape = 16, node_fill = "Phylum")

# }
```
