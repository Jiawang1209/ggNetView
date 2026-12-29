#' Visualize a network with custom layouts
#'
#' @description
#' `ggNetView()` renders a `tbl_graph` produced by one of the
#' `build_graph_from_*()` builders with a deterministic, module-aware layout.
#'
#' Since ggNetView 0.2.0 the plotting arguments follow a tidyverse-style
#' `element_property` naming scheme: `node_*` for nodes, `edge_*` for edges,
#' `module_label_*` for module text labels, `module_outline_*` for the per-module
#' boundary and `network_outline_*` for the whole-network circle. Every old
#' argument name is still accepted with a deprecation warning
#' (see *Deprecated arguments* below).
#'
#' @section Columns, centred modules and radial scores:
#' These three layouts assign positions directly to vertices. They respect
#' the levels of a factor supplied in `group_by` (including the module order
#' set by [order_graph()]). Other columns follow first appearance. Unused
#' levels are dropped and `"Others"` comes last. Colours and sizes remain
#' independent of the layout, and original module assignments are retained.
#'
#' * `"multipartite_linear"` places each group in a vertical column, separated
#'   by `anchor_dist`. The longest column has step `r`. With `scale = TRUE`,
#'   shorter columns span the same height. With `FALSE`, all columns use
#'   step `r`. Singletons sit at mid-height. With `prevent_overlap = TRUE`,
#'   collision adjustment follows the column axis when columns are separated
#'   and unjittered. Allow enough panel height to fit the largest group.
#' * `"circular_modules_centered"` places the chosen group in the middle
#'   and the remaining groups clockwise from the top. Within each group,
#'   local Fruchterman-Reingold positions or a seeded disc fill use a
#'   radius of `sqrt(n) * r`, where `n` is the group size. With `scale = FALSE`
#'   all groups use the largest radius. The outer ring expands beyond
#'   `anchor_dist` when needed to leave space between discs.
#' * `"core_periphery"` uses descending score ranks. Let `p` be the
#'   fractional rank from zero to one. Radius is proportional to
#'   `sqrt(p * (2 - p))`, giving more space near the centre. Ties share
#'   their average rank. `center = FALSE` leaves the origin unoccupied.
#'   Members of each group are adjacent within radial bands. The nominal
#'   outer radius is `ceiling(sqrt(2 * n / node_add)) * r` for `n` nodes.
#'   This visual ranking does not estimate a statistical core-periphery model.
#'
#' In these layouts `hide_others` and `drop_others` refer to `group_by`.
#' If filtering would remove every node, the call stops with a message.
#' `idx`, `k_nn` and `push_others_delta` belong to the separate module
#' assignment step and have no effect here. Only the column and centred
#' layouts use `anchor_dist` and `scale`. Only the radial layout uses
#' `center` and `node_add`. Use `inner_shrink` or `iterations` for centred
#' modules. Jitter and overlap prevention can move the final nodes.
#'
#' For a matching density map, pass the result of `return_layout = TRUE`
#' to [ggnetview_density()]. With automatic separation draw the network
#' first, or choose a fixed `overlap_span_mm` for reproducible coordinates.
#'
#' @section Comparing networks at fixed positions:
#' Draw a reference containing every node to be compared with
#' `return_layout = TRUE`. Pass it to `layout_reference` for each target.
#' A node present only in the reference leaves empty space. Isolated nodes
#' in the target are still drawn. If no nodes remain, an empty panel keeps
#' the same bounds. Missing coordinates, duplicate IDs and
#' blank IDs are errors. All edges and node attributes come from the target.
#'
#' A full result shares the original panel bounds, including space for
#' module labels. A coordinate table uses the range of its x and y columns.
#' Use the same output dimensions for a side-by-side comparison. If the
#' reference uses automatic separation, draw its plot first or create the
#' reference with a numeric `overlap_span_mm`.
#'
#' A numeric `node_size` column present in both tables uses the reference
#' limits. Values outside those limits use the nearest size with a warning.
#' The same size mapping also inherits `node_size_range` unless overridden.
#' Use a stable group annotation and named `node_fill_values` in every
#' panel when group colours have a shared meaning. Independently inferred
#' modules may have unrelated IDs even if their numbers are identical.
#'
#' @section Layout adjustments:
#' For the edge-based layout use [ForceAtlas2][forceatlas2]. To adjust an
#' existing layout, keep its name and enable the controls you need.
#' The defaults `module_strength = 0`, `prevent_overlap = FALSE` and
#' `iterations = NULL` preserve the original behaviour of existing layouts.
#'
#' 1. `module_strength` brings members of the same `group_by` category
#'    together. ForceAtlas2 applies this pull during simulation. Other
#'    layouts adjust their initial positions after module assignment.
#' 2. `shrink` scales the spread within each group. With `"WGCNA"`,
#'    `inner_shrink` first sets how much of each disc the initial layout fills.
#' 3. `node_jitter` adds random offsets in layout units. Use a fixed `seed`
#'    for reproducible comparisons.
#' 4. `prevent_overlap` separates points using their estimated plotted sizes.
#'    This step can loosen tight clusters or move points off a ring or grid.
#'
#' These controls affect coordinates only. The graph's edges and module
#' assignments are unchanged. The `group_by = "pie"` renderer does not
#' support ForceAtlas2, module attraction, iteration limits or node separation.
#'
#' @section Saving the same network at different sizes:
#' With `prevent_overlap = TRUE` and the default `overlap_span_mm = NULL`,
#' save the same plot object with [ggplot2::ggsave()] at each target size.
#' ggNetView measures the space left for the network after margins, titles
#' and legends. Resizing a window that redraws the plot also updates the
#' spacing. Scaling an existing image keeps its original node positions.
#'
#' Automatic spacing uses a single Cartesian panel per plot. Separate
#' plots in a [ggNetView_multi()] composition each use their own panel.
#' To overlay a custom layer at the exact returned coordinates, use a
#' numeric `overlap_span_mm` for a fixed layout.
#'
#' @section Column name or literal value:
#' `node_fill`, `node_color`, `node_shape`, `node_size`, `edge_color`,
#' `edge_width` and `edge_linetype` accept **either** the name of a column in
#' the node / edge table of `graph_obj` (an aesthetic *mapping*) **or** a
#' literal value (a fixed colour, shape code, size, ...). A single string that
#' matches a column name is treated as a mapping; anything else is used as a
#' constant.
#'
#' @section Deprecated arguments:
#' \lifecycle{deprecated} The following arguments were renamed in 0.2.0 and
#' will be removed in a future release. Old names keep working but emit a
#' [lifecycle::deprecate_warn()] message.
#'
#' | Old | New |
#' |---|---|
#' | `fill.by` | `node_fill` |
#' | `color.by` | `node_color` |
#' | `shape` | `node_shape` |
#' | `pointsize` | `node_size_range` |
#' | `pointalpha` | `node_alpha` |
#' | `pointstroke` | `node_stroke` |
#' | `fill` | `node_fill_values` |
#' | `color` | `node_color_values` + `edge_color_values` |
#' | `jitter`, `jitter_sd` | `node_jitter`, `node_jitter_sd` |
#' | `pointlabel`, `pointlabelsize` | `node_label`, `node_label_size` |
#' | `plot_line` | `show_edges` |
#' | `linecolor`, `mapping_line` | `edge_color` (`mapping_line = TRUE` is `edge_color = "corr_direction"`) |
#' | `linealpha` | `edge_alpha` |
#' | `curve`, `curvature` | `edge_curve`, `edge_curvature` |
#' | `label`, `labelsize` | `module_label`, `module_label_size` |
#' | `labelsegmentsize`, `labelsegmentalpha` | `module_label_segment_width`, `module_label_segment_alpha` |
#' | `label_layout`, `label_wrap_width`, `label_outer_pad` | `module_label_layout`, `module_label_wrap`, `module_label_pad` |
#' | `add_outer`, `q_outer`, `expand_outer`, `bandwidth_scale` | `module_outline`, `module_outline_q`, `module_outline_expand`, `module_outline_bandwidth` |
#' | `outerwidth`, `outerlinetype`, `outeralpha` | `module_outline_width`, `module_outline_linetype`, `module_outline_alpha` |
#' | `add_group_outer*` | `network_outline*` (`..._linewidth` is `network_outline_width`) |
#' | `layout.module`, `group.by` | `layout_module`, `group_by` |
#' | `remove`, `dropOthers` | `hide_others`, `drop_others` |
#' | `ring_n`, `nodelabsize` | removed (they had no effect) |
#'
#' @param graph_obj A `tbl_graph` from `build_graph_from_mat()` or any other
#'   `build_graph_from_*()` builder. For a dendrogram, you can also create
#'   a directed tree from a parent–child table with [tidygraph::as_tbl_graph()].
#' @param layout_reference A [ggNetView()] result with `return_layout = TRUE`,
#'   its `layout_data` or a data frame containing unique `name` IDs and
#'   finite numeric `x` and `y` coordinates. Omit `layout` when using a
#'   reference. Layout generation and module placement are skipped.
#'   Apply position adjustments to the reference before reusing it.
#' @param layout Layout name when no reference is supplied. Use `"forceatlas2"` for the
#'   [ForceAtlas2][forceatlas2] simulation, `"gephi"` for concentric
#'   rings or `"pack"` for a packed disc of equal-sized positions.
#'   Use `"multipartite_linear"` for columns, `"circular_modules_centered"`
#'   for a central group and `"core_periphery"` for score ranks.
#'   For `"dendrogram"`, supply a directed tree with edges pointing from
#'   parents to children. To show module membership, create a separate
#'   tree from [get_graph_nodes()] with one root, a branch for each
#'   module and one leaf per member. The original association edges stay
#'   in the source network. See also [build_graph_from_enrichGO()].
#'   Other choices include `"fr"`, `"kk"`, `"stress"`, `"circle"`, `"square"`, `"square2"`,
#'   `"petal"`, `"petal2"`, `"heart_centered"`, `"diamond"`, `"star"`,
#'   `"star_concentric"`, `"rectangle"`, `"rightiso_layers"`, `"WGCNA"`,
#'   `"circlepack"`, `"bipartite_gephi_layout"`, `"tripartite_gephi_layout"`,
#'   `"circular_modules_*"`. An unknown name errors with the full list of
#'   available layouts.
#' @param node_order Optional node column for `"multipartite_linear"`. Values
#'   increase from top to bottom. Ties follow vertex order. An explicit
#'   column takes precedence over `layout_module = "order"`.
#' @param center_module Group name for `"circular_modules_centered"`. Numeric
#'   IDs are matched as names. The default `NULL` selects the largest group
#'   excluding `"Others"` when possible. Ties follow group order.
#' @param core_by Numeric node column for `"core_periphery"`. The default
#'   `NULL` uses `"Degree"`. Use `"Strength"` or another finite numeric column
#'   such as a centrality score or a keyword frequency.
#' @param node_add Integer (default = 7).
#'   Number of nodes to add in each layer of the layout.
#' @param r Numeric (default = 1).
#'   Radius increment for concentric or layered layouts.
#' @param center Logical (default = TRUE).
#'   Whether to place a node at the center of the layout.
#' @param idx Optional.
#'   Index of nodes to be emphasized or centered in the layout.
#' @param shrink Non-negative multiplier for within-group spread. The default
#'   `1` keeps it unchanged. Use `0.9` for a ten percent contraction or
#'   a value above `1` to expand. With ForceAtlas2 or positive
#'   `module_strength` this scales the offsets after attraction. Otherwise
#'   the existing layout's module placement rules apply.
#' @param module_strength Non-negative number. The default `0` disables
#'   extra attraction. Try `0.5` for an initial comparison. Larger values
#'   favour tighter groups. The effect depends on the layout and excludes
#'   missing group labels and `"Others"`.
#'
#'   * `"forceatlas2"` pulls nodes towards moving group centres weighted by
#'     degree plus one. Other force layouts favour smaller changes to
#'     the original edge vectors while bringing group members together.
#'   * `"pack"`, `"grid"` and `"gephi"` exchange existing positions only
#'     when a swap improves grouping. A well grouped layout may stay unchanged.
#'   * Separate discs and blocks contract within each module region.
#'     `"multirings"` contracts groups along each ring.
#'   * `"core_periphery"` contracts angles within each group and radial
#'     band, preserving score radii. `"circular_modules_centered"` keeps
#'     each module centroid fixed.
#'   * `"dendrogram"` groups sibling leaves on their arcs. GO trees use
#'     `type` if the default `Modularity` column is absent. Positive
#'     attraction or enabled separation also activates leaf shrink and
#'     jitter on these trees.
#' @param prevent_overlap Logical, default `FALSE`. If `TRUE`, separate
#'   nodes after jitter. By default each redraw uses the current panel size
#'   and estimates circular diameters from the plotted point sizes and
#'   strokes. This works when resizing a graphics window that redraws the
#'   plot or saving it at a new size with [ggplot2::ggsave()]. Force layouts
#'   with positive `module_strength` may first reserve space for crowded
#'   groups. Edges, labels and outlines follow the nodes but do not take
#'   part in collision detection. Non-circular symbols can still touch.
#'   If space runs out, enlarge the panel or reduce point sizes or padding.
#' @param overlap_padding Non-negative extra gap between point boundaries
#'   in millimetres, default `0.1`. With `prevent_overlap = TRUE`, set
#'   this to `0` to allow points to touch.
#' @param overlap_span_mm Leave at `NULL` (default) for automatic separation
#'   in the network's Cartesian panel. A positive number requests a fixed
#'   layout calculated once, using this length in millimetres for the
#'   longer network axis. For example, `180` reproduces the fixed 18 cm
#'   estimate. This option never sets the size of the output file.
#' @param iterations Positive integer iteration limit. The default `NULL`
#'   uses 1000 steps for `"forceatlas2"` and preserves each other engine's
#'   default. Supported by `"forceatlas2"`, `"fr"`, `"fr1"`, `"fr2"`,
#'   `"kk"`, `"stress"` and the local Fruchterman-Reingold runs in
#'   `"WGCNA"` and `"circular_modules_centered"`. Leave `NULL` for other layouts.
#' @param gravity Non-negative number, default `1`. Controls the ForceAtlas2
#'   pull towards the origin. Use `0` to disable gravity.
#' @param scaling_ratio Positive number, default `2`. Larger values increase
#'   ForceAtlas2 repulsion between nodes. Final plot size is set separately.
#' @param linlog Logical, default `FALSE`. Use `TRUE` for logarithmic
#'   ForceAtlas2 edge attraction, reducing the pull of long edges compared
#'   with the default linear model.
#' @param strong_gravity Logical, default `FALSE`. With `TRUE`, ForceAtlas2
#'   gravity grows with distance from the origin. Try `gravity = 0.025`
#'   in this mode. Only `"forceatlas2"` accepts non-default values of
#'   `gravity`, `scaling_ratio`, `linlog` and `strong_gravity`.
#' @param inner_shrink Numeric (default = 1).
#'   Compactness of the discs in `"WGCNA"` and `"circular_modules_centered"`.
#'   Controls how tightly nodes fill each module's allocated disc during
#'   the WGCNA bubble-pack layout: at `1` (default) nodes spread to
#'   fill 95 percent of the disc (original behaviour); smaller values
#'   (e.g. `0.65`) contract the FR/uniform fill toward each module
#'   centre, exposing hub/periphery structure and producing visible
#'   inter-module whitespace.  Module disc centres and radii are
#'   invariant under `inner_shrink`; this parameter only affects
#'   the point cloud inside each module. The same control adjusts the
#'   local clouds of `"circular_modules_centered"`.
#' @param k_nn Numeric (default = 12).
#'   Number of nearest neighbors used to build the local adjacency graph
#'   for `layout_module = "adjacent"` / `"order"`.
#' @param push_others_delta Numeric (default = 0).
#'   Radial offset applied to the "Others" module to push it slightly
#'   outward from the rest of the network.
#' @param layout_module Character (default = `"random"`). How modules are
#'   arranged relative to each other:
#'   - `"random"`: modules are distributed more randomly and independently.
#'   - `"adjacent"`: modules are positioned close to each other, minimizing inter-module gaps.
#'   - `"order"`: modules are distributed by order; required by the
#'     geometric multipartite and `multirings` layouts.
#'
#'   The three grouped layouts already place group members together.
#'   `"random"` and `"adjacent"` keep those positions. `"order"` places
#'   higher-degree nodes first within a group, from top to bottom in a
#'   column, from the centre outwards in a disc, or by angle within a
#'   radial band. `"forceatlas2"` and `"circlepack"` skip this step.
#' @param group_by Character (default = `"Modularity"`).
#'   Node column used to group nodes into modules (drives module labels and
#'   top-N node labels and optional module attraction). `"pie"` switches to the scatterpie rendering path,
#'   using numeric or logical node annotation columns as composition components and the
#'   existing ggraph layout backend. GO dendrograms and pie-builder outputs
#'   do not require modularity or degree columns.
#'
#' @param node_fill Character (default = `"Modularity"`).
#'   Node fill: a node column name (mapping) or a single colour (constant).
#'   Categorical columns use `scale_fill_ggnetview()` (or `node_fill_values`);
#'   numeric columns use a blue-red gradient. For shapes without a fill slot
#'   (0-20) the mapping is applied to the point colour instead.
#' @param node_color Character or NULL (default = NULL).
#'   Node border colour: a node column name (mapping) or a single colour
#'   (constant). Numeric columns use `scale_color_gradient()`, otherwise
#'   `scale_color_ggnetview()` / `node_color_values`.
#' @param node_shape Integer or character (default = 21).
#'   ggplot2 point shape (constant) or a node column name (mapping; shapes
#'   21-25 are cycled).
#' @param node_size Character or numeric (default = `"Degree"`).
#'   Node size: a numeric node column name (mapping, scaled to
#'   `node_size_range`) or a single number (constant size).
#' @param node_size_range Numeric length-2 (default = `c(1, 10)`).
#'   Size range used when `node_size` is a mapping.
#' @param node_alpha Numeric (default = 1). Node alpha.
#' @param node_stroke Numeric (default = 0.3). Node border width.
#' @param node_fill_values Named colour vector or NULL (default = NULL).
#'   Manual palette for a categorical `node_fill` mapping, e.g.
#'   `c("1" = "red", "2" = "blue")`. `NULL` uses `scale_fill_ggnetview()`.
#'   When `node_fill` is a module field this palette is also used for module
#'   labels and module outlines.
#' @param node_color_values Named colour vector or NULL (default = NULL).
#'   Manual palette for a categorical `node_color` mapping.
#' @param node_jitter Logical, default `FALSE`. Add independent normal
#'   offsets to the two coordinates before optional overlap prevention.
#' @param node_jitter_sd Non-negative standard deviation of these offsets
#'   in layout units, default `0.1`. Only used when `node_jitter = TRUE`.
#' @param node_label Character or NULL (default = NULL).
#'   Text labels for the top-degree nodes within each module:
#'   `"topN"` (e.g. `"top1"`, `"top7"`) or `"ALL"`.
#' @param node_label_size Fixed text size in mm (default 5) or the name of
#'   a numeric node column to scale over the full visible network.
#' @param node_label_size_range Two text sizes in mm for mapped labels.
#' @param node_label_family Font family for node labels and local group titles.
#' @param node_label_check_overlap If `TRUE`, suppress overlapping text at draw
#'   time. Mapped labels are drawn largest first. Defaults to `FALSE`.
#'
#' @param show_edges Logical (default = TRUE). Whether to draw edges.
#' @param edge_color Character (default = `"grey70"`).
#'   Edge colour: an edge column name (mapping) or a single colour
#'   (constant). `"corr_direction"` (added by the correlation builders)
#'   colours positive edges red and negative edges blue and adds the
#'   positive/negative counts to the title. Numeric columns use a blue-red
#'   gradient.
#' @param edge_color_values Named colour vector or NULL (default = NULL).
#'   Manual palette for a categorical `edge_color` mapping.
#' @param edge_width Character or numeric (default = 0.5).
#'   Edge line width: an edge column name (mapping, e.g. `"weight"`, scaled
#'   to `edge_width_range`) or a single number (constant).
#' @param edge_width_range Numeric length-2 (default = `c(0.2, 1.5)`).
#'   Line-width range used when `edge_width` is a mapping.
#' @param edge_linetype Character, integer or NULL (default = 1).
#'   Edge linetype: an edge column name (mapping) or a single linetype
#'   (constant).
#' @param edge_alpha Numeric (default = 0.25). Edge alpha.
#' @param edge_curve Logical (default = FALSE). Draw curved edges.
#' @param edge_curvature Numeric (default = 0.25). Curvature of curved edges.
#'
#' @param module_label Logical or character (default = FALSE).
#'   Controls module text labels and the module legend prefix.
#'   `FALSE`: no module text labels, legend prefix `"Modularity"`.
#'   `TRUE`: draw labels, legend prefix `"Modularity"`.
#'   A string: draw labels and use that string as prefix for module text and
#'   legend labels.
#' @param module_label_size Module label size in millimetres. When omitted,
#'   boxed titles (`module_label_layout = "above"`) use 4 and all other
#'   placements use 10.
#' @param module_label_segment_width Numeric (default = 1). Width of the
#'   module label leader segment.
#' @param module_label_segment_alpha Numeric (default = 1). Alpha of the
#'   module label leader segment.
#' @param module_label_layout Character (default = `"two_column"`).
#'   Strategy used to place module text labels when `module_label` is not
#'   `FALSE`. One of:
#'   \itemize{
#'     \item `"above"` draws a boxed title above each group except
#'       `"Others"`. Use `module_label = TRUE` or a prefix to show titles.
#'       `network_outline` independently controls the whole-network circle.
#'       `module_label_pad` controls the gap as a fraction of
#'       the group height, with a minimum reference height of one eighth
#'       of the network span.
#'     \item `"two_column"` (default): modules whose centroid `x` is left of
#'       the network median go to a fixed left column, the rest to a fixed
#'       right column, with labels evenly distributed along `y`. Best for
#'       very crowded networks or layouts that read left-to-right (bipartite,
#'       grid).
#'     \item `"two_column_follow"`: 360-degree ring layout with two-segment
#'       "L-shape" leaders. Modules are sorted by their actual angle from the
#'       network centroid and assigned angularly equispaced target angles
#'       around the full circle, so labels are evenly distributed around the
#'       network while preserving the angular neighbour order. Each label is
#'       projected onto an outer ellipse whose semi-axes are
#'       `(1 + module_label_pad)` times the network's half-width /
#'       half-height. The first leader leg runs from the module centroid to
#'       an elbow on the network boundary; the second leg is drawn by
#'       `ggrepel` from the label back to that elbow.
#'     \item `"label_circle"`: like `"two_column_follow"` but every label
#'       sits at its module's true angle on the outer ellipse and `ggrepel`
#'       draws an L-shaped leader (`segment.square = TRUE`).
#'   }
#' @param module_label_wrap Integer or NULL (default = NULL).
#'   If a positive integer, module text labels are wrapped to roughly that
#'   many characters per line via `stringr::str_wrap()`.
#' @param module_label_pad Numeric (default = 0.25).
#'   Fractional outward push of the label anchors: a multiple of the
#'   network's `x`-range (`"two_column"`) or the fractional enlargement of
#'   the outer label-anchor ellipse (`"two_column_follow"`,
#'   `"label_circle"`). Try `0.20` for a tight layout, `0.40` for more
#'   breathing room, `0.55+` when modules sit inside a thick
#'   `network_outline` ring or labels are long.
#'
#' @param module_outline Logical (default = FALSE).
#'   Draw a smooth outer boundary around each module; the shape is chosen by
#'   `module_outline_method`.
#' @param module_outline_method Character (default = `"spline"`).
#'   In `"multipartite_linear"` the methods operate along the column
#'   axis with a small transverse width. The spline uses the quantiles
#'   of each half of the column. KDE keeps a positive bandwidth across
#'   the column. Mascarade fits all columns jointly after giving each
#'   column finite width. In the two radial layouts, small or
#'   collinear groups use a buffered hull, including a disc for a singleton.
#'   Other layouts retain their usual minimum group size.
#'   - `"spline"` draws a polar-quantile outline using `smooth.spline()`.
#'     Nodes are binned by angle around the module centroid, the
#'     `module_outline_q` quantile of their radius is taken per bin, and the
#'     radii are joined by a smooth closed curve. Gives one rounded blob per
#'     module (the behaviour of ggNetView <= 0.2.0).
#'   - `"kde"` uses 2D kernel density estimation followed by a
#'     Highest-Density-Region (HDR) contour. It encloses the densest portion
#'     of each module; a module whose points fall into two well-separated
#'     clouds may produce two disconnected polygons, and modules with fewer
#'     than 10 nodes use a convex hull.
#'   - `"mascarade"` uses `mascarade::generateMask()` to compute module
#'     boundaries jointly. A module can have several separate regions and
#'     holes. If no contour is found for a module, a convex hull is used
#'     when possible. This setting does not affect `network_outline`.
#' @param module_outline_q Numeric (default = 0.88).
#'   Coverage of the module outline. For `"spline"`, the per-angle radius
#'   quantile; for `"kde"`, the HDR coverage (the contour is drawn at the
#'   density level whose iso-density region contains a fraction
#'   `module_outline_q` of the module's probability mass). Higher values are
#'   more inclusive in both cases. Ignored by `"mascarade"`.
#' @param module_outline_expand Numeric (default = 1.02).
#'   Multiplicative scaling applied to each outline polygon from its own
#'   centroid (> 1 expands, < 1 shrinks). Set to 1 to keep the original
#'   boundaries from `mascarade::generateMask()`. Larger values can cause
#'   neighbouring polygons to overlap.
#' @param module_outline_bandwidth Numeric (default = 2).
#'   (`module_outline_method = "kde"` only.) Multiplier on the robust
#'   normal-reference 2D KDE bandwidth used to build the module outline
#'   (> 1 smoother/wider, < 1 tighter).
#' @param module_outline_width Numeric (default = 1). Module outline line width.
#' @param module_outline_linetype Integer or character (default = 1).
#'   Module outline linetype.
#' @param module_outline_alpha Numeric (default = 0.5). Module outline alpha.
#'
#' @param network_outline Logical (default = FALSE).
#'   Draw a circle around the entire network (via
#'   `ggforce::geom_mark_circle()`).
#' @param network_outline_expand Numeric (default = 2).
#'   Expansion in mm of the network circle; passed to
#'   `geom_mark_circle(expand = )`.
#' @param network_outline_color Character (default = `"grey50"`).
#'   Border colour of the network circle.
#' @param network_outline_fill Character or NULL (default = NULL).
#'   Fill colour of the network circle; `NULL` = transparent.
#' @param network_outline_fill_alpha Numeric (default = 0.2).
#'   Fill alpha of the network circle.
#' @param network_outline_linetype Integer or character (default = 1).
#'   Linetype of the network circle.
#' @param network_outline_width Numeric (default = 0.5).
#'   Line width of the network circle.
#'
#' @param hide_others Logical (default = FALSE).
#'   Hide the `"Others"` module at the visualization stage only (post-layout),
#'   so the layout of the remaining modules is unchanged.
#' @param drop_others Logical (default = FALSE).
#'   Remove `"Others"` nodes from `graph_obj` *before* layout, then recompute
#'   layout and plot from the reduced graph.
#' @param orientation Character string (default = `"up"`).
#'   Orientation for directional layouts: `"up"`, `"down"`, `"left"`, `"right"`.
#' @param angle Numeric rotation, default `0`. Absolute values up to
#'   `2 * pi` are in radians, larger ones in degrees. Use [deg()] to
#'   specify small angles in degrees.
#' @param scale Logical (default = TRUE).
#'   Scale module radii for multipartite layouts. For ForceAtlas2, rescale
#'   the longer axis to `2 * anchor_dist` before rotation and adjustments.
#' @param anchor_dist Numeric (default = 6).
#'   Distance between modules in multipartite layouts. With ForceAtlas2
#'   and `scale = TRUE`, this must be positive and sets half the initial span.
#' @param nrow,ncol Integer (default = NULL).
#'   Grid dimensions for `layout = "consensus_module_equal_gephi"` /
#'   `"consensus_module_gephi"`.
#' @param seed Integer (default = 1115). Random seed for reproducibility.
#' @param scale_radius Numeric or NULL (default = NULL).
#'   When non-NULL, scale the layout so the network fits within this radius.
#'   Used by `ggnetview_modularity_heatmaps()` for coordinate alignment.
#' @param return_layout Logical (default = FALSE).
#'   When TRUE, return a list with `$plot` (ggplot) and `$layout_data`
#'   (`graph_ly_final`, `graph_obj`, `ggplot_data`, `module_centroids`) for
#'   downstream use (e.g. adding heatmaps and links).
#'   With automatic separation, `$layout_data` contains the coordinates
#'   after jitter and before device-specific adjustments. These stay
#'   unchanged across redraws. [ggnetview_density()] can also read the
#'   last drawn positions and reuse the grouping and node label settings.
#'   For fixed coordinates that include separation,
#'   set `prevent_overlap = TRUE` and supply a numeric `overlap_span_mm`.
#'   In edge plotting data, `from_id`, `from_x`, `from_y`, `to_id`, `to_x`
#'   and `to_y` are generated endpoint fields. Conflicting supplied edge
#'   attributes are retained with a unique `_edge` suffix. Other edge
#'   metadata and supplied node `id` values are preserved.
#'
#' @param fill.by,color.by,shape,pointsize,pointalpha,pointstroke,fill,color,jitter,jitter_sd,pointlabel,pointlabelsize,nodelabsize,ring_n,plot_line,linecolor,mapping_line,linealpha,curve,curvature,label,labelsize,labelsegmentsize,labelsegmentalpha,label_layout,label_wrap_width,label_outer_pad,add_outer,q_outer,expand_outer,bandwidth_scale,outerwidth,outerlinetype,outeralpha,add_group_outer,add_group_outer_expand,add_group_outer_color,add_group_outer_fill,add_group_outer_fill_alpha,add_group_outer_linetype,add_group_outer_linewidth,layout.module,group.by,remove,dropOthers
#'   \lifecycle{deprecated} Old argument names kept for backward
#'   compatibility; see the *Deprecated arguments* section for the new name
#'   of each one. Using them emits a deprecation warning and the value is
#'   forwarded to the new argument.
#'
#' @returns A ggplot object, or when `return_layout = TRUE`, a list with
#'   `$plot` and `$layout_data`.
#' @seealso [ForceAtlas2][forceatlas2] for the force model and examples,
#'   [ggNetView_multi_link()] for multiple networks.
#' @md
#' @export
#'
#' @examples
#' # Draw a circular tree from a parent-child table.
#' branches <- data.frame(
#'   from = c("All", "All", "M1", "M1", "M2", "M2"),
#'   to = c("M1", "M2", "ASV1", "ASV2", "ASV3", "ASV4")
#' )
#' tree <- tidygraph::as_tbl_graph(branches, directed = TRUE)
#' stopifnot(igraph::is_tree(tree, mode = "out"))
#' ggNetView(tree, layout = "dendrogram", node_alpha = 0.2) +
#'   ggplot2::theme(legend.position = "none")
#'
#' # Apply the four adjustments to an existing geometric layout.
#' ig <- igraph::make_graph("Zachary")
#' igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
#' g <- build_graph_from_igraph(ig)
#' ggNetView(g, layout = "pack", layout_module = "adjacent", k_nn = 33,
#'           module_strength = 0.5, shrink = 0.9,
#'           node_jitter = TRUE, node_jitter_sd = 0.02, seed = 1115,
#'           node_size_range = c(1, 5), prevent_overlap = TRUE,
#'           overlap_padding = 0.1)
#'
#' # Compare networks at identical coordinates, matching vertices by name.
#' ref <- ggNetView(g, layout = "pack", return_layout = TRUE)
#' g2 <- build_graph_from_igraph(igraph::delete_edges(ig, 1:3))
#' ggNetView(g2, layout_reference = ref, node_fill = "steelblue")
#'
#' # Use the same controls with a force-directed layout.
#' p <- ggNetView(g, layout = "forceatlas2", iterations = 300, seed = 1115,
#'                module_strength = 0.5, shrink = 0.9,
#'                node_jitter = TRUE, node_jitter_sd = 0.02,
#'                node_size_range = c(1, 5), prevent_overlap = TRUE)
#' p
#'
#' # Reuse p at two sizes. Only the final spacing depends on the panel.
#' for (side in c(12, 18)) {
#'   ggplot2::ggsave(tempfile(fileext = ".pdf"), plot = p,
#'                   width = side, height = side, units = "cm")
#' }
#'
#' \donttest{
#' library(ggNetView)
#' data("otu_rare_relative")
#' data("tax_tab")
#'
#' graph_obj <- build_graph_from_mat(
#'   mat = otu_rare_relative, transfrom.method = "none",
#'   r.threshold = 0.7, p.threshold = 0.05, method = "WGCNA",
#'   cor.method = "pearson", proc = "bonferroni",
#'   module.method = "Fast_greedy", node_annotation = tax_tab,
#'   top_modules = 15, seed = 1115
#' )
#'
#' # tidyverse-style arguments (>= 0.2.0)
#' ggNetView(graph_obj, layout = "gephi",
#'           node_fill = "Modularity", node_shape = 21,
#'           edge_color = "corr_direction", edge_width = "weight",
#'           module_label = TRUE)
#'
#' # solid shapes (no fill slot): the fill mapping is applied to colour
#' ggNetView(graph_obj, layout = "gephi", node_shape = 16, node_fill = "Phylum")
#' }
ggNetView <- function(graph_obj,
                      layout = NULL,
                      # ---- layout geometry -------------------------------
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
                      # ---- nodes ------------------------------------------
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
                      # ---- edges ------------------------------------------
                      show_edges = TRUE,
                      edge_color = "grey70",
                      edge_color_values = NULL,
                      edge_width = 0.5,
                      edge_width_range = c(0.2, 1.5),
                      edge_linetype = 1,
                      edge_alpha = 0.25,
                      edge_curve = FALSE,
                      edge_curvature = 0.25,
                      # ---- module labels ----------------------------------
                      module_label = FALSE,
                      module_label_size = 10,
                      module_label_segment_width = 1,
                      module_label_segment_alpha = 1,
                      module_label_layout = c("two_column", "two_column_follow", "label_circle", "above"),
                      module_label_wrap = NULL,
                      module_label_pad = 0.25,
                      # ---- module outline ---------------------------------
                      module_outline = FALSE,
                      module_outline_method = c("spline", "kde", "mascarade"),
                      module_outline_q = 0.88,
                      module_outline_expand = 1.02,
                      module_outline_bandwidth = 2,
                      module_outline_width = 1,
                      module_outline_linetype = 1,
                      module_outline_alpha = 0.5,
                      # ---- network outline --------------------------------
                      network_outline = FALSE,
                      network_outline_expand = 2,
                      network_outline_color = "grey50",
                      network_outline_fill = NULL,
                      network_outline_fill_alpha = 0.2,
                      network_outline_linetype = 1,
                      network_outline_width = 0.5,
                      # ---- misc -------------------------------------------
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
                      # ---- deprecated (< 0.2.0) names ---------------------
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
                      ){

  # ---- lifecycle: translate deprecated (< 0.2.0) argument names ----------
  .fn_env <- environment()
  .old_args <- .ggnv_collect_deprecated(.fn_env)
  if (length(.old_args) > 0L) {
    .explicit_new <- setdiff(names(match.call(expand.dots = FALSE))[-1L],
                             names(.ggnv_deprecated_arg_map))
    .renamed <- .ggnv_rename_args(.old_args, fn = "ggNetView",
                                  env = .fn_env, user_env = parent.frame())
    for (.nm in names(.renamed)) {
      if (.nm %in% .explicit_new) next          # explicit new name wins
      assign(.nm, .renamed[[.nm]], envir = .fn_env)
    }
  }

  layout_module <- match.arg(layout_module)
  module_outline_method <- match.arg(module_outline_method)
  # Wrappers may forward the entire 0.4.0 default vector explicitly.
  if (identical(module_label_layout, c("two_column", "two_column_follow", "label_circle"))) {
    module_label_layout <- "two_column"
  }
  module_label_layout <- match.arg(module_label_layout)
  .ggnv_layout_flag(node_label_check_overlap, "node_label_check_overlap")

  if (!is.null(module_label_wrap)) {
    if (!is.numeric(module_label_wrap) || length(module_label_wrap) != 1 ||
        is.na(module_label_wrap) || module_label_wrap < 1) {
      stop("`module_label_wrap` must be NULL or a single positive integer.")
    }
    module_label_wrap <- as.integer(module_label_wrap)
  }

  if (!is.numeric(module_label_pad) || length(module_label_pad) != 1 ||
      is.na(module_label_pad) || module_label_pad < 0) {
    stop("`module_label_pad` must be a single non-negative numeric value.")
  }

  # A density overlay supplies its own target drawing. Read any reference
  # settings before choosing the default size range for that drawing.
  saved <- attr(graph_obj, "ggnv_saved_layout", exact = TRUE)
  reference <- .ggnv_layout_reference(
    layout_reference, layout, group_by, node_jitter, prevent_overlap,
    module_strength, shrink, iterations, overlap_span_mm, scale_radius
  )
  if (!is.null(saved) && is.null(reference)) {
    reference <- attr(saved, "ggnv_reference", exact = TRUE)
  }
  if (!is.null(reference)) {
    layout <- reference$layout
    if (missing(node_size_range) && identical(node_size, reference$size_field)) {
      node_size_range <- reference$size_range
    }
  }

  if (is.null(node_size_range)) node_size_range <- c(1, 10)
  if (is.null(edge_width_range)) edge_width_range <- c(0.2, 1.5)
  if (!is.numeric(node_size_range) || length(node_size_range) != 2L ||
      anyNA(node_size_range)) {
    stop("`node_size_range` must be a numeric vector of length 2.")
  }
  if (!is.numeric(edge_width_range) || length(edge_width_range) != 2L ||
      anyNA(edge_width_range)) {
    stop("`edge_width_range` must be a numeric vector of length 2.")
  }

  .ggnv_local_seed(seed)

  # drop_others acts on the source graph_obj BEFORE layout:
  # it removes "Others" nodes first, then downstream layout/plot are rebuilt.
  if (isTRUE(drop_others) && length(layout) == 1L && layout %in% .ggnv_position_layouts) {
    graph_obj <- .ggnv_drop_groups(graph_obj, group_by)
  } else if (isTRUE(drop_others)) {
    node_tbl <- graph_obj %>%
      tidygraph::activate(nodes) %>%
      tidygraph::as_tibble()

    module_candidates <- c("Modularity", "modularity3", "modularity2")
    module_col <- module_candidates[module_candidates %in% colnames(node_tbl)]
    module_col <- if (length(module_col) > 0) module_col[[1]] else NULL

    if (!is.null(module_col)) {
      if ("name" %in% colnames(node_tbl)) {
        keep_names <- node_tbl %>%
          dplyr::filter(as.character(.data[[module_col]]) != "Others") %>%
          dplyr::pull(name)

        graph_obj <- graph_obj %>%
          tidygraph::activate(nodes) %>%
          tidygraph::filter(name %in% keep_names)
      } else {
        graph_obj <- graph_obj %>%
          tidygraph::activate(nodes) %>%
          tidygraph::filter(as.character(.data[[module_col]]) != "Others")
      }
    } else {
      warning("`drop_others = TRUE` but no module column found in `graph_obj` nodes.")
    }
  }

  if (is.logical(module_label)) {
    if (length(module_label) != 1 || is.na(module_label)) {
      stop("`module_label` must be a single logical or character string.")
    }
    show_module_label <- isTRUE(module_label)
    module_label_prefix <- "Modularity"
  } else if (is.character(module_label)) {
    if (length(module_label) != 1 || is.na(module_label)) {
      stop("`module_label` must be a single logical or character string.")
    }
    module_label_prefix <- trimws(module_label)
    if (identical(module_label_prefix, "")) {
      module_label_prefix <- "Modularity"
    }
    show_module_label <- TRUE
  } else {
    stop("`module_label` must be a single logical or character string.")
  }

  above_label <- show_module_label && identical(module_label_layout, "above")
  if (above_label) {
    # Boxed headings share the panel width with neighbouring groups.
    if (missing(module_label_size)) module_label_size <- 4
    show_module_label <- FALSE
  }

  module_label_fun <- function(x) {
    x_chr <- as.character(x)
    ifelse(x_chr == "Others", "Others", paste0(module_label_prefix, x_chr))
  }

  is_module_field <- function(var_name) {
    is.character(var_name) &&
      length(var_name) == 1 &&
      !is.na(var_name) &&
      tolower(var_name) %in% c("modularity", "modularity2", "modularity3")
  }

  # Point-level aesthetics (`node_shape`, `node_fill`) should reflect raw node
  # attributes by default, but if mapping a modularity field, use the same
  # prefix style as module labels regardless of `module_label` visibility.
  point_legend_label_fun <- function(x, var_name) {
    if (is_module_field(var_name)) {
      module_label_fun(x)
    } else {
      as.character(x)
    }
  }

  # Positive / negative edge counts go into the title when edges are coloured
  # by correlation sign.
  edge_tbl_names <- graph_obj %>%
    tidygraph::activate(edges) %>%
    tidygraph::as_tibble() %>%
    colnames()
  show_sign_stats <- identical(edge_color, "corr_direction") &&
    "corr_direction" %in% edge_tbl_names
  stat_graph <- stat_graph(graph_obj, show_sign_stats)



  # validate `layout` against the available create_layout_* functions before
  # dispatching, so an unknown/misspelled layout gives a friendly error listing
  # the valid options instead of an obscure getFromNamespace() failure.
  if (is.null(layout) || !is.character(layout) || length(layout) != 1L) {
    stop("`layout` must be a single character string naming a layout.",
         call. = FALSE)
  }
  available_layouts <- sub("^create_layout_", "",
                           grep("^create_layout_",
                                ls(getNamespace("ggNetView")),
                                value = TRUE))
  if (!(layout %in% available_layouts)) {
    stop("Unknown `layout = \"", layout, "\"`.\n",
         "  Available layouts: ",
         paste(sort(available_layouts), collapse = ", "),
         call. = FALSE)
  }

  layout_extra <- .ggnv_layout_controls(
    layout, group_by, module_strength, prevent_overlap, overlap_padding,
    overlap_span_mm, iterations, gravity, scaling_ratio, linlog, strong_gravity,
    node_order, center_module, core_by, center,
    layout_module = layout_module, shrink = shrink
  )
  # When optimization is enabled, shrink and jitter must wait for the final
  # assignment. The original paths retain their historical order otherwise.
  keep_coordinates <- layout %in% c("forceatlas2", .ggnv_position_layouts)
  refine <- keep_coordinates || module_strength > 0
  arrange_shrink <- if (refine) 1 else shrink
  arrange_jitter <- if (refine) FALSE else node_jitter

  .special_plot <- function() .ggnv_special_plot(
    graph_obj = graph_obj, layout = layout,
    node_alpha = node_alpha, edge_alpha = edge_alpha,
    node_color_values = node_color_values, node_fill_values = node_fill_values,
    return_layout = return_layout,
    auto_padding = if (prevent_overlap && is.null(overlap_span_mm)) overlap_padding,
    adjust_tree = if (refine || prevent_overlap) function(ly, graph) {
      .ggnv_finish_tree(ly, graph, group_by, module_strength, shrink,
                        node_jitter, node_jitter_sd, prevent_overlap,
                        overlap_padding, overlap_span_mm)
    })
  # Previously working annotated pie inputs must retain the same preparation
  # and RNG advancement, so their final ggraph layout keeps identical seeds.
  # Raw specialized-builder inputs lack those columns and dispatch directly.
  .pie_has_module_schema <- FALSE
  if (isTRUE(group_by == "pie")) {
    .pie_columns <- names(tidygraph::as_tibble(tidygraph::activate(graph_obj, nodes)))
    .pie_has_module_schema <- all(c("modularity3", "Degree") %in% .pie_columns)
  }
  if (isTRUE(layout == "dendrogram") ||
      (isTRUE(group_by == "pie") && !.pie_has_module_schema)) {
    return(.special_plot())
  }

  # find layout function
  func_name <- paste0("create_layout_", layout)

  # find layout functions from ggNetView package
  lay_func <- utils::getFromNamespace(func_name, "ggNetView")

  if (!is.null(layout_reference)) saved <- .ggnv_place_reference(graph_obj, reference)
  if (!is.null(saved)) {
    ly1 <- saved$graph_ly_final[, c("x", "y")]
    saved$layout <- ly1
  } else if (length(layout_extra)) {
    lay_args <- list(graph_obj = graph_obj, node_add = node_add, r = r,
                     scale = scale, anchor_dist = anchor_dist,
                     orientation = orientation, angle = angle)
    if (layout %in% c("WGCNA", "circular_modules_centered")) lay_args$inner_shrink <- inner_shrink
    ly1 <- do.call(lay_func, c(lay_args, layout_extra))
  } else if (layout == "consensus_module_equal_gephi" | layout == "consensus_module_gephi") {
    ly1 = lay_func(graph_obj = graph_obj,
                   node_add = node_add,
                   r = r,
                   scale = scale,
                   anchor_dist = anchor_dist,
                   orientation = orientation,
                   angle = angle,
                   nrow = nrow,
                   ncol = ncol)
  }else if (layout == "WGCNA") {
    # WGCNA layout has an extra `inner_shrink` parameter that controls
    # intra-module compactness independently of inter-module spacing.
    # Other layouts do not accept this argument, so we dispatch it here
    # only.  Default `inner_shrink = 1` reproduces historical behaviour.
    ly1 = lay_func(graph_obj = graph_obj,
                   node_add = node_add,
                   r = r,
                   inner_shrink = inner_shrink,
                   scale = scale,
                   anchor_dist = anchor_dist,
                   orientation = orientation,
                   angle = angle)
  }else{
    ly1 = lay_func(graph_obj = graph_obj,
                   node_add = node_add,
                   r = r,
                   scale = scale,
                   anchor_dist = anchor_dist,
                   orientation = orientation,
                   angle = angle)
  }



  # get ly1_1

  ly1_1 <- saved

  # Vertex-specific coordinates must never be reassigned to other nodes.
  if (is.null(ly1_1) && (keep_coordinates || func_name == "create_layout_circlepack")) {
    ly1_1 <- module_layout_passthrough(graph_obj,
                                       layout = ly1,
                                       jitter = arrange_jitter,
                                       jitter_sd = node_jitter_sd)
  }

  if (is.null(ly1_1) && layout_module == "random") {
    ly1_1 <- module_layout(graph_obj,
                           layout = ly1,
                           center = center,
                           idx = idx,
                           shrink = arrange_shrink,
                           jitter = arrange_jitter,
                           jitter_sd = node_jitter_sd# ,
                           # seed = seed
    )
  }

  if (is.null(ly1_1) && layout_module == "adjacent") {
    k_nn_try <- k_nn
    k_nn_cap <- max(1, nrow(ly1) - 1)
    ly1_1 <- NULL
    while (is.null(ly1_1)) {
      ly_try <- tryCatch(
        module_layout3(graph_obj,
                       layout = ly1,
                       center = center,
                       k_nn = k_nn_try,
                       push_others_delta = push_others_delta,
                       shrink = arrange_shrink,
                       jitter = arrange_jitter,
                       jitter_sd = node_jitter_sd
                       # seed = seed
        ),
        error = function(e) e
      )

      if (!inherits(ly_try, "error")) {
        ly1_1 <- ly_try
        break
      }

      err_msg <- conditionMessage(ly_try)
      is_slot_error <- grepl("consecutive slots", err_msg, ignore.case = TRUE)
      if (!is_slot_error || k_nn_try >= k_nn_cap) {
        stop(ly_try)
      }

      next_k <- min(k_nn_cap, max(k_nn_try + 20, ceiling(k_nn_try * 1.25)))
      if (next_k <= k_nn_try) {
        stop(ly_try)
      }
      warning(sprintf(
        "`layout_module = 'adjacent'` failed at k_nn = %d; retrying with k_nn = %d.",
        k_nn_try, next_k
      ))
      k_nn_try <- next_k
    }
  }

  if (is.null(ly1_1) && layout_module == "order" & func_name != "create_layout_multirings") {
    ly1_1 <- module_layout4(graph_obj,
                            layout = ly1,
                            center = center,
                            k_nn = k_nn,
                            push_others_delta = push_others_delta,
                            shrink = arrange_shrink,
                            jitter = arrange_jitter,
                            jitter_sd = node_jitter_sd
                            # seed = seed
    )
  }

  if (is.null(ly1_1) && layout_module == "order" & func_name == "create_layout_multirings") {
    ly1_1 <- module_layout5(graph_obj,
                            layout = ly1,
                            center = center,
                            k_nn = k_nn,
                            push_others_delta = push_others_delta,
                            shrink = arrange_shrink,
                            jitter = arrange_jitter,
                            jitter_sd = node_jitter_sd
                            # seed = seed
    )
  }

  if (is.null(saved) && (refine || prevent_overlap)) {
    ly1_1 <- .ggnv_finish_layout(
      ly1_1, layout, group_by, module_strength, shrink, node_jitter,
      node_jitter_sd, prevent_overlap, node_size, node_size_range, node_stroke,
      overlap_padding, overlap_span_mm
    )
  }

  if (isTRUE(group_by == "pie")) return(.special_plot())

  # Keep a filtered-out group visible in comparisons without training empty scales.
  if (!is.null(reference) && !nrow(ly1_1$graph_ly_final)) {
    auto_overlap <- rescale <- FALSE
    before_display <- NULL
    p1_1 <- ggplot2::ggplot() +
      ggplot2::ggtitle("Node = 0\nEdge = 0\n") +
      ggplot2::annotate("text", x = mean(reference$extent$x), y = mean(reference$extent$y),
                        label = "No nodes retained", colour = "grey45") +
      theme_ggnetview()
  } else if (group_by != "pie") {

    # Fixed separation precedes scaling and hiding. Keep only the columns
    # needed to replay that step for a saved, device-dependent network.
    auto_overlap <- prevent_overlap && is.null(overlap_span_mm)
    rescale <- !is.null(scale_radius) && is.finite(scale_radius) && scale_radius > 0
    before_display <- NULL
    if (isTRUE(return_layout) && auto_overlap && (rescale || isTRUE(hide_others))) {
      cols <- c("name", "x", "y", group_by, if (is.character(node_size)) node_size)
      before_display <- ly1_1$graph_ly_final[, intersect(cols, names(ly1_1$graph_ly_final)),
                                             drop = FALSE]
    }
    if (rescale) {
      ly1_1$graph_ly_final <- .ggnv_scale_radius(ly1_1$graph_ly_final, layout, scale_radius)
      ly1_1[["layout"]] <- dplyr::select(ly1_1[["graph_ly_final"]], x, y)
      ly1_1[["ggplot_data"]] <- get_location(ly1_1[["graph_ly_final"]], ly1_1[["graph_obj"]])
    }



    module_number <- ly1_1$graph_ly_final$Modularity %>% as.character() %>% unique() %>% length()

    # module info
    if (module_number == 1) {
      module_info <-  ly1_1$graph_ly_final$Modularity %>% as.character() %>% unique()

      ly1_1[["graph_ly_final"]] <- ly1_1[["graph_ly_final"]] %>%
        dplyr::mutate(Modularity = as.character(Modularity)) %>%
        dplyr::mutate(Modularity = factor(Modularity))

      ly1_1[["graph_obj"]] <- ly1_1[["graph_obj"]] %>%
        tidygraph::mutate(Modularity = as.character(Modularity)) %>%
        tidygraph::mutate(Modularity = factor(Modularity, ordered = TRUE))

    }else{
      module_info <- levels(ly1_1$graph_ly_final$Modularity)
      module_info <- module_info[module_info!="Others"]
    }

    # hide_others acts only at the visualization stage (post-layout):
    # it drops "Others" from rendered data while keeping the existing layout.
    if (!isFALSE(hide_others)) {
      d <- ly1_1$graph_ly_final
      if (layout %in% .ggnv_position_layouts || !is.null(reference)) {
        by <- if (layout %in% .ggnv_position_layouts) group_by else "Modularity"
        keep <- .ggnv_visible_groups(d[[by]], "hide_others", by)
        ly1_1$graph_ly_final <- d[keep, , drop = FALSE]
      } else {
        ly1_1$graph_ly_final <- dplyr::filter(d, as.character(Modularity) %in% module_info)
      }

      ly1_1[["graph_obj"]] <- ly1_1[["graph_obj"]] %>%
        tidygraph::filter(name %in% ly1_1[["graph_ly_final"]]$name)


      ly1_1[["layout"]] <- dplyr::select(ly1_1[["graph_ly_final"]], x, y)

      ly1_1[["ggplot_data"]] <- get_location(ly1_1[["graph_ly_final"]],
                                             ly1_1[["graph_obj"]])
    }

    # Others has no module label or contour. Avoid training empty scales
    # when it is the only group, retaining points, edges and network outline.
    if (layout %in% .ggnv_position_layouts &&
        all(as.character(ly1_1$graph_ly_final[[group_by]]) == "Others")) {
      show_module_label <- above_label <- module_outline <- FALSE
    }

    xr <- NULL; yr <- NULL; x_mid <- NULL
    dx <- NULL; pad <- NULL; lab_df <- NULL
    plot_xlim <- NULL; plot_ylim <- NULL; label_force <- NULL
    # Non-NULL -> render code adds a geom_segment first-leg from module
    # centroid to the elbow on the network boundary (used by
    # two_column_follow). NULL -> no manual first leg.
    lab_leader_df <- NULL
    # TRUE -> pass segment.square = TRUE to geom_text_repel so ggrepel
    # draws an L-shape leader. Requires ggrepel >= 0.9.4. Used by
    # label_circle. Combined with segment.squareShape = 0 to force the
    # elbow at the true L corner instead of collapsing to the label end.
    label_segment_square       <- FALSE
    label_segment_square_shape <- 1
    # point.padding passed to geom_text_repel. 0 closes any gap at the
    # aes point -- needed by two_column_follow whose aes point IS the
    # elbow shared with the manual first leg (any padding leaves a
    # visible disconnect at the elbow).
    label_point_padding        <- 0.15

    # Reserve the original column span when the drawing device will need
    # room to separate compressed markers. Keep the actual layout unchanged.
    column_frame <- layout == "multipartite_linear" && prevent_overlap &&
      is.null(overlap_span_mm) && is.null(scale_radius) && (shrink < 1 || module_strength > 0)
    frame <- if (isTRUE(network_outline) && layout %in% .ggnv_position_layouts) {
      .ggnv_outline_frame(ly1_1$graph_ly_final)
    }
    .build_label_location <- function(){
      # ---- basic geometry shared by both strategies ----
      xr <<- range(ly1_1[["layout"]]$x)
      yr <<- range(ly1_1[["layout"]]$y)
      if (!is.null(frame)) {
        xr <<- range(xr, frame$x)
        yr <<- range(yr, frame$y)
      }
      if (column_frame) {
        xr <<- range(xr, ly1$x)
        yr <<- range(yr, ly1$y)
      }
      x_mid <<- stats::median(ly1_1[["layout"]]$x)
      dx <<- diff(xr) * module_label_pad
      pad <<- dx * 1.2

      # text-wrap helper (no-op when module_label_wrap is NULL)
      .wrap_label <- function(txt) {
        if (is.null(module_label_wrap)) {
          as.character(txt)
        } else {
          stringr::str_wrap(as.character(txt), width = module_label_wrap)
        }
      }

      # Partial equispacing: enforce a minimum angular gap between
      # neighbouring labels (analog of p2's rank-rescaling within a
      # side, but only "spreading where needed"). Sparse modules keep
      # theta_target = theta_actual (zero displacement); clustered
      # modules get pushed apart just enough to clear min_gap. The
      # circle is "broken" at the largest natural gap so naturally
      # close-but-wrapped modules (near +/- pi) see each other.
      # Re-centring after the forward pass minimises overall drift so
      # the cluster's mean angle is preserved.
      #   min_gap = 2*pi / (2*N) = half the average per-label slice.
      .partial_equispace <- function(theta_in) {
        n <- length(theta_in)
        if (n < 2) return(theta_in)
        sort_order  <- order(theta_in)
        sorted_th   <- theta_in[sort_order]
        gaps        <- c(diff(sorted_th),
                         sorted_th[1] + 2 * pi - sorted_th[n])
        max_gap_idx <- which.max(gaps)
        if (max_gap_idx < n) {
          rotation     <- c((max_gap_idx + 1):n, seq_len(max_gap_idx))
          rotated_th   <- sorted_th[rotation]
          wrap_n       <- max_gap_idx
          rotated_th[(n - wrap_n + 1):n] <-
            rotated_th[(n - wrap_n + 1):n] + 2 * pi
          rotated_orig <- sort_order[rotation]
        } else {
          rotated_th   <- sorted_th
          rotated_orig <- sort_order
        }
        min_gap  <- 2 * pi / (2 * n)
        adjusted <- rotated_th
        for (i in 2:n) {
          if (adjusted[i] - adjusted[i - 1] < min_gap) {
            adjusted[i] <- adjusted[i - 1] + min_gap
          }
        }
        # re-centre so the spread sequence's mean matches the originals'
        adjusted <- adjusted + (mean(rotated_th) - mean(adjusted))
        # normalise into [-pi, pi]
        adjusted <- atan2(sin(adjusted), cos(adjusted))
        out <- numeric(n)
        out[rotated_orig] <- adjusted
        out
      }

      # shared base: one row per module (excluding "Others"), with side / y_rank
      base_df <- ly1_1[["graph_ly_final"]] %>%
        dplyr::distinct(.data[[group_by]], .keep_all = TRUE) %>%
        dplyr::filter(.data[[group_by]] != "Others") %>%
        dplyr::mutate(side = ifelse(x < x_mid, "left", "right")) %>%
        dplyr::group_by(side) %>%
        dplyr::arrange(y, .by_group = TRUE) %>%
        dplyr::mutate(
          y_rank   = dplyr::row_number(),
          y_target = scales::rescale(y_rank, to = yr)
        ) %>%
        dplyr::ungroup()

      if (identical(module_label_layout, "two_column")) {
        # ===== two fixed columns: x_anchor pinned to xr[1] - dx / xr[2] + dx
        lab_df <<- base_df %>%
          dplyr::mutate(
            x_anchor = dplyr::if_else(side == "left", xr[1] - dx, xr[2] + dx),
            y_anchor = y_target,
            nudge_x  = x_anchor - x,
            nudge_y  = y_target - y,
            hjust    = dplyr::if_else(side == "left", 1, 0),
            vjust    = 0.5,
            .label_text = .wrap_label(module_label_fun(.data[[group_by]]))
          )

        plot_xlim                  <<- c(xr[1] - pad, xr[2] + pad)
        plot_ylim                  <<- yr
        label_force                <<- 0.05
        lab_leader_df              <<- NULL    # no manual first leg
        label_segment_square       <<- FALSE   # straight ggrepel segment
        label_segment_square_shape <<- 1
        label_point_padding        <<- 0.15    # default gap from node
      } else if (identical(module_label_layout, "two_column_follow")) {
        # ===== two_column_follow: label at module's actual angle ==========
        # No equispacing -- each label sits at its module's REAL angular
        # position on the outer ellipse, so left-side modules get
        # left-side labels and right-side modules get right-side labels.
        # Leader has two segments:
        #   - first leg (manual geom_segment in the render code) from
        #     module centroid to an elbow on the network's bounding
        #     ellipse at the same theta_actual -- this is the radial
        #     "exit the network" stub
        #   - second leg drawn by ggrepel from label back to the elbow.
        # ggrepel force = 1 lets it slide overlapping labels (along the
        # tangent direction in practice) without breaking the leader,
        # because ggrepel always retargets its segment to the elbow.
        centroids <- ly1_1[["graph_ly_final"]] %>%
          dplyr::filter(.data[[group_by]] != "Others") %>%
          dplyr::group_by(.data[[group_by]]) %>%
          dplyr::summarise(mx = mean(x), my = mean(y), .groups = "drop")

        cx <- mean(xr)
        cy <- mean(yr)
        R_x_net <- (xr[2] - xr[1]) / 2
        R_y_net <- (yr[2] - yr[1]) / 2
        if (!is.finite(R_x_net) || R_x_net <= 0) R_x_net <- 1
        if (!is.finite(R_y_net) || R_y_net <= 0) R_y_net <- 1
        R_x_outer <- R_x_net * (1 + module_label_pad)
        R_y_outer <- R_y_net * (1 + module_label_pad)

        base_follow <- ly1_1[["graph_ly_final"]] %>%
          dplyr::distinct(.data[[group_by]], .keep_all = TRUE) %>%
          dplyr::filter(.data[[group_by]] != "Others") %>%
          dplyr::left_join(centroids, by = group_by) %>%
          dplyr::mutate(theta_actual = atan2(my - cy, mx - cx))

        # Partial equispacing of theta_target (closer to p2's intent):
        # sparse modules keep theta_target = theta_actual so their
        # labels sit exactly above/right/etc. of their modules;
        # clustered modules get pushed apart just enough to clear the
        # min angular gap so labels don't overlap. The L bend will be
        # visible only for clustered modules where theta_target
        # actually differs from theta_actual -- which is exactly where
        # an L is needed to distinguish neighbouring labels.
        theta_target_ord <- .partial_equispace(base_follow$theta_actual)

        lab_df <<- base_follow %>%
          dplyr::mutate(
            theta_target = theta_target_ord,
            # label sits on the outer ellipse at the equispaced
            # theta_target
            x_anchor = cx + R_x_outer * cos(theta_target),
            y_anchor = cy + R_y_outer * sin(theta_target),
            # elbow on the network's bounding ellipse at the module's
            # ACTUAL angle: first leg of the L goes straight radially
            # from the module centroid out to the network boundary.
            # Because theta_target != theta_actual (thanks to
            # equispacing), the second leg ggrepel draws -- from the
            # label back to this elbow -- is slanted, giving a clear L.
            elbow_x  = cx + R_x_net * cos(theta_actual),
            elbow_y  = cy + R_y_net * sin(theta_actual),
            # ggrepel's "point" = the elbow. ggrepel will draw the
            # second leg from the label back to this elbow.
            x        = elbow_x,
            y        = elbow_y,
            nudge_x  = x_anchor - elbow_x,
            nudge_y  = y_anchor - elbow_y,
            # hjust / vjust fan the text outward along theta_target
            hjust    = (1 - cos(theta_target)) / 2,
            vjust    = (1 - sin(theta_target)) / 2,
            .label_text = .wrap_label(module_label_fun(.data[[group_by]]))
          )

        # lab_leader_df is just a flag (re-using lab_df) so the render
        # code knows to draw the manual first leg via geom_segment from
        # the module centroid (mx, my) to the elbow (elbow_x, elbow_y).
        lab_leader_df <<- lab_df

        # plot_xlim matches two_column (left/right labels fit in the
        # 0.6 R_x_net side pad). plot_ylim must extend to the outer
        # ellipse so top/bottom label anchors don't sit outside the
        # plot panel -- two_column doesn't need this because its
        # labels never leave yr in the y direction. The theme's 20pt
        # plot.margin covers the remaining text-height overflow above
        # / below each anchor.
        plot_xlim   <<- c(xr[1] - pad, xr[2] + pad)
        plot_ylim   <<- c(cy - R_y_outer, cy + R_y_outer)
        # force = 0: labels stay exactly at the outer ellipse position
        # we computed. Using force = 1 here can push labels back INTO
        # the network when ggrepel resolves label-label overlaps, which
        # the user explicitly forbids. If labels overlap because too
        # many modules sit at similar angles, increase module_label_pad
        # so the outer ring has more tangential room.
        label_force                <<- 0
        label_segment_square       <<- FALSE   # ggrepel draws single line
        label_segment_square_shape <<- 1
        # * no padding around aes point: the aes IS the elbow shared
        # with the manual first leg, so ggrepel's segment must reach
        # it exactly or you see a visible gap at the L corner
        label_point_padding        <<- 0
      } else {
        # ===== label_circle: pure ggrepel + module's actual angle =========
        # Same "label at module's actual angle on the outer ellipse" as
        # two_column_follow, but the leader is drawn entirely by ggrepel
        # (no manual first leg). ggrepel's aes(x, y) is the module
        # centroid, nudge places the label initially at outer ellipse at
        # theta_actual, force = 1 lets ggrepel spread overlapping labels.
        # segment.square = TRUE (with squareShape = 0) makes ggrepel draw
        # an L-shape leader. Simpler code than two_column_follow but the
        # L bend can visually collapse when label and module sit on the
        # same radial. Requires ggrepel >= 0.9.4.
        centroids <- ly1_1[["graph_ly_final"]] %>%
          dplyr::filter(.data[[group_by]] != "Others") %>%
          dplyr::group_by(.data[[group_by]]) %>%
          dplyr::summarise(mx = mean(x), my = mean(y), .groups = "drop")

        cx <- mean(xr)
        cy <- mean(yr)
        R_x_net <- (xr[2] - xr[1]) / 2
        R_y_net <- (yr[2] - yr[1]) / 2
        if (!is.finite(R_x_net) || R_x_net <= 0) R_x_net <- 1
        if (!is.finite(R_y_net) || R_y_net <= 0) R_y_net <- 1
        R_x_outer <- R_x_net * (1 + module_label_pad)
        R_y_outer <- R_y_net * (1 + module_label_pad)

        base_follow <- ly1_1[["graph_ly_final"]] %>%
          dplyr::distinct(.data[[group_by]], .keep_all = TRUE) %>%
          dplyr::filter(.data[[group_by]] != "Others") %>%
          dplyr::left_join(centroids, by = group_by) %>%
          dplyr::mutate(theta_actual = atan2(my - cy, mx - cx))

        # Partial equispacing: sparse modules keep theta_target =
        # theta_actual, clustered modules get pushed apart just
        # enough to clear the min angular gap. See two_column_follow
        # for the algorithm rationale.
        theta_target_ord <- .partial_equispace(base_follow$theta_actual)

        lab_df <<- base_follow %>%
          dplyr::mutate(
            theta_target = theta_target_ord,
            x_anchor     = cx + R_x_outer * cos(theta_target),
            y_anchor     = cy + R_y_outer * sin(theta_target),
            # ggrepel's "point" = module centroid; nudge places the
            # label on the outer ellipse at the equispaced theta_target
            x        = mx,
            y        = my,
            nudge_x  = x_anchor - mx,
            nudge_y  = y_anchor - my,
            hjust    = (1 - cos(theta_target)) / 2,
            vjust    = (1 - sin(theta_target)) / 2,
            .label_text = .wrap_label(module_label_fun(.data[[group_by]]))
          )

        # plot_xlim matches two_column; plot_ylim must extend to the
        # outer ellipse so top/bottom label anchors fit inside the
        # panel (theme's 20pt margin covers the remaining text height).
        plot_xlim   <<- c(xr[1] - pad, xr[2] + pad)
        plot_ylim   <<- c(cy - R_y_outer, cy + R_y_outer)
        lab_leader_df              <<- NULL    # ggrepel draws everything
        # force = 0: same reason as two_column_follow -- ggrepel's
        # collision avoidance would otherwise pull labels back toward
        # their aes point (the module centroid, inside the network).
        # Keep labels exactly at the outer ellipse; if they overlap
        # because of clustered angles, bump label_outer_pad.
        label_force                <<- 0
        # segment.square = FALSE so ggrepel draws a single straight
        # slanted line from label to module. With segment.square = TRUE,
        # the L would visually collapse here because the label sits on
        # the module's radial line (label, network centre, module are
        # collinear -- the bend has no perpendicular component to show).
        # Using a single straight line makes label_circle visually
        # distinct from two_column_follow's right-angle L.
        label_segment_square       <<- FALSE
        label_segment_square_shape <<- 1       # unused when square=FALSE
        label_point_padding        <<- 0.15    # default gap from module
      }
      if (!is.factor(lab_df[[group_by]]) && !is.character(lab_df[[group_by]])) {
        label_levels <- .ggnv_class_order(lab_df[[group_by]])
        lab_df[[group_by]] <<- factor(as.character(lab_df[[group_by]]), levels = label_levels)
        if (!is.null(lab_leader_df)) {
          lab_leader_df[[group_by]] <<- factor(as.character(lab_leader_df[[group_by]]),
            levels = label_levels)
        }
      }
    }



    # Only the new positioned layouts take their regions from group_by.
    custom_regions <- layout %in% .ggnv_position_layouts && group_by != "Modularity"
    mask_by <- if (layout %in% .ggnv_position_layouts) group_by else "modularity3"
    mask_levels <- if (custom_regions) {
      .ggnv_class_order(ly1_1$graph_ly_final[[group_by]])
    } else levels(ly1_1$graph_ly_final$Modularity)

    .build_mask_table <- function(){
      maskTable <- generateMask_ggnetview(
        dims = ly1_1[["layout"]],
        clusters = ly1_1[["graph_obj"]] %>%
          tidygraph::activate(nodes) %>%
          tidygraph::as_tibble() %>%
          dplyr::pull(dplyr::all_of(mask_by)),
        q = module_outline_q,
        expand = module_outline_expand,
        bandwidth_scale = module_outline_bandwidth,
        method = module_outline_method, layout = layout
      )

      return(maskTable)
    }

    ####----Plot----####
    # base plot
    p1_1 <- ggplot2::ggplot()

    node_df <- ly1_1[["ggplot_data"]][[1]]
    edge_df <- ly1_1[["ggplot_data"]][[2]]

    # "column name or literal value" resolver shared by node_* / edge_* args:
    # a single string matching a column of `df` is an aesthetic mapping,
    # anything else is a constant.
    .is_mapped <- function(x, df) {
      is.character(x) && length(x) == 1L && !is.na(x) && x %in% colnames(df)
    }

    # ---- network outline (whole-network circle) -----------------------------
    if (isTRUE(network_outline) && nrow(node_df) > 0) {
      group_circle_df <- node_df %>%
        dplyr::mutate(.group_outer = 1L)
      circle_n_grp <- max(40, min(300, as.integer(round(8 * sqrt(nrow(group_circle_df))))))
      fill_grp <- if (is.null(network_outline_fill) || length(network_outline_fill) == 0L) NA else network_outline_fill[1L]
      alpha_grp <- if (is.na(fill_grp)) 1 else network_outline_fill_alpha
      p1_1 <- p1_1 +
        ggforce::geom_mark_circle(
          data = group_circle_df,
          mapping = ggplot2::aes(x = x, y = y, group = .group_outer),
          fill = fill_grp,
          alpha = alpha_grp,
          color = network_outline_color,
          linetype = network_outline_linetype,
          linewidth = network_outline_width,
          n = circle_n_grp,
          expand = grid::unit(network_outline_expand, "mm")
        )
    }

    # ---- edges ----------------------------------------------------------------
    edge_color_mapped    <- .is_mapped(edge_color, edge_df)
    edge_width_mapped    <- .is_mapped(edge_width, edge_df)
    edge_linetype_mapped <- .is_mapped(edge_linetype, edge_df)

    if (is.character(edge_color) && length(edge_color) != 1L) {
      stop("`edge_color` must be a single colour or a single edge column name.")
    }
    if (is.character(edge_width) && !edge_width_mapped) {
      stop("`edge_width` must be a single number or the name of a numeric edge column.")
    }
    if (edge_width_mapped && !is.numeric(edge_df[[edge_width]])) {
      stop("`edge_width = \"", edge_width, "\"` must refer to a numeric edge column.")
    }

    if (isTRUE(show_edges) && nrow(edge_df) > 0) {
      edge_aes <- list(x = quote(from_x), xend = quote(to_x),
                       y = quote(from_y), yend = quote(to_y))
      edge_params <- list(data = edge_df, alpha = edge_alpha)

      # colour
      edge_color_scale <- NULL
      if (edge_color_mapped) {
        edge_aes$colour <- rlang::sym(edge_color)
        edge_vals <- edge_df[[edge_color]]
        if (is.numeric(edge_vals)) {
          edge_color_scale <- ggplot2::scale_color_gradient(
            low = "#4393c3", high = "#d6604d", name = edge_color)
        } else if (!is.null(edge_color_values)) {
          edge_color_scale <- ggplot2::scale_color_manual(
            values = edge_color_values, name = edge_color)
        } else if (identical(edge_color, "corr_direction")) {
          edge_color_scale <- ggplot2::scale_color_manual(
            values = c("Positive" = "#d6604d", "Negative" = "#4393c3"),
            name = edge_color)
        } else {
          edge_color_scale <- scale_color_ggnetview(
            .ggnv_class_order(edge_vals), name = edge_color)
        }
      } else {
        edge_params$colour <- edge_color
      }

      # width
      edge_width_scale <- NULL
      if (edge_width_mapped) {
        edge_aes$linewidth <- rlang::sym(edge_width)
        edge_width_scale <- ggplot2::scale_linewidth(
          range = edge_width_range, name = edge_width,
          guide = ggplot2::guide_legend(ncol = 1, order = 5))
      } else {
        edge_params$linewidth <- edge_width
      }

      # linetype
      edge_linetype_scale <- NULL
      if (edge_linetype_mapped) {
        edge_aes$linetype <- if (is.numeric(edge_df[[edge_linetype]])) {
          call("factor", rlang::sym(edge_linetype))
        } else rlang::sym(edge_linetype)
        edge_linetype_scale <- ggplot2::scale_linetype(
          name = edge_linetype,
          guide = ggplot2::guide_legend(ncol = 1, order = 6))
      } else if (!is.null(edge_linetype)) {
        edge_params$linetype <- edge_linetype
      }

      edge_geom <- if (isTRUE(edge_curve)) ggplot2::geom_curve else ggplot2::geom_segment
      if (isTRUE(edge_curve)) edge_params$curvature <- edge_curvature

      edge_layer <- do.call(edge_geom,
                            c(list(mapping = ggplot2::aes(!!!edge_aes)), edge_params))

      p1_1 <- p1_1 +
        edge_layer +
        edge_color_scale +
        edge_width_scale +
        edge_linetype_scale +
        theme_ggnetview()
      # Edge colour and node colour are independent scales.
      if (edge_color_mapped) {
        p1_1 <- p1_1 + ggnewscale::new_scale_color()
      }
    }

    # ---- nodes ----------------------------------------------------------------
    node_fill_mapped  <- .is_mapped(node_fill, node_df)
    node_color_mapped <- .is_mapped(node_color, node_df)
    node_shape_mapped <- .is_mapped(node_shape, node_df)
    node_size_mapped  <- .is_mapped(node_size, node_df)

    if (is.character(node_shape) && !node_shape_mapped) {
      stop("`node_shape` must be a shape code or the name of a node column.")
    }
    if (is.character(node_size) && !node_size_mapped) {
      stop("`node_size` must be a single number or the name of a numeric node column.")
    }
    if (node_size_mapped && !is.numeric(node_df[[node_size]])) {
      stop("`node_size = \"", node_size, "\"` must refer to a numeric node column.")
    }
    if (is.character(node_fill) && length(node_fill) != 1L) {
      stop("`node_fill` must be a single colour or a single node column name.")
    }
    if (!is.null(node_color) && is.character(node_color) && length(node_color) != 1L) {
      stop("`node_color` must be NULL, a single colour or a single node column name.")
    }

    # Shapes 0-20 have no fill slot: route the fill mapping to `colour`.
    shape_has_fill <- node_shape_mapped || (is.numeric(node_shape) && all(node_shape %in% 21:25))
    fill_aes <- "fill"
    if (!shape_has_fill && node_fill_mapped) {
      if (node_color_mapped) {
        warning("`node_shape = ", node_shape, "` has no fill slot; `node_fill = \"",
                node_fill, "\"` is ignored because `node_color` is also mapped. ",
                "Use a fillable shape (21-25) to map both.", call. = FALSE)
        node_fill_mapped <- FALSE
      } else {
        fill_aes <- "colour"
        if (!is.null(node_color)) node_color <- NULL   # mapping wins over constant
      }
    }

    merge_point_legends <- node_shape_mapped && node_fill_mapped &&
      identical(node_shape, node_fill)
    same_fill_color_mapping <- node_color_mapped && node_fill_mapped &&
      identical(node_color, node_fill)

    # -- fill scale (or colour scale when routed) --
    fill_scale_points <- NULL
    if (node_fill_mapped) {
      fill_vals <- ly1_1[["graph_ly_final"]][[node_fill]]
      if (is.numeric(fill_vals)) {
        fill_scale_points <- if (fill_aes == "fill") {
          ggplot2::scale_fill_gradient(low = "#4393c3", high = "#d6604d", name = node_fill)
        } else {
          ggplot2::scale_color_gradient(low = "#4393c3", high = "#d6604d", name = node_fill)
        }
      } else {
        fill_classes <- .ggnv_class_order(fill_vals)
        if (!is.null(reference) && is.null(node_fill_values)) {
          # Keep category colours stable even when the first group is absent.
          base_classes <- if (identical(node_fill, reference$fill_field)) {
            reference$fill_classes
          } else .ggnv_class_order(reference$points[[node_fill]])
          fill_classes <- union(base_classes, fill_classes)
          node_fill_values <- get_palette(fill_classes)
          reference$fill_field <- node_fill
          reference$fill_classes <- fill_classes
        }
        fill_guide <- ggplot2::guide_legend(ncol = 1, order = 1)
        if (fill_aes == "fill") {
          fill_scale_points <- if (is.null(node_fill_values)) {
            scale_fill_ggnetview(fill_classes,
                                 breaks = fill_classes,
                                 labels = function(x) point_legend_label_fun(x, node_fill),
                                 guide = fill_guide)
          } else {
            ggplot2::scale_fill_manual(values = node_fill_values,
                                       breaks = fill_classes,
                                       labels = function(x) point_legend_label_fun(x, node_fill),
                                       guide = fill_guide)
          }
        } else {
          fill_scale_points <- if (is.null(node_fill_values)) {
            scale_color_ggnetview(fill_classes,
                                  breaks = fill_classes,
                                  labels = function(x) point_legend_label_fun(x, node_fill),
                                  guide = fill_guide)
          } else {
            ggplot2::scale_color_manual(values = node_fill_values,
                                        breaks = fill_classes,
                                        labels = function(x) point_legend_label_fun(x, node_fill),
                                        guide = fill_guide)
          }
        }
      }
    }

    # -- colour scale (node border) --
    color_scale_points <- NULL
    if (node_color_mapped) {
      color_values <- node_df[[node_color]]
      if (is.numeric(color_values)) {
        color_scale_points <- ggplot2::scale_color_gradient(
          low = "#4393c3",
          high = "#d6604d",
          name = node_color,
          guide = if (same_fill_color_mapping) "none" else "legend"
        )
      } else if (is.null(node_color_values)) {
        color_scale_points <- scale_color_ggnetview(
          .ggnv_class_order(color_values),
          labels = function(x) point_legend_label_fun(x, node_color),
          guide = if (same_fill_color_mapping) "none" else ggplot2::guide_legend(ncol = 1, order = 2)
        )
      } else {
        color_scale_points <- ggplot2::scale_color_manual(
          values = node_color_values,
          labels = function(x) point_legend_label_fun(x, node_color),
          guide = if (same_fill_color_mapping) "none" else ggplot2::guide_legend(ncol = 1, order = 2)
        )
      }
    }

    # -- shape scale --
    shape_scale_points <- NULL
    if (node_shape_mapped) {
      shape_classes <- .ggnv_class_order(ly1_1[["graph_ly_final"]][[node_shape]])
      shape_values <- rep(21:25, length.out = length(shape_classes))
      shape_scale_points <- ggplot2::scale_shape_manual(
        values = shape_values,
        breaks = shape_classes,
        labels = function(x) point_legend_label_fun(x, node_shape),
        guide = ggplot2::guide_legend(ncol = 1, order = if (merge_point_legends) 1 else 2)
      )
    }

    # -- size scale --
    size_scale_points <- NULL
    if (node_size_mapped) {
      size_scale_points <- ggplot2::scale_size(
        range = node_size_range, name = node_size,
        guide = ggplot2::guide_legend(ncol = 1, order = 3))
      if (!is.null(reference)) {
        limits <- .ggnv_reference_size(reference, node_size, node_df[[node_size]])
        if (!is.null(limits)) {
          size_scale_points$limits <- limits
          size_scale_points$oob <- scales::squish
        }
        reference$size_limits <- limits
      }
    }

    # -- legend key overrides --
    legend_shape <- if (node_shape_mapped) 21 else node_shape[1L]
    size_guide_points <- NULL
    if (node_size_mapped && isTRUE(node_stroke == 0)) {
      size_guide_points <- ggplot2::guides(
        size = ggplot2::guide_legend(
          ncol = 1,
          order = 3,
          override.aes = list(
            shape = legend_shape,
            fill = "grey70",
            colour = "grey70",
            stroke = 0.3
          )
        )
      )
    }
    fill_guide_points <- NULL
    if (node_fill_mapped && fill_aes == "fill" && !node_color_mapped && !merge_point_legends) {
      fill_guide_points <- ggplot2::guides(
        fill = ggplot2::guide_legend(
          ncol = 1,
          order = 1,
          override.aes = list(
            shape = legend_shape,
            colour = if (!is.null(node_color)) node_color else "grey40",
            stroke = node_stroke
          )
        )
      )
    }

    # -- point layer --
    pt_aes <- list(x = quote(x), y = quote(y))
    if (node_size_mapped)  pt_aes$size  <- rlang::sym(node_size)
    if (node_fill_mapped)  pt_aes[[fill_aes]] <- rlang::sym(node_fill)
    if (node_shape_mapped) pt_aes$shape <- if (is.numeric(node_df[[node_shape]])) {
      call("factor", rlang::sym(node_shape))
    } else rlang::sym(node_shape)
    if (node_color_mapped) pt_aes$colour <- rlang::sym(node_color)

    pt_params <- list(data = node_df, alpha = node_alpha, stroke = node_stroke)
    if (!node_shape_mapped) pt_params$shape <- node_shape
    if (!node_size_mapped)  pt_params$size  <- node_size
    if (!node_fill_mapped && !is.null(node_fill) && shape_has_fill) pt_params$fill <- node_fill
    if (!node_fill_mapped && !is.null(node_fill) && !shape_has_fill && is.null(node_color)) {
      pt_params$colour <- node_fill
    }
    if (!node_color_mapped && !is.null(node_color)) pt_params$colour <- node_color

    point_layer <- do.call(ggplot2::geom_point,
                           c(list(mapping = ggplot2::aes(!!!pt_aes)), pt_params))

    p1_1 <- p1_1 +
      point_layer +
      size_scale_points +
      # the module label / outline blocks below add their own coord_equal()
      (if (isFALSE(show_module_label) && isFALSE(module_outline)) {
        ggplot2::coord_fixed(clip = if (above_label || !is.null(frame)) "off" else "on")
      } else NULL) +
      theme_ggnetview() +
      fill_scale_points +
      color_scale_points +
      shape_scale_points +
      size_guide_points +
      fill_guide_points

    if (!is.null(frame) && !show_module_label) {
      p1_1 <- p1_1 + ggplot2::expand_limits(x = frame$x, y = frame$y)
    }
    if (column_frame && !show_module_label) {
      p1_1 <- p1_1 + ggplot2::expand_limits(x = range(ly1$x), y = range(ly1$y))
    }

    # Module labels / outlines are coloured by module with the node-fill
    # palette when `node_fill` is a module field; otherwise the default palette.
    module_palette <- if (node_fill_mapped && is_module_field(node_fill)) node_fill_values else NULL
    label_palette <- if (node_fill_mapped &&
      (isTRUE(node_fill == group_by) ||
       (is_module_field(node_fill) && is_module_field(group_by)))) node_fill_values else NULL

    if (custom_regions) module_palette <- label_palette

    # label = FALSE module_outline = FALSE
    if (isFALSE(show_module_label) & isFALSE(module_outline)) {
      p1_1 <- p1_1

    }

    # label = TRUE module_outline = FALSE
    if (isTRUE(show_module_label) & isFALSE(module_outline)) {

      .build_label_location()

      lab_classes <- .ggnv_class_order(lab_df[[group_by]])
      color_scale_lab <- if (is.null(label_palette)) scale_color_ggnetview(lab_classes, labels = module_label_fun) else ggplot2::scale_color_manual(values = label_palette, labels = module_label_fun)

      p1_1 <- p1_1 +
        ggnewscale::new_scale_color() +
        # First leg of the two-segment leader (two_column_follow only):
        # from module centroid (mx, my) to the elbow on the network
        # boundary (elbow_x, elbow_y). The second leg is drawn by
        # ggrepel (from label to elbow), so even if ggrepel pushes the
        # label to avoid overlap, the leader stays connected.
        (if (!is.null(lab_leader_df))
           ggplot2::geom_segment(
             data = lab_leader_df,
             mapping = ggplot2::aes(x = mx, y = my,
                                    xend = elbow_x, yend = elbow_y,
                                    color = .data[[group_by]]),
             linewidth = module_label_segment_width,
             alpha     = module_label_segment_alpha,
             lineend   = "round",
             show.legend = FALSE
           )
         else NULL) +
        ggrepel::geom_text_repel(data = lab_df,
                                 mapping = ggplot2::aes(x = x,
                                               y = y,
                                               label = .label_text,
                                               color = .data[[group_by]]),
                                 size = module_label_size,
                                 nudge_x = lab_df$nudge_x,
                                 nudge_y = lab_df$nudge_y,
                                 hjust   = lab_df$hjust,
                                 vjust   = lab_df$vjust,
                                 # ggrepel draws the second leg of the
                                 # two_column_follow leader (and the full
                                 # leader for two_column / label_circle).
                                 # min.segment.length = 0 forces it on.
                                 min.segment.length = 0,
                                 segment.size  = module_label_segment_width,
                                 segment.alpha = module_label_segment_alpha,
                                 # segment.square (>= ggrepel 0.9.4) is
                                 # TRUE only for label_circle so ggrepel
                                 # draws an L-shape there; FALSE elsewhere
                                 segment.square      = label_segment_square,
                                 segment.squareShape = label_segment_square_shape,
                                 max.overlaps = Inf,
                                 box.padding = 0.15,
                                 point.padding = label_point_padding,
                                 force = label_force,
                                 show.legend = FALSE
        ) +
        color_scale_lab +
        ggplot2::coord_equal(clip = "off",
                             xlim = plot_xlim,
                             ylim = plot_ylim) +
        theme_ggnetview()
    }

    # label = FALSE module_outline = TRUE
    if (isFALSE(show_module_label) & isTRUE(module_outline)) {

      maskTable <- .build_mask_table()

      maskTable <- maskTable %>% dplyr::mutate(cluster = factor(cluster, levels = mask_levels, ordered = TRUE))

      mask_classes <- .ggnv_class_order(maskTable$cluster)
      fill_scale_mask <- if (is.null(module_palette)) scale_fill_ggnetview(mask_classes, labels = module_label_fun) else ggplot2::scale_fill_manual(values = module_palette, labels = module_label_fun)
      color_scale_mask <- if (is.null(module_palette)) scale_color_ggnetview(mask_classes, labels = module_label_fun) else ggplot2::scale_color_manual(values = module_palette, labels = module_label_fun)

      p1_1 <- p1_1 +
        ggnewscale::new_scale_fill() +
        ggnewscale::new_scale_color() +
        ggplot2::geom_polygon(data=maskTable %>%
                                dplyr::filter(cluster != "Others"),
                              mapping = .ggnv_mask_aes(maskTable),
                              linewidth = module_outline_width,
                              linetype = module_outline_linetype,
                              alpha = module_outline_alpha,
                              show.legend = FALSE) +
        fill_scale_mask +
        color_scale_mask +
        ggplot2::coord_equal(clip = "off") +
        theme_ggnetview()
    }

    # label = TRUE module_outline = TRUE
    if (isTRUE(show_module_label) & isTRUE(module_outline)) {

      .build_label_location()
      maskTable <- .build_mask_table()

      maskTable <- maskTable %>% dplyr::mutate(cluster = factor(cluster, levels = mask_levels, ordered = TRUE))

      lab_classes_outer <- .ggnv_class_order(lab_df[[group_by]])
      mask_classes_outer <- .ggnv_class_order(maskTable$cluster)
      color_scale_lab_outer <- if (is.null(label_palette)) scale_color_ggnetview(lab_classes_outer, labels = module_label_fun) else ggplot2::scale_color_manual(values = label_palette, labels = module_label_fun)
      fill_scale_mask_outer <- if (is.null(module_palette)) scale_fill_ggnetview(mask_classes_outer, na_value = NA, labels = module_label_fun) else ggplot2::scale_fill_manual(values = module_palette, labels = module_label_fun)
      color_scale_mask_outer <- if (is.null(module_palette)) scale_color_ggnetview(mask_classes_outer, na_value = NA, labels = module_label_fun) else ggplot2::scale_color_manual(values = module_palette, labels = module_label_fun)

      p1_1 <- p1_1 +
        ggnewscale::new_scale_color() +
        # First leg of the two-segment leader (two_column_follow only):
        # from module centroid (mx, my) to the elbow on the network
        # boundary (elbow_x, elbow_y). The second leg is drawn by
        # ggrepel (from label to elbow), so even if ggrepel pushes the
        # label to avoid overlap, the leader stays connected.
        (if (!is.null(lab_leader_df))
           ggplot2::geom_segment(
             data = lab_leader_df,
             mapping = ggplot2::aes(x = mx, y = my,
                                    xend = elbow_x, yend = elbow_y,
                                    color = .data[[group_by]]),
             linewidth = module_label_segment_width,
             alpha     = module_label_segment_alpha,
             lineend   = "round",
             show.legend = FALSE
           )
         else NULL) +
        ggrepel::geom_text_repel(data = lab_df,
                                 mapping = ggplot2::aes(x = x,
                                               y = y,
                                               label = .label_text,
                                               color = .data[[group_by]]),
                                 size = module_label_size,
                                 nudge_x = lab_df$nudge_x,
                                 nudge_y = lab_df$nudge_y,
                                 hjust   = lab_df$hjust,
                                 vjust   = lab_df$vjust,
                                 # ggrepel draws the second leg of the
                                 # two_column_follow leader (and the full
                                 # leader for two_column / label_circle).
                                 # min.segment.length = 0 forces it on.
                                 min.segment.length = 0,
                                 segment.size  = module_label_segment_width,
                                 segment.alpha = module_label_segment_alpha,
                                 # segment.square (>= ggrepel 0.9.4) is
                                 # TRUE only for label_circle so ggrepel
                                 # draws an L-shape there; FALSE elsewhere
                                 segment.square      = label_segment_square,
                                 segment.squareShape = label_segment_square_shape,
                                 max.overlaps = Inf,
                                 box.padding = 0.15,
                                 point.padding = label_point_padding,
                                 force = label_force,
                                 show.legend = FALSE
        ) +
        color_scale_lab_outer +
        ggnewscale::new_scale_fill() +
        ggnewscale::new_scale_color() +
        ggplot2::geom_polygon(data= maskTable %>% dplyr::filter(cluster != "Others"),
                              mapping = .ggnv_mask_aes(maskTable),
                              linewidth = module_outline_width,
                              linetype = module_outline_linetype,
                              alpha = module_outline_alpha,
                              show.legend = FALSE) +
        fill_scale_mask_outer +
        color_scale_mask_outer +
        ggplot2::coord_equal(clip = "off",
                             xlim = plot_xlim,
                             ylim = plot_ylim) +
        theme_ggnetview()
    }

    if (above_label) {
      titles <- .ggnv_above_labels(node_df, group_by, module_label_pad,
                                   module_label_fun, module_label_wrap)
      if (nrow(titles)) {
        label_scale <- if (is.null(label_palette)) {
          scale_color_ggnetview(.ggnv_class_order(node_df[[group_by]]))
        } else ggplot2::scale_color_manual(values = label_palette)
        p1_1 <- p1_1 + ggnewscale::new_scale_color() +
          ggplot2::geom_label(data = titles,
            mapping = ggplot2::aes(x = x, y = y, label = .label_text, colour = .data[[group_by]]),
            size = module_label_size, family = node_label_family, fontface = "bold",
            fill = "white", linewidth = 0.2, show.legend = FALSE) + label_scale
      }
    }

    # add point labels after module boundary/text layers
    if (!is.null(node_label)) {
      p1_1 <- p1_1 + .ggnv_node_label_layer(
        node_df, node_label, group_by, node_label_size, node_label_size_range,
        node_label_family, node_label_check_overlap)
    }

    if (isTRUE(show_sign_stats)) {
      gglabel = paste0("Node = ", stat_graph$node, "\n",
                       "Edge = ", stat_graph$edge, "\n",
                       "Positive = ", stat_graph$position_edge, "\n",
                       "Negative = ", stat_graph$negative_edge)
    }else{
      gglabel = paste0("Node = ", stat_graph$node, "\n",
                       "Edge = ", stat_graph$edge, "\n")
    }

    p1_1 <- p1_1 +
      ggplot2::ggtitle(label = gglabel) +
      ggplot2::theme(
        legend.box = "horizontal",
        legend.box.just = "left"
      )

  }

  if (!is.null(reference)) {
    # The full panel already includes ggplot's expansion. Bare tables supply
    # unexpanded coordinate ranges. In either case a subset cannot zoom in.
    bounds <- if (is.null(reference$panel)) reference$extent else reference$panel
    p1_1$coordinates <- ggplot2::coord_fixed(
      xlim = bounds$x, ylim = bounds$y, expand = is.null(reference$panel),
      clip = p1_1$coordinates$clip
    )
  }

  capture <- if (auto_overlap && isTRUE(return_layout)) new.env(parent = emptyenv())
  if (auto_overlap) {
    p1_1 <- .ggnv_auto_overlap(
      p1_1, overlap_padding, layout, module_strength, group_by,
      mask = list(q = module_outline_q, expand = module_outline_expand,
                  bandwidth_scale = module_outline_bandwidth, method = module_outline_method),
      mask_by = mask_by, capture = capture
    )
  }
  if (isTRUE(return_layout) && exists("ly1_1", inherits = FALSE) &&
      !is.null(ly1_1$graph_ly_final) && "Modularity" %in% colnames(ly1_1$graph_ly_final)) {
    layout_data <- list(
      graph_ly_final = ly1_1$graph_ly_final,
      graph_obj = ly1_1$graph_obj,
      ggplot_data = ly1_1$ggplot_data,
      module_centroids = .ggnv_module_centroids(ly1_1$graph_ly_final)
    )
    attr(layout_data, "ggnv_settings") <- list(
      layout = layout, group_by = group_by, node_label = node_label,
      node_label_size = node_label_size, node_label_size_range = node_label_size_range,
      node_label_family = node_label_family, node_label_check_overlap = node_label_check_overlap,
      node_label_check_overlap_explicit = !missing(node_label_check_overlap),
      auto_overlap = auto_overlap, capture = capture, overlap_span_mm = overlap_span_mm,
      before_display = before_display, scale_radius = if (rescale) scale_radius,
      overlap_padding = overlap_padding, node_size = node_size, node_size_range = node_size_range,
      node_stroke = node_stroke, module_strength = module_strength
    )
    if (!is.null(reference)) {
      # Do not retain the source graph or its per-node data in a new result.
      reference$points <- NULL
      reference$size_field <- node_size
      reference$size_range <- node_size_range
      attr(layout_data, "ggnv_reference") <- reference
    }
    return(list(plot = p1_1, layout_data = layout_data))
  }

  return(p1_1)
}
