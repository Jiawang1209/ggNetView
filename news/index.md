# Changelog

## ggNetView 0.5.0

### Network comparisons and node removal

- Compare named graphs with
  [`get_network_overlap()`](https://jiawang1209.github.io/ggNetView/reference/get_network_overlap.md),
  [`get_network_rewiring()`](https://jiawang1209.github.io/ggNetView/reference/get_network_rewiring.md),
  [`get_module_preservation()`](https://jiawang1209.github.io/ggNetView/reference/get_module_preservation.md)
  and
  [`get_node_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/get_node_role_transition.md).
  Plot role transitions with
  [`ggnetview_role_transition()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_role_transition.md).
- Use `strategy = "group"` and `group_by` in
  [`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md)
  to remove one category at a time. Graph lists, matched nulls, adaptive
  targeting and survivor graphs are optional. Compare losses with
  [`ggnetview_perturbation_heatmap()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_perturbation_heatmap.md),
  evaluate individual nodes with
  [`get_node_robustness()`](https://jiawang1209.github.io/ggNetView/reference/get_node_robustness.md)
  and summarize progressive attacks with
  [`get_network_critical_point()`](https://jiawang1209.github.io/ggNetView/reference/get_network_critical_point.md).
- Both differential analysis functions now support multi-group range
  tests, planned contrasts and restricted permutations. Use `block` for
  exchangeability blocks and `paired = TRUE` for complete matched data.
  See
  [`vignette("network-turnover", package = "ggNetView")`](https://jiawang1209.github.io/ggNetView/articles/network-turnover.md).

### Stability, differential analysis and common coordinates

- Set `keep_stats = TRUE` in the four matrix builders to retain sample
  counts, raw and adjusted p-values and the settings used to build the
  network. Retrieve them with
  [`get_info_from_graph()`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md).
  Default outputs keep their previous columns. SPIEC-EASI has no
  pairwise p-values.
- Use
  [`get_network_sensitivity()`](https://jiawang1209.github.io/ggNetView/reference/get_network_sensitivity.md)
  to scan correlation thresholds and
  [`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md)
  to refit networks on resampled columns. Plot either result with
  [`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md).
- Compare two independent groups with
  [`get_differential_network()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_network.md).
  [`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md)
  displays group correlations, bootstrap intervals or a network of
  changes.
- Set `topology = TRUE` in
  [`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md)
  to retain all 24 target metrics for the reference network and every
  draw. Control inner removal simulations independently with
  `topology.bootstrap` and plot empirical ranges with
  `ggnetview_stability(metric = "topology")`.
- Use
  [`get_differential_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_topology.md)
  to test whole-network differences by permuting sample labels and
  rebuilding both networks. Edge filtering and adjustment of topology P
  values are separate. Plot selected metrics with
  [`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md).
- To compare networks in the same frame, pass a saved
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  result or a table of node names and coordinates to `layout_reference`.
  Each network retains its own edges and node attributes.

### Layouts and density maps

- Use `layout = "multipartite_linear"` to align groups in columns,
  `"circular_modules_centered"` to surround a chosen module with its
  peers, and `"core_periphery"` to place high-ranking nodes near the
  centre. Both
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  and
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  accept these layouts.
- Use
  [`ggnetview_density()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_density.md)
  to draw a weighted Gaussian density map from saved positions or a
  graph. With `return_layout = TRUE`, the result includes the plotted
  grid and the coordinates used. Saved networks retain their grouping,
  node labels and last drawn positions after automatic node separation.
  Supply network styles to overlay layers.
- The three grouped layouts use `group_by` for visibility and outlines,
  include small groups in module boundaries and support local degree
  ordering with `layout_module = "order"`.
- In
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md),
  use `module_label_layout = "above"` for local titles. Both network and
  density plots accept a numeric column name for `node_label_size` and
  can suppress overlapping text at draw time.

## ggNetView 0.4.0

### ForceAtlas2 and node spacing

- [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  and
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  now support `layout = "forceatlas2"` with optional module attraction
  and LinLog mode. The existing `gephi` layout still produces concentric
  rings.
- All 65 layouts support module attraction, shrink, jitter and node
  separation. Set `module_strength` to draw members of an existing group
  together. Multirings and circular dendrograms contract along arcs.
  Existing calls keep their argument order, layout defaults and
  iteration limits.
- With `prevent_overlap = TRUE` each redraw now uses the physical panel
  size and the plotted node sizes. Reuse the same plot across window
  sizes and
  [`ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
  exports. The default remains `prevent_overlap = FALSE`. With automatic
  spacing, `return_layout = TRUE` supplies the coordinates before
  drawing. Set a numeric `overlap_span_mm` for fixed coordinates.

## ggNetView 0.3.0

### Two-matrix and multi-matrix networks

- [`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md),
  [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md)
  and
  [`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md)
  keep their original positional arguments and default to unfiltered
  Pearson correlations between matrices. Set `r.threshold` and
  `p.threshold` independently to filter edges. Use `edge_scope = "all"`
  to include pairs within each matrix.
- The three functions now accept the single-matrix inference methods and
  allow a different `transfrom.method` per matrix. The `proc` adjustment
  covers unique pairs in the selected scope before filtering. SPIEC-EASI
  uses its own model selection and provides no pairwise p-values.
- Nodes record `matrix_source`. Edges record `p_value` and `p_adjusted`.
  These fields are also available through
  [`get_info_from_graph()`](https://jiawang1209.github.io/ggNetView/reference/get_info_from_graph.md).

### Network construction, analysis and plotting fixes

- Both two-matrix builders report conflicting feature IDs before joining
  nodes. Give the two sets of row names distinct prefixes and update the
  annotation IDs to match. Named extra matrices keep their original
  feature IDs. Sample names such as `sum` and `ID` work in single and
  grouped inputs.
- SPIEC-EASI MB retains the sign of equal negative coefficients. SparCC
  excludes the two directions of the same pair when several maxima tie.
- Serial and parallel topology use the same strict `p < p.threshold`
  rule as network construction. Directed perturbation curves use the
  same weighted projection for modularity as static topology.
- Ordered partition layouts keep nodes in their assigned modules.
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  applies its seed locally, including for supplied graphs. Module
  heatmaps accept a plain `tbl_graph` with `name` and any documented
  module column.

### Confirmed function and parameter audit fixes

Public signatures, declared defaults and legacy plotting aliases are
retained. The following corrections intentionally change affected
erroneous results:

- Environmental heatmap significance uses the historical raw p-value
  policy consistently in every orientation. Block-specific link
  endpoints prevent duplicate or misplaced connections when selectors
  overlap. Triple heatmaps align explicit sample IDs and reject
  ambiguous or mismatched IDs.
- Default IVI explicitly ignores edge weights. Directed influence and
  press responses follow source-to-target arcs; explicit community
  matrices retain responding rows and pressed columns. Directed natural
  connectivity uses an unweighted undirected union projection, and
  topology modularity uses an undirected strength projection. Random
  comparison graphs retain the target graph’s directedness.
- Sample-parallel topology retains the serial caller’s RNG kind for
  seeded per-sample analysis. Zero bootstrap performs no robustness or
  null draws; undefined estimates are missing. Empty correlation
  selections retain computable static topology. Sequential future
  limits/options are scoped and restored. Zi-Pi scores stay attached to
  the authoritative node IDs.
- Multi-network plots retain nonzero centered variables. Layout edge
  endpoints resolve graph vertex identities before joining coordinates,
  including after node sorting. Rectangle rings cover all four sides;
  logical `scale = FALSE` no longer collapses star layouts. Ring
  constructors reject nonpositive or noninteger `node_add` before
  iteration.
- Directed module adjacency, unweighted supplied-module graphs, extra
  edge metadata, active-table-independent node utilities and empty graph
  inspection work as documented. Conflicting optional annotation columns
  receive a unique `_annotation` suffix. STRING factor scores convert
  through their values; named TOM matrices retain feature identity.
  Absent consensus edges never count as votes, and correlation builders
  consistently require `p < p.threshold` at the exact boundary. Nonzero
  top-K ties remain included.
- Custom node fills, visual grouping, numeric style mappings, numeric
  group labels, single-node groups, optional jitter/scaling branches,
  explicit module ordering and magnified custom palettes work without
  changing their call syntax. Module heatmaps honor explicit network
  styles while retaining their historical default rendering. Internal
  module summaries honor `exclude_others = FALSE`. Mapped edge colours
  are no longer overridden by a NULL constant. Geometry updates preserve
  annotation names such as `name`, `x`, `id`, `Group`, `scale_v` and
  `xmid`; conflicts with generated endpoint fields receive a unique
  `_edge` suffix in the plotting data.
- SparCC and SPIEC inputs reject missing, nonfinite or negative values
  before native computation. Materially invalid covariance/precision
  estimates report backend/lambda diagnostics rather than returning
  plausible asymmetric matrices. Unsupported B-StARS is rejected
  explicitly; the reserved `lambda.log` no-op is documented, and
  full-name `lambda` is forwarded instead of being swallowed by partial
  argument matching. Valid backend estimates are not replaced or
  averaged.
- Invalid Mantel distance names report an error while data-dependent
  undefined distances retain their missing-result policy. RMT diagnoses
  undefined correlations before scanning and reports only thresholds
  actually scored. Export size/default documentation is synchronized
  with the released API.

Pre-merge compatibility review also preserves character-ID WGCNA edge
matrices and numeric text weights, and reads factor weights through
their displayed values. Magnified module palettes no longer reuse
unrelated node-attribute palettes. Custom grouped labels keep their
colours when module outlines are enabled. Module heatmap appearance
overrides retain the wrapper’s historical outline defaults, drawing
order and hidden module-fill legends.

### Compatibility-preserving bug fixes

Existing exported function signatures, argument defaults, legacy
plotting aliases and return keys are unchanged. Genuine numerical errors
are corrected by default; analyses using the affected paths can
therefore produce different numbers and should be recalculated.

- Double-matrix builders align named sample columns; the multi-matrix
  builder retains each undirected cross-block correlation once instead
  of summing it with its symmetric duplicate. Nonzero centered variables
  are no longer removed merely because their row sum is zero.
- SparCC builders and both topology implementations now apply the
  requested `proc` p-value adjustment.
  [`get_graph_adjacency()`](https://jiawang1209.github.io/ggNetView/reference/get_graph_adjacency.md)
  exports documented edge weights and reads node identifiers
  independently of the active graph table. The igraph builder separates
  signed correlations from magnitude strengths; tied nonzero consensus
  ranks no longer erase an entire consensus network.
- `get_node_centrality(weighted = FALSE)` explicitly ignores edge
  weights. Weighted shortest paths use reciprocal strength; Eigenvector,
  PageRank and HITS use strength directly. Topology and
  structural-attack path summaries use unweighted distances
  consistently. Binary natural connectivity is unchanged.
- RMT scoring handles constant, missing and single-point components
  without losing its chosen threshold. Perturbation `R_index` is the
  trapezoidal area over observed removal fractions, rather than an
  unweighted average of grid values; requested fractions are retained
  when node-removal counts round to zero. Partial-grid areas are not
  extrapolated or normalized.
- Mantel block selectors work without list names, and partial Mantel
  works with `na_omit = FALSE`.
  [`mantel_pairwise()`](https://jiawang1209.github.io/ggNetView/reference/mantel_utils.md)
  now honors its declared `alternative`, including the default
  `"two.sided"`; this intentionally corrects p-values that previously
  always used vegan’s greater tail. The block-based helpers retain their
  existing greater-tail convention.
- Press matrices align matching node labels before diagonal removal.
  SparCC p-value computation retains matrix dimensions for `R = 1` while
  leaving seeded default-replicate calculations unchanged.
- GO dendrograms and pie-builder inputs without module metadata bypass
  module-specific layout code. Previously working annotated pie inputs
  retain their preparation order and RNG advancement. Named directed
  trees receive missing display attributes; existing annotated
  dendrogram styling and ordinary network plot layers/coordinates are
  retained. Specialized plots now honor the documented `return_layout`
  list contract.
- Pre-merge compatibility review preserves arbitrary numeric composition
  column names (including `Strength`, `Segree` and `node_size`) and
  logical pie components. Named scalar layout/grouping parameters and
  factor pie grouping values retain their original dispatch behavior.

### New features

- [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  still leaves module outlines off by default. With
  `module_outline = TRUE`, the default
  `module_outline_method = "spline"` restores the rounded outlines used
  through ggNetView 0.2.0. Select `"kde"` for the density contours used
  in 0.2.1. Both methods use `module_outline_q`. Only `"kde"` uses
  `module_outline_bandwidth`.
- Set `module_outline_method = "mascarade"` to compute module boundaries
  jointly with
  [`mascarade::generateMask()`](https://alserglab.github.io/mascarade/reference/generateMask.html).
  The package now requires `mascarade` (\>= 0.3.2). Separate regions and
  holes are preserved. A convex hull is used when an eligible module has
  no density contour and a hull can be drawn. This method ignores
  `module_outline_q` and `module_outline_bandwidth`. All three methods
  use `module_outline_expand` to scale each polygon about its centroid.
- [`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
  and
  [`ggnetview_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_subgraph.md)
  also default to `"spline"` for module polygons.
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  keeps its default circles and uses `"spline"` when
  `module_outline = "manual"` unless another method is selected.
  `network_outline` is unchanged.

## ggNetView 0.2.1

### New features

- [`gglink_heatmap_triple()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmap_triple.md)
  gains `cor.method`, `cor.use`, `env_p_adjust`, `link_p_adjust` and
  `sig_breaks`. The correlation step was previously a fixed
  [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html)
  call with no way to switch to Spearman/Kendall, control missing-value
  handling, apply a multiple-testing correction, or move the
  significance cut points. All defaults reproduce the previous output
  exactly. `cor.method` / `cor.use` use the same vocabulary as
  [`gglink_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmaps.md),
  but `cor.use` defaults to `"pairwise"` (what
  [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html)
  itself uses and what this plot has always done) rather than that
  function’s `"everything"`. Note that
  [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html)
  reports **raw** p-values in `$p` for the two-matrix call whatever its
  `adjust` argument says, so its `"holm"` default never reached the
  plot; `link_p_adjust` reads `$p.adj` instead and therefore actually
  takes effect.

### Bug fixes

- `ggNetView_multi_link(drop_others = TRUE)` no longer changes which
  modules are linked across networks. Previously the `"Others"` nodes
  were removed from each graph *before* `compare_modules_by_overlap()`
  ran, so the hypergeometric test was re-run on a drastically smaller
  universe (e.g. 537 -\> 81 shared nodes for one group pair). Because
  module membership is computed per group, a node that is a core member
  of a module in group A but falls into `"Others"` in group B was
  dropped from both, shrinking every real module and flipping module
  pairs in and out of significance – one example dataset went from 16
  module links to 8, keeping only 5 of the original pairs. The
  module-overlap comparison now always runs on the complete network,
  making `drop_others` a display-only switch: the cross-group module
  links are identical for `TRUE` and `FALSE`, and only the plotted nodes
  differ.

- [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  now excludes the `"Others"` bucket from cross-group module links
  unconditionally. The previous filter
  (`modA != "Others" | modB != "Others"`) only removed the
  `Others`-to-`Others` pair and would have drawn a link into `"Others"`
  – which is a display bucket for every module ranked below
  `top_modules`, not a community, and is not given a module outline –
  had such a pair ever reached significance.

- [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
  no longer aborts on large networks with “The total size of the globals
  exported … exceeds the maximum allowed size of 500.00 MiB”. Since
  0.2.0 the null-model loop runs through
  [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
  under an explicit sequential plan, and its closures capture the
  abundance matrix and the filtered adjacency, so future’s globals
  accounting can measure gigabytes even though nothing is transferred
  under a sequential plan. The ceiling is raised for the duration of the
  call and the caller’s `future.globals.maxSize` option is restored on
  exit, matching
  [`get_network_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology_parallel.md).

- [`gglink_heatmap_triple()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmap_triple.md)
  no longer prints “Coordinate system already present. Adding new
  coordinate system, which will replace the existing one.” The plot
  chain added
  [`coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
  and later
  [`coord_equal()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html),
  and the second silently replaced the first. The redundant
  [`coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
  is dropped; the built plot is unchanged (all 11 layers are `all.equal`
  to the previous output).

## ggNetView 0.2.0

### Argument renaming in `ggNetView()` (lifecycle-managed)

The plotting arguments of
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
now follow a tidyverse-style `element_property` naming scheme. **Every
old name keeps working** and emits a `lifecycle` deprecation warning
pointing to the new name; old names will be removed in a future major
release.

| Old | New |
|----|----|
| `fill.by` / `color.by` / `shape` | `node_fill` / `node_color` / `node_shape` |
| `pointsize` / `pointalpha` / `pointstroke` | `node_size_range` / `node_alpha` / `node_stroke` |
| `fill` / `color` | `node_fill_values` / `node_color_values` (+ `edge_color_values`) |
| `jitter` / `jitter_sd` | `node_jitter` / `node_jitter_sd` |
| `pointlabel` / `pointlabelsize` | `node_label` / `node_label_size` |
| `plot_line` | `show_edges` |
| `linecolor` / `mapping_line` | `edge_color` (`mapping_line = TRUE` -\> `edge_color = "corr_direction"`) |
| `linealpha` / `curve` / `curvature` | `edge_alpha` / `edge_curve` / `edge_curvature` |
| `label` / `labelsize` / `labelsegmentsize` / `labelsegmentalpha` | `module_label` / `module_label_size` / `module_label_segment_width` / `module_label_segment_alpha` |
| `label_layout` / `label_wrap_width` / `label_outer_pad` | `module_label_layout` / `module_label_wrap` / `module_label_pad` |
| `add_outer` / `q_outer` / `expand_outer` / `bandwidth_scale` | `module_outline` / `module_outline_q` / `module_outline_expand` / `module_outline_bandwidth` |
| `outerwidth` / `outerlinetype` / `outeralpha` | `module_outline_width` / `module_outline_linetype` / `module_outline_alpha` |
| `add_group_outer*` | `network_outline*` (`add_group_outer_linewidth` -\> `network_outline_width`) |
| `layout.module` / `group.by` | `layout_module` / `group_by` |
| `remove` / `dropOthers` | `hide_others` / `drop_others` |
| `ring_n` / `nodelabsize` | removed (they had no effect) |

[`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
follows the same scheme (old names kept as deprecated aliases), plus:
`inner_curve*` -\> `edge_curve*`, `link_linewidth_*` -\> `link_width_*`,
`link_linealpha_*` -\> `link_alpha_*`, `label_offset` / `label_size` -\>
`group_label_offset` / `group_label_size`, `mapping_line` / `linecolor`
-\> `edge_color` (+ new `edge_color_values`), `fill` / `color` -\>
`node_fill_values` / `node_color_values`.

The same renaming applies to arguments forwarded through `...` /
`full_args` / `sub_args` in
[`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md),
[`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
and
[`ggnetview_subgraph()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_subgraph.md)
(`ggnetview_subgraph(sub_pointsize)` -\> `sub_node_size_range`;
`ggnetview_modularity_heatmaps(layout.module)` -\> `layout_module`).
[`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md)
now forwards plotting arguments via `...` instead of mirroring the full
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
signature.

### New features

- `node_fill`, `node_color`, `node_shape`, `node_size`, `edge_color`,
  `edge_width` and `edge_linetype` accept **either a column name
  (mapping) or a literal value (constant)**.
- `edge_width` can map a numeric edge attribute (e.g. `"weight"`) to
  line width (`edge_width_range` controls the range); `edge_linetype`
  can be mapped or fixed.
- `node_size` can map any numeric node column (default `"Degree"`) or be
  a fixed size.
- Solid point shapes (0-20) now work with a mapped `node_fill`: the
  mapping is routed to the colour aesthetic and the legend uses the real
  shape (previously the nodes and the legend rendered grey).
- Node and edge colour palettes are separate (`node_color_values` vs
  `edge_color_values`); the old shared `color` is split automatically.
- [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)
  no longer emits “Coordinate system already present” when module labels
  / outlines are drawn.

### Bug fixes

- Multiple-testing correction (`proc`) in the graph builders is now
  applied to the unique off-diagonal tests only. The whole n x n p-value
  matrix used to be handed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), so the n
  diagonal self-correlations (r = 1, p = 0 for
  [`WGCNA::corAndPvalue()`](https://rdrr.io/pkg/WGCNA/man/corAndPvalue.html)
  and
  [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html))
  took the lowest n ranks and pushed every real p-value’s rank back by
  n, shrinking its adjusted value by a factor of `2i / (n + 2i)`. The
  declared level was therefore looser than the level actually applied –
  on `otu_rare_relative` the effective raw-p cutoff was 1.3-3.0x too
  permissive – and on pure noise the number of false edges grew with the
  number of taxa (1.0 / 3.0 / 5.6 at 50 / 100 / 200 taxa), which a
  correct FDR must not do. Separately,
  [`psych::corr.test()`](https://rdrr.io/pkg/psych/man/corr.test.html)
  returns raw p-values below the diagonal and Holm-adjusted ones above
  it, so `method = "cor"` was correcting twice; it is now called with
  `adjust = "none"` and corrected exactly once. **Networks built with
  `proc != "none"` therefore keep fewer edges than in 0.1.0**, and
  `method = "cor"` and `method = "WGCNA"` now build identical networks –
  as they must, since both compute the same Pearson r and p; they
  differed (785 vs 654 edges) before, which was itself proof of the
  defect. [`Hmisc::rcorr()`](https://rdrr.io/pkg/Hmisc/man/rcorr.html)
  was unaffected under BH (its diagonal is `NA`).
  [`build_graph_from_multi_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_multi_mat.md)
  and `cor_test2()` no longer mix raw and Holm-adjusted values for the
  same pair.

- Functions with a `seed` argument no longer leak
  [`set.seed()`](https://rdrr.io/r/base/Random.html) into the caller’s
  session. Every entry point called a bare `set.seed(seed)`, which
  permanently replaced the state of the user’s random number generator:
  an analysis that interleaved ggNetView calls with the user’s own
  random draws was not reproducible from the user’s own
  [`set.seed()`](https://rdrr.io/r/base/Random.html). The seed is now
  set for the duration of the call only, and the caller’s RNG kind and
  state are restored on exit, including when the call exits via an
  error. Numerical results are unchanged; only the leak is removed.

- [`get_network_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology.md)
  and
  [`get_network_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_network_topology_parallel.md)
  now draw the same random-network baseline. The serial function drew
  its Erdos-Renyi null models from the global Mersenne-Twister stream
  while `parallel = TRUE` drew from independent L’Ecuyer-CMRG streams,
  so `parallel` – a performance switch – silently changed the reported
  science (with `seed = 1115`, `Transitivity_global` 0.0693 vs 0.0582
  and `Modularity` 0.3794 vs 0.3701 on the same data). Both paths now
  route through `future.apply::future_lapply(future.seed = TRUE)` under
  an explicit plan, so the serial function, `parallel = FALSE`, and any
  number of workers agree bit-for-bit.

- The module-adjacency layout no longer fails with the opaque error
  “Columns `x` and `y` don’t exist”.
  [`FNN::get.knn()`](https://rdrr.io/pkg/FNN/man/get.knn.html) does not
  error when `k >= nrow(xy)` – it warns and returns out-of-range
  indices, which left the slot-adjacency graph corrupt and region
  growing with nothing to place. `k` is now clamped to the number of
  available neighbours and the degenerate 0/1-slot case is handled
  directly. A graph left with no nodes (every edge removed by the
  correlation or p-value thresholds, a legitimate outcome for a small
  sub-network) now fails early with a message that names the cause and
  the remedy.

- [`get_sample_subgraph_topology_parallel()`](https://jiawang1209.github.io/ggNetView/reference/get_sample_subgraph_topology_parallel.md)
  no longer registers a global `progressr` handler (which errored with
  “should not be called with handlers on the stack” whenever the
  function was invoked inside
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) /
  [`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html),
  e.g. from testthat or user pipelines) and no longer permanently
  overwrites the caller’s
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  in the `parallel = FALSE` branch. Progress display is unchanged
  ([`progressr::with_progress()`](https://progressr.futureverse.org/reference/with_progress.html)).

- [`gglink_heatmap_triple()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmap_triple.md):
  hub anchor coordinates became `NA` whenever
  `ncol(Experiment) > ceiling(ncol(Environment)/2)`, silently dropping
  every hub node and hub link segment from the figure. Anchors are now
  generated for any number of Experiment variables (values in the
  previously working range are unchanged). The function also gained
  input hardening: `edge$weight` defaults to 1, `node$annotation` is
  derived automatically (Experiment/Environment), hub nodes default to
  the Experiment variables with automatic ordering, and mismatched hub
  counts give an informative error.

### Dependencies

- New import: `lifecycle`.

### Other breaking changes (accumulated since 0.1.0)

- The module outer boundary drawn by `ggNetView(add_outer = TRUE)` is
  now computed via 2D kernel density estimation followed by a
  Highest-Density-Region (HDR) contour, replacing the previous
  polar-quantile / radial-spline algorithm. The user-facing parameters
  `q_outer` and `expand_outer` are kept, but their meaning has been
  reinterpreted in HDR terms (see
  [`?ggNetView`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md)).
  Visual results from `add_outer = TRUE` therefore differ from prior
  versions; in particular, sparse satellite / outlier nodes will now
  generally fall outside the contour rather than dragging the boundary
  toward themselves.
- `generateMask_ggnetview()` now returns an additional `polygon_id`
  column to support clusters whose HDR contour has multiple disconnected
  components. Downstream
  [`geom_polygon()`](https://ggplot2.tidyverse.org/reference/geom_polygon.html)
  aesthetics in
  [`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md),
  [`ggnetview_modularity_heatmaps()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_modularity_heatmaps.md)
  and
  [`ggNetView_multi_link()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi_link.md)
  were updated accordingly. Custom callers reusing the mask table should
  switch `group = cluster` to
  `group = interaction(cluster, polygon_id)`.
- The multipartite layout family (`create_layout_tripartite_*`,
  `create_layout_quadripartite_*`,
  `create_layout_cross_quadripartite_*`, `create_layout_pentapartite_*`)
  now requires the graph to have exactly 3 / 4 / 5 modules and raises an
  error otherwise. The previous behaviour silently truncated the layout
  to the first N modules while leaving the remaining nodes in the graph,
  which produced row-count mismatches in downstream `bind_cols()` calls.
  Filter `graph_obj` to the expected number of modules before calling
  these layouts.
- [`build_graph_from_igraph()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_igraph.md)
  now raises an error when an explicit `module_attr` is supplied but is
  not present on the graph, instead of silently falling back to
  community detection.
- [`trans_adjacency_matrix_to_df()`](https://jiawang1209.github.io/ggNetView/reference/trans_adjacency_matrix_to_df.md)
  now returns a `from`, `to`, `weight` data frame (previously the
  `weight` column was silently dropped even though the graph was built
  with `weighted = TRUE`).

### Bug fixes

- `create_layout_bipartite_layout()` and
  `create_layout_bipartite_gephi_layout()` no longer crash on default
  invocation: the broken `scale = scale` default (which resolved to
  [`base::scale`](https://rdrr.io/r/base/scale.html), a function) is now
  `scale = TRUE`.
- [`build_graph_from_double_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat.md)
  and
  [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md)
  now respect the user’s `directed` argument. A duplicate
  [`igraph::graph_from_data_frame()`](https://r.igraph.org/reference/graph_from_data_frame.html)
  call had been silently hard-coding `directed = FALSE`.
- In
  [`build_graph_from_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_module.md),
  [`build_graph_from_double_mat_with_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_double_mat_with_module.md)
  and
  [`build_graph_from_adj_mat_module()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_adj_mat_module.md),
  nodes assigned to `"Others"` are no longer turned into `NA` after the
  [`factor()`](https://rdrr.io/r/base/factor.html) step. The internal
  `factor_levels` vector now includes `"Others"`.
- The significance-bin `case_when()` chains in `gglink_heatmaps.R`,
  `gglink_heatmaps_2.R`, `build_graph_from_double_mat.R`,
  `build_graph_from_double_mat_with_module.R`,
  `build_graph_from_multi_mat.R` and `use_function.R` no longer return
  `NA` for `Pvalue` values that fall exactly on a boundary (`0.05`,
  `0.01`, `0.001`).
- Functions across the package now handle empty / single-element /
  no-bootstrap inputs gracefully where they previously crashed or
  produced silently wrong output. Affected files include
  `get_location.R`, `get_network_topology.R`,
  `get_network_topology_parallel.R`, `get_geo_neighbors.R`,
  `create_layout_multirings.R`, `use_function.R`, the
  `create_layout_petal*`, `create_layout_square*`,
  `create_layout_rectangle`, `create_layout_gephi`,
  `create_layout_circular_modules_grid_layout`, and the `build_graph_*`
  family (`1:max_model` / `1:top_modules` -\> `seq_len(...)`).
- [`gglink_heatmap_triple()`](https://jiawang1209.github.io/ggNetView/reference/gglink_heatmap_triple.md)
  no longer hard-codes the layout split position at 31;
  `create_layout2()` now attaches the correct non-hub / hub split point
  as an attribute on the returned layout.
- Added numerical guards across `get_network_topology*`,
  `build_graph_from_consensus.R`, `ggNetView_RMT.R`, `sparcc_matrix.R`
  and `compare_modules_info.R` for `mean(numeric(0))`,
  `min(numeric(0))`, `log(<= 0)` and divisions by zero / negative
  `phyper` parameters.
- `generateMask_ggnetview()` now returns `NULL` (so the convex-hull
  fallback is used) when the KDE-derived HDR threshold is NA.

## ggNetView 0.1.0

### Initial CRAN release

- Initial submission of `ggNetView` to CRAN.
- Provides a unified, reproducible framework for analyzing and
  visualizing complex biological, ecological, and microbial association
  networks.
- Includes tools for building correlation and co-occurrence networks via
  `WGCNA`, `SpiecEasi`, `SparCC`, and standard correlation methods
  (Pearson, Spearman, Kendall).
- Computes node-level and network-level topological metrics, including
  robustness analyses.
- Supports module-level analyses (modularity detection, Zi-Pi
  classification, sample-level subgraph topology).
- Offers a large family of deterministic layout generators built on
  `ggraph` and `ggplot2` (bipartite, tripartite, quadripartite,
  pentapartite, circular-modules, petal, diamond, heart, star, and
  more), all with reproducible seeds.
- Ships 18 example datasets covering OTU tables, taxonomy tables,
  environmental metadata, PPI networks, and modularity examples.
