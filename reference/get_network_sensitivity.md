# Scan absolute correlation thresholds on a single network

Fit all unordered feature pairs once and vary only the absolute
correlation cutoff. P-values are adjusted before filtering, as in
[`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).
Each graph removes isolates and recomputes communities from absolute
weights. Raw membership labels are local to each fit. Equal labels in
different fits do not establish that the modules have the same members.

## Usage

``` r
get_network_sensitivity(
  mat,
  transfrom.method = "none",
  r.threshold = seq(0.3, 0.8, by = 0.1),
  p.threshold = 0.05,
  method = "WGCNA",
  cor.method = "pearson",
  proc = "holm",
  module.method = "Fast_greedy",
  seed = 1115
)
```

## Arguments

- mat:

  Numeric matrix or data frame with features in rows and samples in
  columns. Both dimensions need unique, non-empty names. Values must be
  finite. Estimating correlations needs at least three samples (five for
  `Hmisc`).

- transfrom.method:

  Character. Data transformation methods applied before correlation
  analysis. Options include: "none" (raw data), "scale" (z-score
  standardization), "center" (mean centering only), "log2" (log2
  transfrom), "log10" (log10 transfrom), "ln" (natural transfrom ),
  "rrarefy" (random rarefaction using
  [`vegan::rrarefy`](https://vegandevs.github.io/vegan/reference/rarefy.html)),
  "rrarefy_relative" (rarefy then convert to relative abundance).

- r.threshold:

  Distinct absolute correlation cutoffs in `[0, 1]`. The summary
  preserves the requested order.

- p.threshold:

  Numeric. Significance threshold for correlations; edges are kept only
  if p \< p.threshold.

- method:

  Correlation backend, one of `"WGCNA"`, `"cor"` or `"Hmisc"`. With
  `"Hmisc"`, use Pearson or Spearman correlation.

- cor.method:

  Character. Correlation analysis method. Options include "pearson",
  "kendall", and "spearman".

- proc:

  Character. Correlation p-value adjustment methods. Options include:
  "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", and
  "none".

- module.method:

  Character. Network community detection (module identification) method.
  Options include "Fast_greedy", "Walktrap", "Edge_betweenness", and
  "Spinglass".

- seed:

  Integer (default = 1115). Random seed for reproducibility.

## Value

A list with `summary` (one row per cutoff), `node_info` (one row per
feature and cutoff), `edge_info` (one row per unordered input pair) and
`settings`. The node table retains isolates with zero degree and missing
rank and membership. Ties receive the smallest rank. The edge table
records the full estimates and how many cutoffs select the pair.
Constant features have undefined correlations. Zero correlations never
form edges, even at a cutoff of zero.

## See also

[`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md),
[`ggnetview_stability()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_stability.md)

## Examples

``` r
data(otu_rare_relative)
scan <- get_network_sensitivity(
  mat = otu_rare_relative[1:30, ], r.threshold = c(0.5, 0.6, 0.7),
  cor.method = "spearman", proc = "BH"
)
scan$summary
#>   r.threshold nodes edges modules components highest_degree
#> 1         0.5     9     9       3          3              3
#> 2         0.6     9     9       3          3              3
#> 3         0.7     9     9       3          3              3
#>                  highest_nodes n_valid
#> 1 ASV_10, ASV_17, ASV_2, ASV_6     435
#> 2 ASV_10, ASV_17, ASV_2, ASV_6     435
#> 3 ASV_10, ASV_17, ASV_2, ASV_6     435
ggnetview_stability(scan)
```
