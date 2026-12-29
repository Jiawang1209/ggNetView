# Plot a threshold scan or sample resampling analysis

Plot a threshold scan or sample resampling analysis

## Usage

``` r
ggnetview_stability(
  x,
  metric = c("edges", "rank", "nodes", "modules", "components"),
  top_n = 10,
  color = "#157D78",
  topology = NULL
)
```

## Arguments

- x:

  A result from
  [`get_network_sensitivity()`](https://jiawang1209.github.io/ggNetView/reference/get_network_sensitivity.md)
  or
  [`get_network_stability()`](https://jiawang1209.github.io/ggNetView/reference/get_network_stability.md).

- metric:

  Choose `"edges"`, `"rank"`, `"nodes"`, `"modules"`, `"components"` or
  `"topology"`. A scan plots the chosen value against the cutoff. For
  resampling, `"edges"` plots selection frequencies against full-sample
  correlations for pairs selected at least once or in the full sample.
  Dashed lines mark the correlation cutoffs. `"rank"` shows the median
  and central 95 percent range of observed node ranks, conditional on
  presence. With `get_network_stability(topology = TRUE)`, `"topology"`
  compares each full-sample value to the mean and central percentile
  range across valid resamples. Other metrics show counts across draws
  with a dashed line at the full-sample count.

- top_n:

  Maximum number of nodes in rank plots. Scans choose nodes by best rank
  across cutoffs. Resampling uses the full-sample rank.

- color:

  Main plot colour. Rank trajectories use one colour per node.

- topology:

  For `metric = "topology"`, a character vector of names from
  `x$topology$Topology` in display order. The default shows Node, Edge,
  Degree, Density, Transitivity_global and Modularity where available.
  Each panel has its own vertical scale.

## Value

A ggplot object. Add layers or change the theme with `+`.

## Examples

``` r
data(otu_rare_relative)
scan <- get_network_sensitivity(
  otu_rare_relative[1:30, ], r.threshold = seq(0.4, 0.8, 0.1), proc = "BH"
)
ggnetview_stability(scan, metric = "nodes")
```
