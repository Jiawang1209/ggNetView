# Compare networks and simulate node removal

Which edges persist across groups? What happens to connectivity after
removing one taxonomic family? Use named graphs for these descriptive
questions. For inference about treatment differences, start with samples
and specify which observations are exchangeable.

## Build three comparable graphs

Select the features once across all 18 samples. Here we use the top 40
ASVs by total relative abundance. Each example group has six samples.
The unadjusted cutoffs keep the graphs small enough to inspect. These
filtered associations alone do not establish biological interactions or
evidence of treatment effects.

``` r

library(ggNetView)
data(otu_rare_relative)
data(otu_sample)
data(tax_tab)
mat <- as.matrix(otu_rare_relative)
mat <- mat[order(rowSums(mat), decreasing = TRUE)[1:40], , drop = FALSE]
groups <- c("WT", "KO", "OE")
graphs <- setNames(lapply(groups, function(gr) {
  ids <- otu_sample$Sample[otu_sample$Group == gr]
  m <- mat[, ids, drop = FALSE]
  ann <- tax_tab[tax_tab$OTUID %in% rownames(m), ]
  ann$abundance <- rowMeans(m)[ann$OTUID]
  build_graph_from_mat(
    m, method = "cor", cor.method = "spearman", proc = "none",
    r.threshold = 0.6, p.threshold = 0.05, module.method = "Fast_greedy",
    node_annotation = ann, seed = 1
  )
}), groups)
```

## Separate edge changes from node turnover

The core is shared across **all** input graphs, even when a reference
restricts the pairwise tables. Nodes can be missing because the builder
removed isolates. Check the original measurements before interpreting a
missing node as an absent taxon.

``` r

overlap <- get_network_overlap(graphs, reference = "WT")
overlap$similarity
#>   group_a group_b nodes_a nodes_b shared_nodes edges_a edges_b shared_edges
#> 1      WT      KO      33      37           30      98      92           11
#> 2      WT      OE      33      38           31      98      70           10
#>   node_jaccard edge_jaccard signed_shared sign_flips
#> 1        0.750   0.06145251            11          4
#> 2        0.775   0.06329114            10          1
igraph::vcount(overlap$core_graph)
#> [1] 28
igraph::ecount(overlap$core_graph)
#> [1] 3
rewired <- get_network_rewiring(graphs, reference = "WT")
rewired$summary
#>   group_a group_b shared_nodes retained gained lost signed_shared sign_flips
#> 1      WT      KO           30       11     81   87            11          4
#> 2      WT      OE           31       10     60   88            10          1
#>   beta_total beta_rewiring beta_turnover
#> 1  0.8842105     0.6157895     0.2684211
#> 2  0.8809524     0.6904762     0.1904762
head(rewired$node_info)
#>   group_a group_b   name status degree_a degree_b retained gained lost
#> 1      WT      KO  ASV_1 shared        4        5        0      5    4
#> 2      WT      KO ASV_10 shared       10        7        1      6    9
#> 3      WT      KO ASV_11 shared        3        4        1      3    2
#> 4      WT      KO ASV_12 gained       NA        2        0      2    0
#> 5      WT      KO ASV_13 shared        4        6        0      6    4
#> 6      WT      KO ASV_14 shared        4        6        0      6    4
#>   signed_shared sign_flips neighbor_jaccard  rewiring
#> 1             0          0        0.0000000 1.0000000
#> 2             1          0        0.0625000 0.9285714
#> 3             1          0        0.1666667 0.8000000
#> 4             0          0               NA        NA
#> 5             0          0        0.0000000 1.0000000
#> 6             0          0        0.0000000 1.0000000
```

For each pair, divide gained and lost edges by the sum of the two edge
counts. The share attributed to changes between shared nodes is
`beta_rewiring`. The remainder, `beta_turnover`, involves nodes present
in only one graph. A sign reversal is counted separately on a retained
edge. A threshold crossing can change the filtered graph even when a
difference between correlations is uncertain.

## Follow modules and roles

Module IDs are local to each network. Match modules by shared members.
Here the default overlap cutoff is descriptive. To also require a
within-pair BH-adjusted overlap test, set `alpha = 0.05`.

``` r

modules <- get_module_preservation(graphs, reference = "WT")
modules$summary
#>   group_a group_b n_common preserved split merged reorganized disappeared
#> 1      WT      KO       30         3     1      0           0           0
#> 2      WT      OE       31         1     1      0           1           0
#>   emerged unmatched
#> 1       0         0
#> 2       0         1
head(modules$overlap)
#>   group_a group_b modA modB overlap sizeA sizeB overlap_coef     pvalue
#> 1      WT      KO    1    1       5    12     6    0.8333333 0.02556524
#> 2      WT      KO    2    1       0     6     6    0.0000000 1.00000000
#> 3      WT      KO    3    1       0     1     6    0.0000000 1.00000000
#> 4      WT      KO    4    1       1    11     6    0.1666667 0.95430592
#> 5      WT      KO    1    2       3    12     9    0.3333333 0.81309345
#> 6      WT      KO    2    2       3     6     9    0.5000000 0.23731211
#>         FDR full_size_a full_size_b retention_a retention_b density_a density_b
#> 1 0.5113048          12           8  0.41666667   0.6250000 0.2424242 0.4642857
#> 2 1.0000000           7           8  0.00000000   0.0000000 1.0000000 0.4642857
#> 3 1.0000000           2           8  0.00000000   0.0000000 1.0000000 0.4642857
#> 4 1.0000000          12           8  0.08333333   0.1250000 0.5151515 0.4642857
#> 5 1.0000000          12           9  0.25000000   0.3333333 0.2424242 0.5555556
#> 6 1.0000000           7           9  0.42857143   0.3333333 1.0000000 0.5555556
#>   delta_density hubs_a hubs_b retained_hubs hub_retention matched
#> 1     0.2218615      4      1             0     0.0000000    TRUE
#> 2    -0.5357143      7      1             0     0.0000000   FALSE
#> 3    -0.5357143      2      1             0     0.0000000   FALSE
#> 4    -0.0508658      3      1             0     0.0000000   FALSE
#> 5     0.3131313      4      1             0     0.0000000   FALSE
#> 6    -0.4444444      7      1             1     0.1428571    TRUE
roles <- get_node_role_transition(graphs, reference = "WT")
ggnetview_role_transition(roles, type = "flow")
```

![](network-turnover_files/figure-html/modules-1.png)

Use `type = "heatmap"` to read counts. Use `comparisons = "adjacent"`
without a reference to compare consecutive graphs in list order.

## Remove one family at a time

A manual removal selects node names. A module removal selects the union
of labels. A group scan starts afresh from the original network for each
label. Automatic scans exclude missing and unclassified labels by
default.

``` r

g <- graphs$WT
scan <- get_network_perturbation(
  g, strategy = "group", group_by = "Family", target = "all",
  return_graph = TRUE
)
subset(scan$topology, metric == "LCC_fraction")
#>    network             target strategy   fraction n_removed status n_original
#> 1  network  Hyphomicrobiaceae    group 0.03030303         1     ok         33
#> 9  network        Gaiellaceae    group 0.09090909         3     ok         33
#> 17 network     Micrococcaceae    group 0.03030303         1     ok         33
#> 25 network Nitrososphaeraceae    group 0.09090909         3     ok         33
#> 33 network   Mycobacteriaceae    group 0.06060606         2     ok         33
#>          metric    before     after       loss relative_loss
#> 1  LCC_fraction 0.9393939 0.9090909 0.03030303    0.03225806
#> 9  LCC_fraction 0.9393939 0.8484848 0.09090909    0.09677419
#> 17 LCC_fraction 0.9393939 0.9090909 0.03030303    0.03225806
#> 25 LCC_fraction 0.9393939 0.8484848 0.09090909    0.09677419
#> 33 LCC_fraction 0.9393939 0.9090909 0.03030303    0.03225806
family_name <- scan$topology$target[1]
one <- get_network_perturbation(
  g, strategy = "module", module_col = "Family",
  target = family_name, return_graph = TRUE
)
one$removed_nodes$name
#> [1] "ASV_8"
manual <- get_network_perturbation(g, "manual", target = one$removed_nodes$name)
stopifnot(identical(one$curve$value, manual$curve$value))
```

Reuse the original coordinates. Surviving nodes stay in place. By
default the output graph retains isolated nodes, refreshes degree and
strength and keeps the original module labels. Set
`recompute_modules = TRUE` to assign new labels instead.

``` r

ref <- ggNetView(g, layout = "pack", node_size = 3, return_layout = TRUE)
after <- ggNetView(one$graph, layout_reference = ref, node_size = 3)
patchwork::wrap_plots(ref$plot, after, guides = "collect")
```

![](network-turnover_files/figure-html/reference-1.png)

## Match the removal budget

`loss` equals the original value minus the survivor value. Positive loss
means a decrease. For component counts an **increase** may indicate
fragmentation. Use the largest component fraction together with other
metrics. Its denominator is the original number of vertices.

``` r

many <- get_network_perturbation(
  graph_obj_list = graphs, strategy = "group", group_by = "Family",
  null_model = "degree", bootstrap = 19, seed = 1115
)
ggnetview_perturbation_heatmap(many, metric = "Natural_connectivity")
```

![](network-turnover_files/figure-html/matched-1.png)

``` r

head(many$topology[, c("network", "target", "metric", "n_removed",
                       "loss", "null_mean", "SES", "FDR")])
#>   network            target               metric n_removed         loss
#> 1      WT Hyphomicrobiaceae         LCC_fraction         1  0.030303030
#> 2      WT Hyphomicrobiaceae         N_components         1  0.000000000
#> 3      WT Hyphomicrobiaceae Natural_connectivity         1 -0.029764041
#> 4      WT Hyphomicrobiaceae           Efficiency         1  0.006722467
#> 5      WT Hyphomicrobiaceae          Mean_degree         1  0.064393939
#> 6      WT Hyphomicrobiaceae              Density         1 -0.003910068
#>      null_mean        SES FDR
#> 1  0.035087719 -0.4214636   1
#> 2 -0.157894737  0.4214636   1
#> 3 -0.024049259 -0.4252091   1
#> 4  0.004025957  0.1863983   1
#> 5  0.064393939         NA   1
#> 6 -0.003910068         NA   1
```

The null sets match the selected vertex count exactly. Degree matching
also preserves the total-degree distribution. For abundance matching,
set `null_model = "abundance", abundance_col = "abundance"`. Choose
`null_model = "random"` for count matching alone. SES is missing when
the matched distribution has zero spread. A missing target is marked
`absent`. These randomizations condition on each graph. They cannot test
a treatment contrast. The small budgets here serve only to demonstrate
the API.

## Distinguish static and adaptive removal

Leave-one-out analysis measures the effect of losing each node in
isolation. For progressive deletion, static ranking uses initial
centrality. Adaptive ranking recomputes it after each deletion.

``` r

individual <- get_node_robustness(g)
head(individual$node_info[, c("name", "delta_lcc", "delta_connectivity")])
#>     name  delta_lcc delta_connectivity
#> 1  ASV_1 0.03030303       -0.029654233
#> 2  ASV_8 0.03030303       -0.029764041
#> 3 ASV_13 0.03030303       -0.029654233
#> 4 ASV_14 0.03030303       -0.029778491
#> 5 ASV_22 0.06060606        0.006160841
#> 6 ASV_11 0.06060606       -0.030449871
n <- igraph::vcount(g)
attack <- function(adaptive) {
  get_network_perturbation(g, "targeted", centrality = "degree",
    adaptive = adaptive, fractions = seq_len(n) / n, plot = FALSE)
}
fixed <- attack(FALSE)
dynamic <- attack(TRUE)
curves <- rbind(
  transform(fixed$curve[, 1:6], strategy = "Static"),
  transform(dynamic$curve[, 1:6], strategy = "Adaptive")
)
ggnetview_perturbation_curve(curves, metric = "Natural_connectivity")
```

![](network-turnover_files/figure-html/attacks-1.png)

``` r

get_network_critical_point(curves, metric = "Natural_connectivity", method = "all")
#>   network strategy   target               metric     method baseline   cutoff
#> 1 network Adaptive Adaptive Natural_connectivity  threshold 6.359613 3.179807
#> 2 network Adaptive Adaptive Natural_connectivity   steepest 6.359613       NA
#> 3 network Adaptive Adaptive Natural_connectivity breakpoint 6.359613       NA
#> 4 network   Static   Static Natural_connectivity  threshold 6.359613 3.179807
#> 5 network   Static   Static Natural_connectivity   steepest 6.359613       NA
#> 6 network   Static   Static Natural_connectivity breakpoint 6.359613       NA
#>   previous_fraction   fraction    value status
#> 1        0.09090909 0.12121212 3.017066     ok
#> 2        0.00000000 0.03030303 5.341440     ok
#> 3        0.15151515 0.18181818 1.690975     ok
#> 4        0.09090909 0.12121212 3.017066     ok
#> 5        0.00000000 0.03030303 5.341440     ok
#> 6        0.15151515 0.18181818 1.690975     ok
```

The first observed half-baseline point, the steepest decline and the
best two-segment fit can occur at different fractions. These summaries
describe the sampled curve. They do not establish a significant phase
transition. Only compare curve areas on the same fraction grid.

## Test three groups using samples

The omnibus statistic is the range of the group estimates. Request
`comparisons = "overall"` for just that test or give a list of planned
group pairs. Pairwise differences follow the order second minus first.
The family for pairwise correction includes all requested contrasts.

``` r

x <- mat[1:10, , drop = FALSE]
edges <- get_differential_network(
  x, otu_sample, groups = groups, comparisons = "all",
  cor.method = "spearman", permutations = 19
)
head(edges$overall)
#>    from    to statistic p_value p_adjusted significant valid_permutations
#> 1 ASV_1 ASV_2 0.9714286    0.30  0.7500000       FALSE                 19
#> 2 ASV_1 ASV_3 1.0638168    0.15  0.7500000       FALSE                 19
#> 3 ASV_2 ASV_3 0.3622519    0.85  0.9329268       FALSE                 19
#> 4 ASV_1 ASV_4 0.5714286    0.60  0.8076923       FALSE                 19
#> 5 ASV_2 ASV_4 0.9142857    0.20  0.7500000       FALSE                 19
#> 6 ASV_3 ASV_4 0.5520339    0.70  0.8076923       FALSE                 19
edges$comparisons
#>   group1 group2
#> 1     WT     KO
#> 2     WT     OE
#> 3     KO     OE
ggnetview_differential(edges$pairwise[[1]])
```

![](network-turnover_files/figure-html/multi-1.png)

``` r

topo <- get_differential_topology(
  x, otu_sample, groups = groups, comparisons = "all", proc = "none",
  cor.method = "spearman", permutations = 9, topology.bootstrap = 2
)
head(topo$overall)
#>   Topology statistic p_value p_adjusted significant valid_permutations
#> 1     Node 2.0000000     0.8          1       FALSE                  9
#> 2     Edge 4.0000000     0.6          1       FALSE                  9
#> 3   Degree 0.6857143     0.6          1       FALSE                  9
#> 4 Distance 0.4545455     0.8          1       FALSE                  9
#> 5 Diameter 1.0000000     1.0          1       FALSE                  9
#> 6  Density 0.1142857     0.9          1       FALSE                  9
```

Supply `block = "Subject"` only when the metadata identify valid
exchangeability blocks. For a complete matched design, also set
`paired = TRUE`. This requires exactly one sample per subject per
selected group and resamples whole subjects for edge confidence
intervals. Unrestricted permutation is inappropriate when the design
requires blocking. Increase simulation budgets for substantive work.
