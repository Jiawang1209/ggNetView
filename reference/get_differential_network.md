# Compare correlations across groups by permuting sample labels

Calculate group correlations for every unordered pair of features. Test
the absolute difference by permuting whole sample labels, keeping group
sizes fixed. Choose the features before inspecting the group
differences. The input must be sample measurements, not filtered graphs.

## Usage

``` r
get_differential_network(
  mat,
  group_info,
  groups = NULL,
  transfrom.method = c("none", "scale", "center", "log2", "log10", "ln", "rrarefy",
    "rrarefy_relative"),
  cor.method = c("pearson", "kendall", "spearman"),
  proc = "BH",
  p.threshold = 0.05,
  permutations = 999,
  bootstrap = 0,
  conf.level = 0.95,
  seed = 1115,
  comparisons = NULL,
  block = NULL,
  paired = FALSE
)
```

## Arguments

- mat:

  Numeric matrix or data frame with unique feature IDs in rows and
  sample IDs in columns. Selected observations must be finite.

- group_info:

  Data frame with unique `Sample` IDs and a `Group` column as in
  [`ggNetView_multi()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView_multi.md).
  Only samples listed in the selected groups are used. They are matched
  to `mat` by ID.

- groups:

  At least two group labels in contrast order. The reported `delta` is
  the second correlation minus the first. If omitted, use the order of
  appearance in `group_info`. When more than two groups are present,
  explicitly supply either `groups` or `comparisons`.

- transfrom.method:

  Transformation as in
  [`build_graph_from_mat()`](https://jiawang1209.github.io/ggNetView/reference/build_graph_from_mat.md).
  Applied once to the selected samples before resampling.

- cor.method:

  Correlation method passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). Ranks for Spearman
  correlations are recomputed within each group at every draw.

- proc:

  Adjustment method for
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). The
  family size includes all unordered pairs, even those with undefined
  statistics.

- p.threshold:

  Retain edges with `p_adjusted < p.threshold` in `graph`.

- permutations:

  Positive number of random assignments. If this covers all possible
  assignments, enumerate each once, including the observed assignment.
  Otherwise sample independently with replacement and add one to both
  numerator and denominator of each permutation P value.

- bootstrap:

  Number of within-group bootstrap replicates for optional pointwise
  percentile intervals on `delta`. Zero disables intervals. Storage
  grows with the number of pairs times `bootstrap`. Requests above 1 GiB
  for this matrix are rejected before any permutations run. For large
  tables select a smaller set of features in advance, or set
  `bootstrap = 0` to obtain the permutation tests alone.

- conf.level:

  Confidence level for the bootstrap intervals.

- seed:

  Integer seed for reproducible draws.

- comparisons:

  With three or more selected groups, test the overall range and either
  all pairs (`"all"`, the default), just the pairs in a list such as
  `list(c("WT", "KO"), c("WT", "OE"))`, or no pairs (`"overall"`). In a
  list the order within each pair sets the direction.

- block:

  Optional name of a column of `group_info` identifying exchangeability
  blocks. Permutations preserve every block's group counts. Include this
  column explicitly for a restricted design.

- paired:

  If `TRUE`, require exactly one sample per selected group per block.
  Supply the subject ID column name to `block`. The test permutes
  condition labels within each subject.

## Value

For two groups, a list with `edge_info` (all pairs, correlations `r1`
and `r2`, `delta`, `p_value`, `p_adjusted`, `significant`, valid
resampling counts and interval endpoints `ci_low`, `ci_high`), `graph`
(a `tbl_graph` with all input features and only significant edges,
`weight = abs(delta)` and `change` recording the direction of the
difference), `groups`, `sample_counts`, matched `group_info` and
analysis `settings`. An empty edge set is a valid result.

For three or more groups the list contains `overall` (one row per edge,
including `statistic`, P values and valid permutation counts),
`estimates` (one `value` per `Group` and edge), `comparisons` (ordered
group pairs), `pairwise` (the corresponding two-group results, suitable
for
[`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md)),
`groups`, `sample_counts`, `group_info` and `settings`. Overall settings
describe the global permutation test. Each pair records its own test
budget and type.

## Details

Use at least three samples per group. The permutation null requires
exchangeability of the sample labels for each pair. Equal correlations
alone do not ensure exchangeability if distributions differ. Independent
designs shuffle labels freely. For blocked or repeated measurements,
only use within-block permutations if labels are exchangeable within
blocks under the null. Serial trends, nested designs or technical
replicates can violate this assumption. The block structure must connect
all selected groups. Each requested pair must share a block. With
complete pairs, bootstrap intervals resample whole subjects. For other
blocked designs use `bootstrap = 0`. No group-specific correlation or
significance filters are applied.

With three or more groups, the overall test statistic is the difference
between the largest and smallest correlation for each edge. Every group
must have a finite estimate. All samples undergo a single pooled
transformation. Each planned contrast then permutes only its two groups.
Adjust the overall tests as one family and all requested pairwise tests
as a second family spanning all contrasts and edges. Intervals, when
requested, apply only to pairwise effects.

A constant feature in either group makes a correlation undefined. Such
observed pairs have `NA` for the difference and P values. For each
estimable pair the permutation test conditions on assignments where both
correlations are defined. Bootstrap intervals similarly use finite draws
only, with at least two required. Inspect the valid draw counts,
especially for sparse features and small samples. These intervals can be
unreliable with few observations and do not account for multiple
testing.

## References

Phipson B, Smyth GK (2010). Permutation P-values should never be zero.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585) .

## See also

[`get_differential_topology()`](https://jiawang1209.github.io/ggNetView/reference/get_differential_topology.md),
[`ggnetview_differential()`](https://jiawang1209.github.io/ggNetView/reference/ggnetview_differential.md),
[`ggNetView()`](https://jiawang1209.github.io/ggNetView/reference/ggNetView.md).

## Examples

``` r
data(otu_rare_relative)
data(otu_sample)
d <- get_differential_network(
  mat = otu_rare_relative[1:8, ], group_info = otu_sample,
  groups = c("WT", "KO"), cor.method = "spearman", permutations = 99
)
head(d$edge_info)
#>    from    to        r1         r2      delta valid_permutations p_value
#> 1 ASV_1 ASV_2 0.2571429 -0.7142857 -0.9714286                 99    0.07
#> 2 ASV_1 ASV_3 0.4638168 -0.5428571 -1.0066740                 99    0.14
#> 3 ASV_2 ASV_3 0.6377481  0.8857143  0.2479661                 99    0.70
#> 4 ASV_1 ASV_4 0.2571429 -0.2571429 -0.5142857                 99    0.59
#> 5 ASV_2 ASV_4 1.0000000  0.6000000 -0.4000000                 99    0.59
#> 6 ASV_3 ASV_4 0.6377481  0.4285714 -0.2091767                 99    0.89
#>   p_adjusted significant valid_bootstrap ci_low ci_high
#> 1  0.3920000       FALSE               0     NA      NA
#> 2  0.4900000       FALSE               0     NA      NA
#> 3  0.8516667       FALSE               0     NA      NA
#> 4  0.7509091       FALSE               0     NA      NA
#> 5  0.7509091       FALSE               0     NA      NA
#> 6  0.9584615       FALSE               0     NA      NA
ggnetview_differential(d)


multi <- get_differential_network(
  otu_rare_relative[1:8, ], otu_sample, comparisons = "all",
  cor.method = "spearman", permutations = 19
)
head(multi$overall)
#>    from    to statistic p_value p_adjusted significant valid_permutations
#> 1 ASV_1 ASV_2 0.9714286    0.30  0.6125000       FALSE                 19
#> 2 ASV_1 ASV_3 1.0638168    0.15  0.6000000       FALSE                 19
#> 3 ASV_2 ASV_3 0.3622519    0.85  0.8814815       FALSE                 19
#> 4 ASV_1 ASV_4 0.5714286    0.60  0.7538462       FALSE                 19
#> 5 ASV_2 ASV_4 0.9142857    0.20  0.6125000       FALSE                 19
#> 6 ASV_3 ASV_4 0.5520339    0.70  0.7538462       FALSE                 19
ggnetview_differential(multi$pairwise[[1]])


# Six paired subjects measured once in each condition.
x <- matrix(sin(1:36), nrow = 3,
            dimnames = list(letters[1:3], paste0("s", 1:12)))
meta <- data.frame(Sample = colnames(x), Group = rep(c("A", "B"), 6),
                   Subject = rep(1:6, each = 2))
paired_fit <- get_differential_network(
  x, meta, paired = TRUE, block = "Subject", permutations = 64
)
paired_fit$settings$permutations
#> [1] 64
```
