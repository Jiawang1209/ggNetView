# Locate a loss threshold or a change in the slope of an attack curve

The threshold estimate is the first observed fraction at or below the
specified proportion of the original positive value. The steepest
decline is reported at the right endpoint of the interval with the
largest positive loss per unit fraction. The breakpoint is an
exploratory continuous two-segment least-squares fit over observed
interior knots, requiring two observations on either side and
improvement over a straight line. None of these estimates establishes a
statistically significant transition.

## Usage

``` r
get_network_critical_point(
  x,
  metric = "LCC_fraction",
  threshold = 0.5,
  method = c("threshold", "steepest", "breakpoint", "all")
)
```

## Arguments

- x:

  A
  [`get_network_perturbation()`](https://jiawang1209.github.io/ggNetView/reference/get_network_perturbation.md)
  result or its `curve` data frame.

- metric:

  A single metric name.

- threshold:

  Proportion of the baseline remaining, between 0 and 1.

- method:

  One of `"threshold"`, `"steepest"`, `"breakpoint"` or `"all"`. Use
  increasing removal fractions for progressive attacks.

## Value

A data frame per network, strategy, target and method with the fraction,
value, baseline, cutoff, preceding fraction and status. Missing
estimates are explicitly flagged. Only sampled fractions are evaluated.
A fixed knockout supplies just two points, so it cannot identify a
breakpoint. Duplicate fractions are averaged within a series.

## Examples

``` r
g <- tidygraph::as_tbl_graph(igraph::make_ring(10))
fit <- get_network_perturbation(g, "targeted", plot = FALSE)
get_network_critical_point(fit, method = "all")
#>   network strategy   target       metric     method baseline cutoff
#> 1 network targeted targeted LCC_fraction  threshold        1    0.5
#> 2 network targeted targeted LCC_fraction   steepest        1     NA
#> 3 network targeted targeted LCC_fraction breakpoint        1     NA
#>   previous_fraction fraction value status
#> 1              0.45     0.50   0.5     ok
#> 2              0.90     0.95   0.0     ok
#> 3              0.60     0.65   0.3     ok
```
