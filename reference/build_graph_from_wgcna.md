# Build a graph object from WGCNA result

Build a graph object from WGCNA result

## Usage

``` r
build_graph_from_wgcna(
  wgcna_tom,
  module = NULL,
  node_annotation = NULL,
  directed = FALSE,
  seed = 1115
)
```

## Arguments

- wgcna_tom:

  Long-format TOM edge data frame with `from`, `to`, and numeric
  `weight`, as returned by \[trans_TOM_in_WGCNA()\]. Numeric-coercible
  text weights from legacy edge matrices are retained; factor weights
  use their displayed numeric values.

- module:

  Required precomputed module data frame with unique `ID` and `Module`
  columns. The legacy `NULL` default produces an informative error;
  modules are not inferred. Listed genes without incident edges are
  retained.

- node_annotation:

  Data Frame The annotation file of nodes in network

  Conflicting generated node-column names are retained with an
  `_annotation` suffix (uniquified when necessary).

- directed:

  Logical (default: `FALSE`). Whether edges between nodes are directed.

- seed:

  nteger (default = 1115). Random seed for reproducibility.

## Value

An graph object representing the correlation network. Node/edge
attributes from WGCNA TOM matrix (optionally) module labels.

## Examples

``` r
if (FALSE) { # \dontrun{
# `wgcna_tom` is a long-format TOM edge list (from, to, weight)
# produced by `trans_TOM_in_WGCNA()`, and `module` is the WGCNA
# module-assignment data frame with columns (ID, Module).
obj <- build_graph_from_wgcna(
  wgcna_tom = wgcna_tom,
  module    = module
)
} # }
```
