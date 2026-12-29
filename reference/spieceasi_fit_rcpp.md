# SPIEC-EASI fit (Rcpp-accelerated CLR)

Fits the SpiecEasi model using fast C++ CLR transformation.

## Usage

``` r
spieceasi_fit_rcpp(
  data,
  method = "glasso",
  sel.criterion = "stars",
  verbose = TRUE,
  pulsar.select = TRUE,
  pulsar.params = list(),
  stars.params = list(),
  lambda.log = TRUE,
  ...
)
```

## Details

`lambda.log` is a reserved legacy argument retained for call
compatibility. It has no effect: the `huge` backend generates its own
logarithmically spaced path; supply explicit `lambda` values through
`...` to control the path. Explicit `lambda` is forwarded by its full
name rather than partially matching this reserved argument. Only StARS
selection is supported.
