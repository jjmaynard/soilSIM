# Calculate Confidence Intervals

Calculates confidence intervals for various statistics.

## Usage

``` r
compute_confidence_intervals(
  data,
  statistic = "mean",
  confidence_level = 0.95,
  method = "normal",
  n_bootstrap = 1000
)
```

## Arguments

- data:

  Numeric vector (`NA`s are dropped with a warning that reports how
  many).

- statistic:

  `"mean"`, `"median"` or `"proportion"` (treated as a mean). Honoured
  only for `method = "bootstrap"`; the `"normal"` and `"t"` intervals
  are always around the mean.

- confidence_level:

  Confidence level (default 0.95).

- method:

  `"normal"` (z interval), `"t"` (t interval, `n - 1` degrees of
  freedom) or `"bootstrap"` (percentile interval; uses the ambient RNG
  state).

- n_bootstrap:

  Number of bootstrap resamples.

## Value

List with `lower`, `upper`, `estimate`, `confidence_level`, `method`
(all `NA` entries when no data remain).
