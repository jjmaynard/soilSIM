# Monotonic-spline inverse-CDF sampler (smoother than linear, still exact at knots)

Monotonic-spline inverse-CDF sampler (smoother than linear, still exact
at knots)

## Usage

``` r
sim_spline(probs, values, n, bounds = NULL)
```

## Arguments

- probs, values:

  Matching sorted percentile probabilities (0-1) and values.

- n:

  Number of draws.

- bounds:

  Optional length-2 vector giving the value at prob 0 and prob 1. If
  NULL, extends the observed value range by 5% on each side.

## Value

Numeric vector of `n` draws.
