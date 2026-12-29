# Piecewise-linear inverse-CDF sampler (nonparametric, exact at knots, clamped tails)

Piecewise-linear inverse-CDF sampler (nonparametric, exact at knots,
clamped tails)

## Usage

``` r
sim_linear_cdf(probs, values, n)
```

## Arguments

- probs, values:

  Matching sorted percentile probabilities (0-1) and values.

- n:

  Number of draws.

## Value

Numeric vector of `n` draws.
