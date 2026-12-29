# Beta distribution sampler (fits a Beta distribution to percentiles rescaled to the unit interval)

Beta distribution sampler (fits a Beta distribution to percentiles
rescaled to the unit interval)

## Usage

``` r
sim_beta(probs, values, n, bounds)
```

## Arguments

- probs, values:

  Matching sorted percentile probabilities (0-1) and values (at least 3
  values).

- n:

  Number of draws.

- bounds:

  Length-2 vector of (lower, upper) support bounds. Required.

## Value

Numeric vector of `n` draws. Requires the `fitdistrplus` package.
