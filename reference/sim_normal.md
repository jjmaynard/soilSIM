# Normal distribution sampler (P50 as mean; SD from the widest available percentile pair)

Normal distribution sampler (P50 as mean; SD from the widest available
percentile pair)

## Usage

``` r
sim_normal(probs, values, n)
```

## Arguments

- probs, values:

  Matching sorted percentile probabilities (0-1) and values; must
  include probability 0.5 and at least two other interior percentiles.

- n:

  Number of draws.

## Value

Numeric vector of `n` draws.
