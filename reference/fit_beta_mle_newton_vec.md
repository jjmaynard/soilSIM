# Row-vectorized Newton-Raphson Beta MLE (many horizons at once)

Runs the identical update as
[`fit_beta_mle_newton()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton.md)
across every row of `value_matrix` simultaneously
([`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html)
are already vectorized base-R functions), so one call fits every horizon
of a property. Nothing in the package calls it yet; the engine fits per
horizon through
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md).

## Usage

``` r
fit_beta_mle_newton_vec(value_matrix, bounds, n_iter = 15, eps = 1e-06)
```

## Arguments

- value_matrix:

  Numeric matrix, one row per horizon, one column per percentile value
  (e.g. 3 columns for an l/r/h triplet).

- bounds:

  `c(lower, upper)` physical bounds.

- n_iter:

  Fixed Newton-Raphson iteration count.

- eps:

  Clamp distance from the exact 0/1 rescaled boundary.

## Value

A data frame with columns `shape1`, `shape2` (one row per horizon).
