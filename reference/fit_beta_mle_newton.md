# Newton-Raphson Beta MLE from raw-scale percentile values

Fits a single `(shape1, shape2)` pair from `k` percentile values of one
property at one horizon. The values are rescaled onto `[0,1]` via
`bounds` and treated as a sample, so this is a maximum-likelihood fit to
the values (it does not force the fitted quantiles through them). The
Beta log-likelihood's score/Hessian have a closed form in
[`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html),
iterated for a fixed number of steps (no convergence check) rather than
via a general-purpose optimizer; the result agrees with
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
to ~1e-3-1e-5 after 15 iterations.

## Usage

``` r
fit_beta_mle_newton(values, bounds, n_iter = 15, eps = 1e-06)
```

## Arguments

- values:

  Numeric vector of `k` percentile values (raw units).

- bounds:

  `c(lower, upper)` physical bounds.

- n_iter:

  Fixed Newton-Raphson iteration count.

- eps:

  Clamp distance from the exact 0/1 rescaled boundary (avoids `-Inf` in
  the score equations when a percentile lands exactly on a bound).

## Value

`list(shape1=, shape2=)`.

## See also

Other distributions:
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md),
[`compare_percentile_methods()`](https://jjmaynard.github.io/soilSIM/reference/compare_percentile_methods.md),
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
[`fit_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear.md),
[`fit_normal_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_triplet.md),
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md),
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md),
[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md),
[`quantile_beta()`](https://jjmaynard.github.io/soilSIM/reference/quantile_beta.md),
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md),
[`quantile_linear_cdf()`](https://jjmaynard.github.io/soilSIM/reference/quantile_linear_cdf.md),
[`quantile_metalog_linear()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear.md),
[`quantile_triangular()`](https://jjmaynard.github.io/soilSIM/reference/quantile_triangular.md),
[`resolve_property_family()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_family.md),
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
