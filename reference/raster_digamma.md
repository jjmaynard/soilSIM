# Raster digamma/trigamma

[`terra::app()`](https://rspatial.github.io/terra/reference/app.html)
wrappers around base R's
[`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html),
used by the vectorized Newton-Raphson Beta MLE
([`fit_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md)).
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)'s
generic [`optim()`](https://rdrr.io/r/stats/optim.html)-based MLE has no
vectorized form; the Beta log-likelihood's score/Hessian equations have
a known closed form in terms of
[`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html)
(both vectorized base-R functions), so a fixed-iteration-count
Newton-Raphson solver updates ALL cells' `(alpha, beta)` estimates
simultaneously per iteration.

## Usage

``` r
raster_digamma(r)

raster_trigamma(r)
```

## Arguments

- r:

  A `SpatRaster`.

## Value

A `SpatRaster` of `digamma(r)` / `trigamma(r)`.
