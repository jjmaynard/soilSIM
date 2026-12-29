# Fit a single candidate distribution to a property's values

Fits one family with
[`fitdistrplus::fitdist()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdist.html)
and returns a structured result. Values are reduced to finite ones;
fewer than 5 values gives `NULL`. `lognormal`, `gamma` and `weibull`
need strictly positive values (otherwise `NULL` with a warning). `beta`
is fit on values rescaled to (0, 1) using `lower = min(0, min(values))`
and `upper = max(100, max(values))` (the percent domain of texture
fractions), clamped to `[1e-6, 1 - 1e-6]`; the rescaling is returned in
`scale_info`.

## Usage

``` r
fit_single_distribution(values, dist_name, property_name, config)
```

## Arguments

- values:

  Numeric vector of observed property values.

- dist_name:

  One of "normal", "lognormal", "gamma", "beta", "weibull" (the
  candidate names returned by distributions_for_properties()).

- property_name:

  Property name, used only for logging.

- config:

  Unused; kept for interface compatibility with callers.

## Value

A list with distribution/property_name/params/param_sd/loglik/aic/
bic/convergence/n/scale_info/fit_object, or NULL if fitting isn't
possible (too little data, wrong domain, or fitdist() failure). Stops
with an install hint if `fitdistrplus` is not available.
