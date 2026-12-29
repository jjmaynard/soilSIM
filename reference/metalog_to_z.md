# Metalog boundedness transform: raw scale to unconstrained z

Metalog boundedness transform: raw scale to unconstrained z

## Usage

``` r
metalog_to_z(x, bounds, boundedness)
```

## Arguments

- x:

  Numeric vector of raw values.

- bounds:

  `c(lower, upper)`; ignored for `boundedness = "u"`.

- boundedness:

  One of `"u"`, `"sl"`, `"su"`, `"b"`.

## Value

Numeric vector of z values, same length as `x`.
