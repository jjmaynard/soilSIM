# Metalog boundedness transform: unconstrained z back to raw scale

Metalog boundedness transform: unconstrained z back to raw scale

## Usage

``` r
metalog_from_z(z, bounds, boundedness)
```

## Arguments

- z:

  Numeric vector of z values.

- bounds:

  `c(lower, upper)`; ignored for `boundedness = "u"`.

- boundedness:

  One of `"u"`, `"sl"`, `"su"`, `"b"`.

## Value

Numeric vector on the raw scale, same length as `z`.
