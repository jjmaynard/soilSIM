# Apply a Missing-Value Strategy to One Vector

Vector-level worker behind
[`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md).

## Usage

``` r
handle_missing_values_vector(x, strategy)
```

## Arguments

- x:

  Vector.

- strategy:

  `"remove"` (drops `NA`s, so the result is shorter), `"mean"`,
  `"median"`, `"interpolate"` (linear via `approx(rule = 2)`; unchanged
  if all `NA`), `"forward_fill"` (carries the last non-`NA` value
  forward, starting from element 2); any other value returns `x`
  unchanged.

## Value

The processed vector.
