# Enforce Cross-Property Constraints (Texture Sum)

Enforce Cross-Property Constraints (Texture Sum)

## Usage

``` r
apply_cross_property_constraints(data, properties)
```

## Arguments

- data:

  Data frame of adjusted properties.

- properties:

  Property columns present/processed.

## Value

`data`, with the texture columns rescaled where applicable.

## Behavior

Rescales the texture columns so they sum to 100 where that sum is
positive and non-`NA`, operating on the whole texture-column matrix at
once with [`rowSums()`](https://rdrr.io/r/base/colSums.html). An `NA`
texture sum skips rescaling for that row.
