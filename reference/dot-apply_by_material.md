# Run an Infill Step Separately for Organic and Mineral Horizons

Keeps every strategy that borrows from other horizons inside one
material class. Row order is preserved.

## Usage

``` r
.apply_by_material(df, fun)
```

## Arguments

- df:

  Data frame with a `.material_organic` column.

- fun:

  Function taking and returning a data frame with the same rows.

## Value

`df` after `fun`.
