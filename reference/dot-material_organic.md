# Organic-Material Mask Used During Infilling

Returns the `.material_organic` column when present, otherwise
classifies the rows with
[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md).
The column is set once from reported data, before any value is infilled,
so an estimated `om_r` can never move a horizon from one material class
to the other.

## Usage

``` r
.material_organic(df)
```

## Arguments

- df:

  Soil horizon data frame.

## Value

Logical vector, length `nrow(df)`.
