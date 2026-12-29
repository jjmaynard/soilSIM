# Default Low/High Values for Organic Horizons

Used when no organic horizon in the data has a complete `_l`/`_r`/`_h`
triplet to learn a spread from. The mineral defaults in
[`infill_property_range_values()`](https://jjmaynard.github.io/soilSIM/reference/infill_property_range_values.md)
are a few units wide, far too narrow for organic material. Water
retention and CEC get the bracket of their organic estimators (widened
to include `_r`); bulk density and organic matter get `_r` +/-
`ORGANIC_BD_RANGE_FRAC`. Other properties are left to the generic range
infill.

## Usage

``` r
.fill_organic_default_ranges(df, property_name)
```

## Arguments

- df:

  Organic-material rows.

- property_name:

  Property name.

## Value

`df` with missing `_l`/`_h` filled where a default applies.
