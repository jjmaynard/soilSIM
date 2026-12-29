# Property Configuration With Organic-Material Limits

The `typical_range` of a property configuration describes mineral soil.
For organic horizons this widens it so range infilling does not clamp
their values to mineral limits.

## Usage

``` r
.organic_property_config(config, property_name)
```

## Arguments

- config:

  Property configuration.

- property_name:

  Property name.

## Value

`config` with `typical_range` adjusted for organic material.
