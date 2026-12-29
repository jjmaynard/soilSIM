# Related Property Estimation

Estimates missing values from pedologically-related properties, using
property-type-specific relationships: texture sum-to-100 constraint
(never applied to organic material, whose texture stays missing); water
retention via Saxton-Rawls for mineral rows (a crude clay-linear model
only as last resort) and a bulk-density-driven organic estimate
([`estimate_organic_water_retention()`](https://jjmaynard.github.io/soilSIM/reference/estimate_organic_water_retention.md))
for organic rows; CEC from clay and organic matter (organic rows:
`om_r * 2` cmol(+)/kg, held to 80-350); pH from horizon letter and
organic matter (organic rows: 5.5 with an explicit 3.5-7.5 `_l`/`_h`
band); depth/horizon/clay adjusted organic matter; and bulk density
(organic rows:
[`estimate_organic_bulk_density()`](https://jjmaynard.github.io/soilSIM/reference/estimate_organic_bulk_density.md)
with a +/-20 percent `_l`/`_h` band; other rows a texture-linear
estimate). Organic rows are identified with
[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
(hzname/desgnmaster O, or `om_r >= 20`). Only suitable horizons (and,
for bulk density and pH, organic rows) are estimated, and only cells
that are missing.

## Usage

``` r
related_property_estimation(group, property_name, property_config)
```

## Arguments

- group:

  Data frame group to process

- property_name:

  Name of the property to estimate

- property_config:

  Property configuration list

## Value

Data frame with estimated values
