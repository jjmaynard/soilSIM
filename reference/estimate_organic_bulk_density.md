# Organic-Matter Bulk-Density Pedotransfer Estimate

Estimates oven-dry-basis bulk density for organic-material
(Histosol/muck/peat) horizons from `om_r` alone, via the Adams (1973)
organic-matter/mineral bulk-density mixing model: the horizon is treated
as a mix of organic matter (particle bulk density
`ORGANIC_MATTER_PARTICLE_BD`) and mineral material (particle bulk
density `MINERAL_SOIL_PARTICLE_BD`), combined harmonically by mass
fraction. Used as a
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)
fallback so a missing oven-dry BD on an organic horizon isn't left to
the generic group/depth fallback strategies, which have no way to avoid
borrowing from an unrelated mineral horizon elsewhere in the same
component.

## Usage

``` r
estimate_organic_bulk_density(om_pct)
```

## Arguments

- om_pct:

  Numeric vector of organic-matter percent (0-100).

## Value

Numeric vector of estimated bulk density (g/cm^3), same length as
`om_pct`.
