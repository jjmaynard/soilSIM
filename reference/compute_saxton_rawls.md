# Saxton-Rawls Water Retention Pedotransfer Function (Single Horizon)

Estimates field capacity and wilting point water content from texture,
bulk density, rock fragment volume, and organic matter, via the
Saxton-Rawls pedotransfer equations (simplified/RFV-corrected variant).
Real, checkable math (not a placeholder) - inputs are clamped to
physically plausible ranges and texture percentages are renormalized to
sum to 100 when off by more than 5 points. The coefficient-bearing core
is the internal `.saxton_rawls_gravimetric()`, shared with the raster
path.

## Usage

``` r
compute_saxton_rawls(
  sand_pct,
  clay_pct,
  silt_pct,
  bulk_density,
  rfv_pct = 0,
  om_pct = 2
)
```

## Arguments

- sand_pct, clay_pct, silt_pct:

  Texture percentages (0-100).

- bulk_density:

  Bulk density (g/cm^3), clamped to `[0.6, 2.5]`.

- rfv_pct:

  Rock fragment volume percentage, clamped to `[0, 95]`.

- om_pct:

  Organic matter percentage, clamped to `[0.1, 50]`.

## Value

A list with `field_capacity`, `wilting_point`, `field_capacity_l`,
`field_capacity_h`, `wilting_point_l`, `wilting_point_h` (percent
volumetric water, rounded to 2 places; the `_l`/`_h` band is
+/-`SAXTON_RAWLS_RANGE_FRAC`, 15 percent) and `available_water_capacity`
(`field_capacity - wilting_point`).
