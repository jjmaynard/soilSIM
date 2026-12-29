# Organic-Material Water-Retention Pedotransfer Estimate (Approximate)

Estimates field capacity (`wthirdbar`) or wilting point (`wfifteenbar`)
for organic-material (Histosol/muck/peat) horizons from oven-dry bulk
density alone, via a decomposition-index proxy: lower bulk density
(fibric/undecomposed peat, ~0.05-0.1 g/cm^3) retains more water at both
potentials than higher bulk density (sapric/muck, ~0.2-0.35 g/cm^3),
interpolated linearly between literature-typical bracket values (fibric:
field capacity ~85%, wilting point ~45%; sapric: field capacity ~60%,
wilting point ~25%) and clamped to that bracket.

## Usage

``` r
estimate_organic_water_retention(db, property_name)
```

## Arguments

- db:

  Oven-dry bulk density (g/cm^3), one value per horizon.

- property_name:

  Either `"wthirdbar"` (field capacity) or `"wfifteenbar"` (wilting
  point).

## Value

Numeric vector of estimated water content (percent, matching
`wthirdbar_r`/ `wfifteenbar_r`'s SSURGO units), same length as `db`.

## Details

This is a documented approximation, not a calibrated pedotransfer
function - no single established organic-soil water-retention PTF exists
the way Saxton-Rawls exists for mineral soil. Revisit if/when KSSL
organic-horizon water-retention lab data becomes available for a real
fit. Used by
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)'s
water-retention branch, checked before Saxton-Rawls (which needs real
mineral texture and is meaningless for organic material).
