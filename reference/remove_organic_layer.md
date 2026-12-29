# Remove Organic Layers and Re-Anchor Depths (Opt-In)

Removes rows with organic horizons (where `hzname` contains a capital
"O", matched case-sensitively anywhere in the name) and recalculates the
remaining horizons' depths within each `cokey` group so they stay
cumulative and re-anchored to 0, preserving each horizon's thickness.

## Usage

``` r
remove_organic_layer(df)
```

## Arguments

- df:

  A data frame containing soil horizon data, with columns `cokey`,
  `hzname`, `hzdept_r`, `hzdepb_r`, and optionally `hzdept_l`,
  `hzdepb_l`, `hzdept_h`, `hzdepb_h`.

## Value

A data frame with organic layers removed and depths adjusted within each
`cokey` group, except groups whose organic material is too thick to be
surface litter (see above), which are returned unchanged.

## Details

**Not used by this package's default simulation pipeline**
([`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
never calls this). It is an opt-in utility for callers who specifically
want a mineral-surface-datum convention - depths measured from the top
of the *mineral* soil, with thin surface litter excluded from the
origin - rather than this package's default convention of depth 0
meaning the true ground surface, organic material included.

The package's own infill/simulation pipeline instead represents organic
horizons (thin or thick) at their true depth with organic-appropriate
property estimates - see
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)/[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
(R/utils.R) and
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)'s
organic branches (R/adapter-ssurgo-infill.R). Re-anchoring is wrong for
genuine organic soil material (a Histosol/muck/peat profile, not surface
litter): stripping, e.g., a 183 cm O horizon would shift the mineral
horizon beneath it up to depth 0, so a `[0, 5]` query would return that
deep mineral horizon's properties instead of the organic horizon's. For
that reason, a `cokey` group whose combined organic thickness is 20 cm
or more (`ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM`, an internal constant)
is returned unchanged; only thinner, surface-litter-scale organic
material is stripped and re-anchored. A group that is entirely thin
organic material yields zero rows.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
