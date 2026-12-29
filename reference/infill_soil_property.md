# Main Soil Property Infilling Function

Core per-property infilling function. Fills missing representative
(`_r`) values with a six-strategy recovery hierarchy and then fills the
`_l`/`_h` range values. Restrictive layers (R, Cr/Cd/Cx,
fragipan/duripan, cemented; see
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md))
are neither infilled nor used as sources. Organic (O) horizons are
treated as real material: `unsuitable_horizon` is recomputed with
`exclude_organic = TRUE`, and organic rows receive organic-appropriate
estimates (see
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)).
Internal; reached through
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md).

## Usage

``` r
infill_soil_property(
  df,
  property_name,
  property_config = NULL,
  max_depth = DEFAULT_MAX_DEPTH_CM,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- df:

  Input soil data frame

- property_name:

  Name of the property to infill

- property_config:

  Optional property configuration

- max_depth:

  Maximum depth for infilling (default: 250 cm)

- verbose:

  Whether to provide detailed progress messages

## Value

Data frame with the `<property>_r` (and `_l`/`_h`) columns infilled
where possible, plus `unsuitable_horizon`, `infill_method` and
`property_data_complete` columns.

## Details

Strategies, each applied only to cells the previous one left missing:
(1) horizon-name matching, (2) depth-weighted averaging within 20 cm,
(3) within-component interpolation (per `cokey` group, via
[`process_property_group()`](https://jjmaynard.github.io/soilSIM/reference/process_property_group.md));
(4) cross-component interpolation within 15 cm and (5) related-property
estimation (whole data frame); (6) group-mean fallback (per group).
`property_name = "rfv"` is dispatched to
[`infill_rfv_property_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_rfv_property_integrated.md)
instead. Each filled cell is tagged in the `infill_method` column.
