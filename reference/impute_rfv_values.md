# Impute Rock Fragment Volume (RFV) Values for One Row

Row-level RFV imputation: texture-informed defaults when `rfv_r` is
missing (0.5 percent when sand + silt + clay sum to 95-105, else 2
percent), an exact zero passed through as the degenerate triplet `0/0/0`
(a genuine zero-fragment horizon is a valid value, not a gap), a floor
for non-zero near-zero values (`0 < rfv_r <= 0.01` becomes 0.1 with
`_l = 0.05`, `_h = 0.5`), and otherwise a proportional-spread `_l/_h`
estimate (+/-30%, `_l` at least 0.05, `_h` at most 85; `rfv_r` clamped
to `[0.1, 85]`). Reported `_l`/`_h` values are replaced by this spread.

## Usage

``` r
impute_rfv_values(row)
```

## Arguments

- row:

  A one-row data frame or list with `claytotal_r`/`sandtotal_r`/
  `silttotal_r`/`rfv_r` fields.

## Value

A one-row data frame (all input fields carried through) with
`rfv_l`/`rfv_r`/`rfv_h` set.

## See also

Other ssurgo-adapter:
[`add_range_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_range_rule.md),
[`add_relationship_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_relationship_rule.md),
[`apply_validation_rules()`](https://jjmaynard.github.io/soilSIM/reference/apply_validation_rules.md),
[`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md),
[`create_custom_property_config()`](https://jjmaynard.github.io/soilSIM/reference/create_custom_property_config.md),
[`create_validation_config()`](https://jjmaynard.github.io/soilSIM/reference/create_validation_config.md),
[`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md),
[`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md),
[`infill_water_retention_saxton_rawls_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_water_retention_saxton_rawls_integrated.md),
[`learn_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/learn_property_ranges.md),
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md),
[`process_ssurgo_components()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_components.md),
[`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md),
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md),
[`property_contextual_ranges()`](https://jjmaynard.github.io/soilSIM/reference/property_contextual_ranges.md),
[`summarize_unsuitable_horizons()`](https://jjmaynard.github.io/soilSIM/reference/summarize_unsuitable_horizons.md)
