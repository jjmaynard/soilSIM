# Process SSURGO Data (Main Entry Point)

Cleans and standardizes the horizon data returned by
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
(its `ssurgo_data` element) and returns horizon-level, component-level
and combined views plus a quality report. Runs
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md),
[`process_ssurgo_components()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_components.md)
and
[`prepare_ssurgo_for_infill()`](https://jjmaynard.github.io/soilSIM/reference/prepare_ssurgo_for_infill.md);
the combined `processed_data` is the input the infilling functions
([`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md))
expect.

## Usage

``` r
process_ssurgo_data(
  raw_data,
  processing_options = list(),
  validate_results = TRUE,
  max_depth = DEFAULT_MAX_DEPTH_CM,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- raw_data:

  Raw SSURGO data from download functions

- processing_options:

  Named list overriding any of the defaults (all `TRUE`):
  `detect_unsuitable`, `advanced_cleaning`, `standardize_names`,
  `remove_invalid`, `calculate_derived`, `validate_logic`,
  `preserve_compatibility`. Merged over the defaults with
  [`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md).

- validate_results:

  Logical; validate processing results (default: TRUE). Validation also
  runs when `processing_options$validate_logic` is `TRUE` (its default),
  even if this is `FALSE`.

- max_depth:

  Maximum depth (cm) for processing (default: 250)

- verbose:

  Logical; provide detailed progress messages

## Value

List containing:

- processed_data: Combined processed data (compatible with infill
  functions)

- horizon_data: Processed horizon data

- component_data: Processed component data

- processing_metadata: Processing information and statistics

- validation_results: Data validation results

- quality_report: Comprehensive quality assessment

## Details

`unsuitable_horizon` is computed with
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
at its default `exclude_organic = FALSE`, so organic (O) horizons are
flagged unsuitable in the output; the infilling functions recompute the
flag with `exclude_organic = TRUE` and treat organic material as real,
infillable soil material. `max_depth` is applied to the horizon view
([`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md)),
whereas the combined `processed_data` is filtered by
[`prepare_ssurgo_for_infill()`](https://jjmaynard.github.io/soilSIM/reference/prepare_ssurgo_for_infill.md)
at `DEFAULT_MAX_DEPTH_CM` (250 cm). Per-property cleaning covers the
properties returned by
[`identify_soil_property_columns_working()`](https://jjmaynard.github.io/soilSIM/reference/identify_soil_property_columns_working.md)
(texture, bulk density, pH, CEC, om, rfv, water retention, awc, ksat,
fragvol); the chemistry columns `caco3`, `ec`, `ecec`, `gypsum` and
`sar` are cleaned later, inside
[`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md).

## See also

Other ssurgo-adapter:
[`add_range_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_range_rule.md),
[`add_relationship_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_relationship_rule.md),
[`apply_validation_rules()`](https://jjmaynard.github.io/soilSIM/reference/apply_validation_rules.md),
[`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md),
[`create_custom_property_config()`](https://jjmaynard.github.io/soilSIM/reference/create_custom_property_config.md),
[`create_validation_config()`](https://jjmaynard.github.io/soilSIM/reference/create_validation_config.md),
[`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md),
[`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md),
[`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md),
[`infill_water_retention_saxton_rawls_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_water_retention_saxton_rawls_integrated.md),
[`learn_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/learn_property_ranges.md),
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md),
[`process_ssurgo_components()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_components.md),
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md),
[`property_contextual_ranges()`](https://jjmaynard.github.io/soilSIM/reference/property_contextual_ranges.md),
[`summarize_unsuitable_horizons()`](https://jjmaynard.github.io/soilSIM/reference/summarize_unsuitable_horizons.md)
