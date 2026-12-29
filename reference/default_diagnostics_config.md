# Get Validation Defaults by Context

Returns default geometry-validation parameters (`area_limits`,
`complexity_limits`, `bounds_check`) for the `"geographic"`,
`"projected"` and `"custom"` validation contexts; any other value
returns a generic set. Despite its name it does not configure the
diagnostics functions.

## Usage

``` r
default_diagnostics_config(context, crs)
```

## Arguments

- context:

  Validation context: `"geographic"`, `"projected"` or `"custom"`
  (anything else returns the generic defaults).

- crs:

  Coordinate reference system (currently unused).

## Value

Named list with `area_limits`, `complexity_limits` and `bounds_check`;
the first and last can be `NULL` for the
`"projected"`/`"custom"`/generic contexts.

## Usage note

Fully implemented and exported, but not currently called from anywhere
else in the package (confirmed by source grep) - standalone public API,
not dead/broken code.
[`validate_wkt_geometry`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md)
(the package's live WKT validation entry point) hardcodes its own
context-appropriate defaults directly in its function signature rather
than calling this at runtime, so the two default sets should be kept in
sync by hand if either changes.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
