# Get Predefined Property Sets

Returns property lists for common soil data sources: `"ssurgo"` (the
`Property` column of
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md):
`sandtotal`, `claytotal`, `silttotal`, `dbovendry`, `ph1to1h2o`, `cec7`,
`om`, `wthirdbar`, `wfifteenbar`, `caco3`, `ec`, `ecec`, `gypsum`,
`sar`, `rfv`), `"nrcs"`, `"laboratory"` and `"basic"`. An unknown source
logs a warning and returns `character(0)`.

## Usage

``` r
predefined_properties(source_name)
```

## Arguments

- source_name:

  Name of the property source (case-insensitive)

## Value

Vector of property names

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
