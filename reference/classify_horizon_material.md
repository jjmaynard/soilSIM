# Classify Horizon Material as Organic, Mineral, or Restrictive

The canonical, package-wide "is this organic material" signal. A horizon
is classified `"organic"` if EITHER the structural signal
(`hzname`/`desgnmaster` designates an O horizon) OR the compositional
signal (`om_col >= om_threshold`) fires. The rule is deliberately
inclusive rather than requiring both, because the two legitimately
disagree at the edges (an O-named horizon that still reports real
texture; a mineral-named horizon that is organic material by content,
per Soil Taxonomy's mineral/organic soil-material test). `"restrictive"`
(bedrock and the other rules of
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md))
always takes priority over `"organic"`: a rock horizon does not become
organic material because its name happens to contain an "O". Everything
else is `"mineral"`. The SSURGO infill pipeline uses this classification
(through the internal shorthand
[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md))
to choose organic-appropriate pedotransfer estimates and range limits.

## Usage

``` r
classify_horizon_material(
  data,
  hzname_col = "hzname",
  om_col = "om_r",
  om_threshold = ORGANIC_MATERIAL_OM_THRESHOLD
)
```

## Arguments

- data:

  Soil horizon data frame.

- hzname_col:

  Column with horizon designations (default `"hzname"`).

- om_col:

  Column with organic-matter percent (default `"om_r"`); ignored if
  absent.

- om_threshold:

  Compositional cutoff in percent organic matter (default `20`, the
  package constant `ORGANIC_MATERIAL_OM_THRESHOLD`).

## Value

Character vector, one of `"organic"`/`"mineral"`/`"restrictive"`, same
length as `nrow(data)`.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
