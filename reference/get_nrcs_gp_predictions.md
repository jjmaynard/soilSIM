# Per-Property NRCS GP Predictions for One Cokey

Predicts the mapped regional model of `model_group` at `unique_depths`;
falls back to the cokey's own per-depth means
(`get_local_property_means()`) when no such model exists or prediction
fails.

## Usage

``` r
get_nrcs_gp_predictions(
  gp_models,
  available_properties,
  property_mapping,
  model_group,
  unique_depths,
  cokey_data
)
```

## Arguments

- gp_models:

  Fitted NRCS GP models.

- available_properties:

  Simulation property names.

- property_mapping:

  Result of
  [`get_nrcs_property_mapping()`](https://jjmaynard.github.io/soilSIM/reference/get_nrcs_property_mapping.md).

- model_group:

  GP model group of the cokey.

- unique_depths:

  Depths to predict at.

- cokey_data:

  Simulation rows (for the fallback means).

## Value

Named list of numeric vectors (one per property, length
`length(unique_depths)`).
