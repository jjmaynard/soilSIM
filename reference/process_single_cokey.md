# Apply the Selected GP Adjustments to One Cokey

Returns `NULL` (so the cokey is dropped downstream) for fewer than two
rows or on error. Otherwise applies
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md)
(when `use_nrcs_gp`, using
[`match_simulations_to_nrcs_models()`](https://jjmaynard.github.io/soilSIM/reference/match_simulations_to_nrcs_models.md))
and then
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
(when `use_local_gp`) to the result, passing `config` to both.

## Usage

``` r
process_single_cokey(
  cokey_data,
  cokey,
  properties,
  gp_models,
  cokey_mapping,
  use_nrcs_gp,
  use_local_gp,
  preserve_correlations,
  config
)
```

## Arguments

- cokey_data:

  Simulation rows for this cokey.

- cokey:

  Cokey identifier.

- properties:

  Property columns to adjust.

- gp_models:

  Fitted NRCS GP models (or `NULL`).

- cokey_mapping:

  Cokey-to-group mapping (or `NULL`).

- use_nrcs_gp, use_local_gp:

  Which adjustments to run.

- preserve_correlations:

  Passed to the adjustment functions.

- config:

  Configuration list (see
  [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)).

## Value

Adjusted `cokey_data`, or `NULL`.
