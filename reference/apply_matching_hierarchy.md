# Fill GP Model Groups for Simulated Cokeys

Assigns `gp_model_group` in priority order: `compname` match,
`taxclname` match, the four `fallback_*` groups built from the row's
taxonomy, `fallback_general`, `general_pool`, and finally the first
available group, so no value remains `NA`.

## Usage

``` r
apply_matching_hierarchy(cokey_to_model_map, available_groups)
```

## Arguments

- cokey_to_model_map:

  Data frame with `sim_cokey`, `gp_model_group` (NA) and taxonomy
  columns.

- available_groups:

  Group names present in the fitted models for the property.

## Value

`cokey_to_model_map` with `gp_model_group` filled.
