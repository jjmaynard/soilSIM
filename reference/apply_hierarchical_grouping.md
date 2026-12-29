# Apply Hierarchical Fallback Grouping for One Property

Keeps groups that are adequate for `property` (at least `min_profiles`
distinct cokeys, `min_obs` rows and a 20 cm depth range among non-NA
values) and relabels the rest through the fallback chain using each
row's own taxonomy: `fallback_particle_<taxpartsize>`,
`fallback_grtgroup_<taxgrtgroup>`, `fallback_suborder_<taxsuborder>`,
`fallback_order_<taxorder>`, then `fallback_general`. Any final group
that is still inadequate is merged into `general_pool`.

## Usage

``` r
apply_hierarchical_grouping(data, property, min_profiles, min_obs)
```

## Arguments

- data:

  Prepared training data with `soil_group`.

- property:

  Property column name.

- min_profiles, min_obs:

  Adequacy thresholds.

## Value

`data` with a `final_group` column.
