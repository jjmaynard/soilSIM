# Stop When a Composition Group Member Has No Property Config

Stop When a Composition Group Member Has No Property Config

## Usage

``` r
validate_group_members(caller, group, member_ids, property_configs)
```

## Arguments

- caller:

  Function name used in the error message.

- group:

  Composition group name.

- member_ids:

  The group's member ids.

- property_configs:

  Named list of property configs.

## Value

`NULL`, invisibly; errors when a member id is not a name of
`property_configs`.
