# Assign Soil Groups from a Grouping Strategy

Adds `soil_group` from the taxonomy column belonging to `strategy`
(`compname`, `taxclname`, `taxpartsize`, `taxgrtgroup`, `taxsuborder` or
`taxorder`; `NA` becomes `"unknown"`). `"none"` gives `"all_soils"`. An
unrecognized strategy, or a missing column, falls back to `compname`,
then `taxclname`, else `"unknown"`.

## Usage

``` r
create_soil_groups(data, strategy)
```

## Arguments

- data:

  Training data frame.

- strategy:

  Grouping strategy name.

## Value

`data` with a `soil_group` column.
