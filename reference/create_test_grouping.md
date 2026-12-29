# Build a Trial Grouping for Strategy Evaluation

Adds `test_group` for `strategy` and drops rows with a missing group
value (`"none"` puts every row in `"all_soils"`). Returns an empty data
frame for an unknown strategy or a missing column.

## Usage

``` r
create_test_grouping(data, strategy)
```

## Arguments

- data:

  NRCS data.

- strategy:

  Grouping strategy name.

## Value

Data frame with a `test_group` column (possibly empty).
