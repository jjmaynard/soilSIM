# Check Required Columns

Validates that required columns exist and have appropriate data types.

## Usage

``` r
check_required_columns(data, column_specifications, strict_mode = TRUE)
```

## Arguments

- data:

  Input data frame.

- column_specifications:

  Named list keyed by column name; each entry may hold `$type`, the
  expected `class(x)[1]` string.

- strict_mode:

  If `TRUE`, also compare each present column's class with `$type`.

## Value

List with `missing_columns` (character), `type_mismatches` (character,
entries like `"col (expected: numeric, actual: character)"`) and
`validation_passed` (logical).

## Usage note

Internal (not exported; reach it with
`soilSIM:::check_required_columns()`). No other function in the package
calls it. It performs no logging.
