# Validate Numeric Ranges

Validates that numeric properties fall within realistic ranges.

## Usage

``` r
validate_numeric_ranges(data, property_ranges, action = "warn")
```

## Arguments

- data:

  Input data frame.

- property_ranges:

  Named list keyed by column name; each entry is `list(min = , max = )`.
  Only numeric columns present in `data` are checked.

- action:

  Action for out-of-range values: `"warn"` (log a warning and continue),
  `"error"` (stop at the first offending property), or `"clip"` (clamp
  the offending values in `corrected_data`).

## Value

List with `range_violations` (per property: `n_violations`,
`violation_indices`, `out_of_range_values`) and `corrected_data`
(identical to `data` unless `action = "clip"`).
