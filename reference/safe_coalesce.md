# Safe Coalesce

Safely coalesces values from multiple columns, handling different data
types and missing values.

## Usage

``` r
safe_coalesce(data, column_names, target_type = "numeric", default_value = NA)
```

## Arguments

- data:

  Input data frame.

- column_names:

  Character vector of candidate column names in priority order (names
  not in `data` are ignored).

- target_type:

  `"numeric"`, `"character"` or `"logical"`; each column is coerced to
  it.

- default_value:

  Value used where every candidate is `NA` (or, for non-numeric targets,
  empty).

## Value

Vector of length `nrow(data)`; all `default_value` (with a warning) if
no candidate column exists.
