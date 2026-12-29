# Filter Valid Numeric Properties

Drops properties that are absent from `data` or have no finite values,
so downstream min/max/quantile calls do not warn on empty columns.

## Usage

``` r
filter_valid_numeric_properties(data, properties, verbose = FALSE)
```

## Arguments

- data:

  Input data frame.

- properties:

  Character vector of candidate property (column) names.

- verbose:

  Logical; log excluded properties.

## Value

Character vector: the subset of `properties` present in `data` with at
least one finite value.
