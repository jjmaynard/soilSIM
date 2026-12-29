# Safe Outlier Detection

Lightweight outlier step used when `use_enhanced_chain = FALSE`: IQR
method only (threshold 1.5), applied to the finite values of each
property with at least `config$minimum_observations` (flat key, default
10) values.

## Usage

``` r
detect_comprehensive_outliers_safe(data, properties, config, verbose = FALSE)
```

## Arguments

- data:

  Input data.

- properties:

  Character vector of properties to check.

- config:

  Analysis configuration (reads `minimum_observations` from the top
  level only).

- verbose:

  Logical; provide detailed progress messages.

## Value

`list(property_outliers=, summary=)`; `property_outliers[[prop]]` is
`list(n_outliers, outlier_rate, total_observations)` and `summary` is
`list(total_outliers, properties_analyzed)`.
