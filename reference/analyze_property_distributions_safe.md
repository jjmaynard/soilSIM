# Safe Property Distribution Analysis

Lightweight distribution step used when `use_enhanced_chain = FALSE`. It
does not fit distributions: for each property with at least
`config$minimum_observations` (flat key, default 10) finite values it
stores descriptive statistics.

## Usage

``` r
analyze_property_distributions_safe(data, properties, config, verbose = FALSE)
```

## Arguments

- data:

  Input data.

- properties:

  Character vector of properties to analyze.

- config:

  Analysis configuration (reads `minimum_observations` from the top
  level only).

- verbose:

  Logical; provide detailed progress messages.

## Value

`list(fitted_distributions=, distribution_tests=, summary=)`;
`fitted_distributions[[prop]]` is
`list(n_observations, mean, sd, min, max, median, q25, q75)`,
`distribution_tests` is always empty, `summary` is
`list(total_properties, analyzed_properties, minimum_observations)`.
