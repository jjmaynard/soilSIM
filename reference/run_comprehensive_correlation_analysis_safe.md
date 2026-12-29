# Run Comprehensive Correlation Analysis (Safe Version)

Lightweight correlation step used by
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
when `use_enhanced_chain = FALSE`. Computes one global correlation
matrix per method with
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md)
(constant columns handled as `"warn"`); no eigen diagnostics and no
stratified or texture blocks. Returns the empty skeleton (with a
warning) when fewer than two properties or no non-empty rows are
available.

## Usage

``` r
run_comprehensive_correlation_analysis_safe(
  data,
  methods,
  config,
  available_properties,
  verbose = FALSE
)
```

## Arguments

- data:

  Input data.

- methods:

  Character vector of correlation methods (e.g.
  `c("pearson","spearman")`).

- config:

  Analysis configuration (unused by this variant).

- available_properties:

  Character vector of properties to correlate.

- verbose:

  Logical; provide detailed progress messages.

## Value

`list(matrices=, summary=, validation=)`; each `matrices[[method]]` is
`list(matrix, method, n_variables, n_observations)`, `summary` is
`list(n_matrices, methods_used, n_properties, n_observations)`, and
`validation` is an empty list.
