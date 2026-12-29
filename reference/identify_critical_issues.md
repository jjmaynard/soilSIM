# Identify critical issues

Flags `validation_failed` in the four `*_validation` slots, an existing
`overall_assessment$quality_score` below 0.6 (empty at the time the
pipeline calls it), and any slot whose `data_quality` did not pass.

## Usage

``` r
identify_critical_issues(validation_results, validation_config)
```

## Arguments

- validation_results:

  Accumulated validation results.

- validation_config:

  Validation configuration (unused).

## Value

Character vector of issue descriptions.
