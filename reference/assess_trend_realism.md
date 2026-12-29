# Assess Depth-Trend Realism

Uses `assess_trend_monotonicity()` and `assess_realistic_values()`
(`core-gp.R`) to judge whether a predicted depth trend is realistic, and
counts values outside `criteria$realistic_ranges[[prop]]` when that
entry exists (otherwise counts non-finite predictions).

## Usage

``` r
assess_trend_realism(predictions, test_depths, prop, criteria)
```

## Arguments

- predictions:

  GP predictions at `test_depths`.

- test_depths:

  Depths predictions were made at.

- prop:

  Property name (matched against `criteria$realistic_ranges` and
  `assess_realistic_values()`'s built-in ranges).

- criteria:

  List, optionally with `realistic_ranges` (named list of
  `list(min=, max=)`).

## Value

List with `realistic_trend`, `constraint_violations`, `trend_quality`,
`realism_assessment`.
