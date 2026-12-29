# Confidence in the overall score

`mean * (1 - min(variance, 0.2))` of the component scores, clamped to
`[0, 1]`; 0.5 when there are no scores.

## Usage

``` r
calculate_confidence_level(quality_scores)
```

## Arguments

- quality_scores:

  Named list of component scores.

## Value

Numeric confidence in `[0, 1]`.
