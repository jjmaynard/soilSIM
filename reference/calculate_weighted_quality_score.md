# Weighted overall quality score

[`weighted.mean()`](https://rdrr.io/r/stats/weighted.mean.html) of the
component scores with `weights[names(quality_scores)]` (missing weights
become `1 / n`); a neutral 0.5 when there are no scores. If `weights` is
a list (as
[`get_default_quality_weights()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_weights.md)
returns),
[`weighted.mean()`](https://rdrr.io/r/stats/weighted.mean.html) fails
and the function falls back to the unweighted mean, logging a warning.

## Usage

``` r
calculate_weighted_quality_score(quality_scores, weights)
```

## Arguments

- quality_scores:

  Named list of component scores.

- weights:

  Named numeric vector (or list) of weights.

## Value

Numeric overall score.
