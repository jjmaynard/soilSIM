# Assess Outlier Analysis Quality

Score `max(0, 1 - outlier_rate)`, where the rate is the overall outlier
count implied by
[`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md)'s
`summary` divided by the number of observations in its
`property_outliers`.

## Usage

``` r
assess_outlier_quality(outlier_analysis)
```

## Arguments

- outlier_analysis:

  Result of
  [`detect_comprehensive_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_comprehensive_outliers.md).

## Value

List with `quality_score`, `total_outliers`, `outlier_rate`.
