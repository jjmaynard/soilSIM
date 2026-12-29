# Default Statistical-Analysis Quality Thresholds

Thresholds in PERCENT units (unlike
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
whose thresholds are fractions): `max_missing_percentage = 20`,
`outlier_threshold = 3`, `min_sample_size = 10`,
`correlation_threshold = 0.95`. Used as the default `quality_thresholds`
of the statistics engine.

## Usage

``` r
get_default_quality_thresholds()
```

## Value

Named list.
