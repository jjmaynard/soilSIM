# Detect Multivariate Outliers

Mahalanobis-distance outlier detection across `properties` on complete
rows, guarding a non-positive-definite covariance matrix with
[`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html). The
cutoff is the chi-squared quantile at `mahalanobis_alpha`.

## Usage

``` r
detect_multivariate_outliers(data, properties, config)
```

## Arguments

- data:

  Input data frame.

- properties:

  Character vector of column names to include.

- config:

  List, flat or nested, optionally with `mahalanobis_alpha` (default
  0.975, i.e. flag the outer 2.5% via a chi-squared cutoff).

## Value

List with `outliers` (logical vector, `NA` for incomplete rows),
`n_outliers`, `method`, `threshold`.
