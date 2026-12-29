# Detect Outliers

Outlier detection using multiple methods.

## Usage

``` r
detect_outliers(data, method = "iqr", threshold = NULL, return_indices = FALSE)
```

## Arguments

- data:

  Numeric vector.

- method:

  `"iqr"` (default; outside `Q1 - k*IQR`, `Q3 + k*IQR`), `"zscore"`
  (`|z| > k`) or `"modified_zscore"`
  (`|0.6745 * (x - median) / MAD| > k`).

- threshold:

  The multiplier/cut-off `k`; `NULL` selects 1.5 (iqr), 3 (zscore) or
  3.5 (modified_zscore).

- return_indices:

  If `TRUE`, return [`which()`](https://rdrr.io/r/base/which.html)
  indices instead of a logical vector.

## Value

Logical vector (same length as `data`) or integer indices.
