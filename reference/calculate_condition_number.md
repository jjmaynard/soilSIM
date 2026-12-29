# Condition Number of a Correlation Matrix

Ratio of the largest to the smallest eigenvalue above 1e-12.

## Usage

``` r
calculate_condition_number(matrix)
```

## Arguments

- matrix:

  Square numeric matrix.

## Value

Numeric condition number; `NA` if `matrix` is not square, `Inf` if no
eigenvalue exceeds 1e-12.
