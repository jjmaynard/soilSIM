# Safe Correlation

Numerically stable correlation calculation with handling for edge cases.

## Usage

``` r
safe_correlation(
  x,
  y = NULL,
  method = "pearson",
  handle_constant = "warn",
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- x:

  First variable, or (with `y = NULL`) a data frame/matrix whose numeric
  columns are correlated.

- y:

  Second variable (`NULL` for a correlation matrix of `x`).

- method:

  Correlation method (`"pearson"`, `"spearman"`, `"kendall"`). In matrix
  mode a Pearson result containing `NA`s is recomputed with Spearman.

- handle_constant:

  How to handle constant variables: `"remove"` drops constant columns
  (matrix mode), `"zero"` returns 0 for a constant pair, `"warn"` logs a
  warning (and returns 0 for a constant pair).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

A correlation coefficient (pair mode; `NA` if fewer than 3 complete
cases) or a correlation matrix (matrix mode; a 1x1 matrix when fewer
than 2 columns remain, an identity matrix if the computation fails).
