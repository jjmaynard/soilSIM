# Handle Missing Values

Comprehensive missing value handling with multiple strategies.

## Usage

``` r
handle_missing_values(
  data,
  strategy = "interpolate",
  columns = NULL,
  group_by = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Input data frame.

- strategy:

  One of `"interpolate"` (default; linear, constant extrapolation at the
  ends), `"mean"`, `"median"`, `"forward_fill"`, or `"remove"`.
  `"remove"` returns a shorter vector than the column, so it cannot be
  used on a data-frame column that contains `NA`s.

- columns:

  Columns to process (`NULL` = all numeric columns).

- group_by:

  Optional grouping columns; when all exist in `data` the strategy is
  applied within each group.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`data` with the requested columns' missing values handled.
