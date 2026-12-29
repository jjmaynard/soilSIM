# Standardize Property Names

Standardizes soil property names across different data sources using a
comprehensive mapping system.

## Usage

``` r
standardize_property_names(
  data,
  property_mapping = NULL,
  target_standard = "ssurgo",
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Input data with potentially inconsistent property names.

- property_mapping:

  Optional named list: canonical name -\> character vector of source
  names in priority order. The first source name present in `data` is
  renamed to the canonical name and any further present source names are
  dropped. Default: `get_default_property_mapping(target_standard)`.

- target_standard:

  `"ssurgo"` (canonical `_r` column names) or `"nrcs"`; any other value
  errors when `property_mapping` is `NULL`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`data` with standardized column names.
