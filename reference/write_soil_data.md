# Write Soil Data

Standardized soil data writing with metadata and backup options.

## Usage

``` r
write_soil_data(
  data,
  file_path,
  file_type = "csv",
  include_metadata = TRUE,
  create_backup = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Data to write

- file_path:

  Output file path

- file_type:

  Output file type ("csv", "xlsx", "rds")

- include_metadata:

  Whether to include metadata

- create_backup:

  Whether to copy an existing file at `file_path` to a timestamped
  backup before overwriting it

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`TRUE` if the data was written, `FALSE` (after logging an error)
otherwise.

## Usage note

Internal (not exported; reach it with `soilSIM:::write_soil_data()`). No
other function in the package calls it. Excel output needs the
`openxlsx` package. See also
[`read_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/read_soil_data.md).
