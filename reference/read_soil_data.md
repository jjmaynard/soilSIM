# Read Soil Data

Robust soil data reading with automatic format detection and validation.

## Usage

``` r
read_soil_data(
  file_path,
  file_type = "auto",
  validate_on_load = TRUE,
  sheet_name = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- file_path:

  Path to data file

- file_type:

  File type ("auto", "csv", "xlsx", "rds", "txt")

- validate_on_load:

  Whether to validate data after loading

- sheet_name:

  Sheet name for Excel files

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

The loaded data frame. With `validate_on_load`, a warning is logged (the
data is still returned) when
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
scores it below 0.7.

## Usage note

Internal (not exported; reach it with `soilSIM:::read_soil_data()`). No
other function in the package calls it. `"auto"` maps the extensions
csv, xlsx/xls, rds and txt (tab-separated) and treats anything else as
csv. Excel needs the `readxl` package. See also
[`write_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/write_soil_data.md).
