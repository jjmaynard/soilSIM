# Load Configuration

Loads configuration from JSON or R files with validation and defaults.

## Usage

``` r
load_configuration(
  config_path,
  config_type = "auto",
  validate_config = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- config_path:

  Path to configuration file

- config_type:

  Configuration type ("json", "r", "auto")

- validate_config:

  Whether to validate the merged configuration (problems are logged as
  warnings; they never stop the load)

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

The configuration list, deep-merged over
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md).
A missing file returns
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md)
with a warning. `"r"` files are evaluated with
[`source()`](https://rdrr.io/r/base/source.html) and their last value is
used.
