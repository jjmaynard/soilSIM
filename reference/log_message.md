# Log Message

Level-filtered logging to the console and, optionally, a rotating log
file. Messages below the configured level are dropped, as are messages
with an unrecognized level. `"WARN"` and `"ERROR"` lines go to
[`stderr()`](https://rdrr.io/r/base/showConnections.html), the others to
standard output. The line format is
`[timestamp] [LEVEL] message [category] - details`.

## Usage

``` r
log_message(level, message, category = NULL, details = NULL)
```

## Arguments

- level:

  Log level ("DEBUG", "INFO", "WARN", "ERROR")

- message:

  Log message

- category:

  Message category (optional)

- details:

  Additional details (optional)

## Value

`NULL`, invisibly.

## Details

The configuration is read from the option `soil_workflow_log_config`
(see
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)).
When it is unset, the ambient level is `"WARN"`, so the package is quiet
by default; `INFO` and `DEBUG` narration is opt-in through a function's
own `verbose` argument (see
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md))
or an explicit
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)
call.
