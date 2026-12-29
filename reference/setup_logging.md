# Setup Logging

Initializes the package-wide logging configuration. The configuration is
stored in the process-global option `soil_workflow_log_config` (a list
with `log_file`, `log_level`, `include_timestamp`, `max_log_size`,
`start_time`) and stays in effect until it is overwritten; it is not
restored automatically. Without a call to this function the package logs
at the `"WARN"` level to the console only (see
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md)).

## Usage

``` r
setup_logging(
  log_file = NULL,
  log_level = "INFO",
  include_timestamp = TRUE,
  max_log_size = 10
)
```

## Arguments

- log_file:

  Log file path (`NULL` for console only). The directory is created if
  needed.

- log_level:

  Log level: `"DEBUG"`, `"INFO"`, `"WARN"` or `"ERROR"`.

- include_timestamp:

  Whether to include timestamps.

- max_log_size:

  Maximum log file size in MB before the file is rotated.

## Value

The logging configuration list (visibly).
