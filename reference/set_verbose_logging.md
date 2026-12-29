# Temporarily raise the package's log verbosity for the duration of a call

Call at the top of a function with its own `verbose` argument,
immediately followed by
`on.exit(options(soil_workflow_log_config = <the returned value>), add = TRUE)`.
When `verbose = TRUE`, sets the shared `soil_workflow_log_config`
option's `log_level` to `raised_level` for the remainder of the calling
function's execution (restored via the caller's own
[`on.exit()`](https://rdrr.io/r/base/on.exit.html)), so every
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md)
call made during that call - including inside shared helpers that have
no `verbose` parameter of their own, and across file boundaries -
becomes visible. Nested calls compose: an outer `verbose = TRUE` keeps
everything below it visible even when an inner call's own `verbose` is
`FALSE`, because `verbose = FALSE` leaves the option unchanged. When
`verbose = FALSE` (the default everywhere) nothing changes and the
ambient default (see
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md))
applies.

## Usage

``` r
set_verbose_logging(verbose, raised_level = "INFO")
```

## Arguments

- verbose:

  Logical.

- raised_level:

  Log level to switch to when `verbose = TRUE` (default `"INFO"`).
  `"DEBUG"`-level detail is available through an explicit
  `setup_logging(log_level = "DEBUG")` call, not through the per-call
  `verbose` mechanism.

## Value

Invisibly, the log config in effect *before* this call (pass to
[`on.exit()`](https://rdrr.io/r/base/on.exit.html) to restore it). When
the option is unset this is the ambient default
`list(log_file = NULL, log_level = "WARN", include_timestamp = TRUE)`.

## Details

The level is assigned, not compared: `verbose = TRUE` while the level is
already `"DEBUG"` (from an explicit
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md))
sets it to `raised_level`, i.e. lowers it to `"INFO"` for the duration
of the call.
