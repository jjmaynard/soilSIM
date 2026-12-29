# Track Progress

Throttled `INFO`-level progress line with a rough time-remaining
estimate (based on the option `progress_start_time`, which is set when a
call with `current == 1` passes the throttle). Silent unless the log
level allows `INFO` (see
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md)).

## Usage

``` r
track_progress(
  current,
  total,
  message = "Processing",
  update_frequency = 10,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- current:

  Current progress value

- total:

  Total expected value

- message:

  Progress message

- update_frequency:

  Update frequency (every nth call)

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`NULL`, invisibly.
