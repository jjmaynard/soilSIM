# Finalize validation results

Adds `completion_time` and `validation_duration` (seconds, a `difftime`)
to `validation_metadata`.

## Usage

``` r
finalize_validation_results(validation_results, start_time)
```

## Arguments

- validation_results:

  Result list.

- start_time:

  [`Sys.time()`](https://rdrr.io/r/base/Sys.time.html) at the start of
  the run.

## Value

The updated list.
