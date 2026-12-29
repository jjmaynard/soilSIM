# Aggregate Rock Fragment Volume

Sums `rfv_l`/`rfv_r`/`rfv_h` over every `chfrags` record of a horizon
(`chkey`). A horizon can have several records (size classes, fragment
kinds), with or without a fragment size. Each record is counted once,
identified by `chfragskey`, which removes the fan-out of the other
one-to-many joins. A total is `NA` when no record reports that value,
and is capped at 95, the upper limit
[`apply_basic_range_limits()`](https://jjmaynard.github.io/soilSIM/reference/apply_basic_range_limits.md)
accepts. A horizon with no `chfrags` record (genuinely 0% rock
fragments) gets `rfv_l = rfv_r = rfv_h = 0`, not `NA`, so
[`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
does not estimate a value for it.

## Usage

``` r
aggregate_rock_fragment_volume_working(ssurgo_data, verbose = FALSE)
```

## Arguments

- ssurgo_data:

  SSURGO data frame with `chkey`, `chfragskey` and `rfv_*` columns

- verbose:

  Logical; provide progress messages

## Value

Data frame with the horizon totals in `rfv_*`, without the `chfragskey`
column and the rows that differed only by it
