# Query SSURGO Database for Soil Data by Mukey

Queries the NRCS SSURGO database
(`mapunit`/`component`/`chorizon`/`chfrags`) through
[`soilDB::SDA_query()`](http://ncss-tech.github.io/soilDB/reference/SDA_query.md)
for horizon morphology, texture, bulk density, water-retention, and
rock-fragment-volume data for the given map unit key(s). Requires live
network access; the result is not cached.

## Usage

``` r
fetch_ssurgo_aws_data(mukeys)
```

## Arguments

- mukeys:

  A vector of string or numeric map unit keys (mukeys) representing the
  map units to retrieve data for.

## Value

A data frame, one row per horizon (per `cokey`, ordered by top depth),
with columns `mukey`, `cokey`, `compname`, `comppct_l/r/h`, `chkey`,
`hzname`, `hzdept_l/r/h`, `hzdepb_l/r/h`, `hzthk_l/r/h`,
`sandtotal_l/r/h`, `silttotal_l/r/h`, `claytotal_l/r/h`,
`dbovendry_l/r/h`, `wthirdbar_l/r/h`, `wfifteenbar_l/r/h` and the
aggregated `rfv_l/r/h`.

## Details

Rock fragment volume comes from the `chfrags` table (`fragvol_l/r/h`,
returned as `rfv_l/r/h`). A horizon can have several `chfrags` rows (one
per fragment class), so the values are summed per horizon (`chkey`) with
`na.rm = TRUE`; a horizon with no `chfrags` rows therefore comes back
with `rfv_l/r/h = 0`, not `NA`.

This is a deliberately narrow, AWS/depth-simulation-specific query and
does not reuse
[`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)
(R/adapter-ssurgo-acquire.R), which builds the much wider,
`properties`-driven column set used by
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
together with its own caching and component-recovery machinery.
