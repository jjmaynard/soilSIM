# Query OSD Data and Convert Horizon Distinctness to Offset

Retrieves Official Series Description (OSD) data for the soil series
(component names) present in `horizon_data`, extracts horizon
distinctness, and converts the distinctness codes into boundary-offset
values via
[`aqp::hzDistinctnessCodeToOffset()`](https://ncss-tech.github.io/aqp/reference/hzDistinctnessCodeToOffset.html).

## Usage

``` r
query_osd_distinctness(horizon_data)
```

## Arguments

- horizon_data:

  Data frame containing SSURGO horizon data, with at least `compname`
  and `hzname` columns (`genhz` is derived when absent).

## Value

A data frame containing the following columns: - `id`: The soil
series/component name (upper-cased for rows that came from the OSD). -
`hzname`: The name of the soil horizon. - `distinctness`: The
boundary-distinctness term for the horizon (abrupt, clear, gradual,
diffuse, ...), possibly infilled. - `genhz`: The generalized horizon
designation. - `bound_sd`: The offset value derived from the
distinctness term.

## Details

OSD data is fetched through
[`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md)
(per-series disk cache). Horizon names are generalized with
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
(`O`/`A`/`E`/`B`/`C`/`Cr`/`R`, else `NA`); genhz values present in
`horizon_data` but absent from the OSD get placeholder rows, and
remaining `NA` distinctness values are filled by
[`infill_missing_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_distinctness.md).
The offsets from
[`aqp::hzDistinctnessCodeToOffset()`](https://ncss-tech.github.io/aqp/reference/hzDistinctnessCodeToOffset.html)
are very abrupt 0.25, abrupt 1, clear 2.5, gradual 7.5 and diffuse 10;
an unresolved (`NA`) distinctness becomes `0`.
