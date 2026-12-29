# Fetch OSD horizon distinctness data for a set of soil series names, with per-series caching

[`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
is a live network call. Multiple profiles/components in the same
mukey/AOI frequently share the same series name, so fetching
unconditionally on every call would re-request identical data. This
wrapper caches each series' raw `id`/`hzname`/`distinctness` rows on
disk with
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
(R/cache.R; the same raster-cache directory, default 30-day TTL, and RDS
files as the AOI-keyed raster fetches), one entry per series under the
key `"osd_series_"` + the MD5 digest of the upper-cased series name, and
fetches only the series not already cached (in a single
[`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
call).

## Usage

``` r
fetch_osd_horizons_cached(compnames)
```

## Arguments

- compnames:

  Character vector of soil series names, as would be passed directly to
  [`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md).

## Value

A data frame with columns `id`, `hzname`, `distinctness` - one row per
horizon, across all requested series (any already-cached plus any newly
fetched).

## Series-name casing

[`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
returns its `id` column upper-cased regardless of the requested case
(e.g. requesting `"amador"` returns rows with `id == "AMADOR"`).
Splitting a combined multi-series fetch into per-series cache entries is
therefore done by case-insensitive matching on `id`, and callers that
join the result by series name (as
[`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
does) must compare case-insensitively.
[`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)
joins by `genhz` only and is unaffected. A series with no OSD rows is
cached as an empty data frame.
