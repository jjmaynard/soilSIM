# Download SSURGO Tabular Data with Comprehensive Processing

Master SSURGO tabular download: resolves an area of interest to map unit
keys, runs one Soil Data Access (SDA) query for component, horizon,
rock-fragment (`chfrags`) and (optionally) restriction/texture rows,
aggregates rock-fragment volume to one value per horizon, flags
restrictive/organic/unsuitable horizons, recovers components that have
no horizon rows, validates the result, and optionally caches it on disk.
Internal (not exported); call it as
`soilSIM:::download_ssurgo_tabular()`. The AOI polygon is replaced by
its bounding box (EPSG:5070) before the mukey lookup.

## Usage

``` r
download_ssurgo_tabular(
  aoi_wkt,
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry", "ph1to1h2o", "cec7",
    "om", "wthirdbar", "wfifteenbar", "caco3", "ec", "ecec", "gypsum", "sar", "rfv"),
  include_restrictions = TRUE,
  cache_dir = NULL,
  force_download = FALSE,
  validate_data = TRUE,
  mukey_raster = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- aoi_wkt:

  Character. Well-Known Text (WKT) representation of the area of
  interest

- properties:

  Character vector. Soil properties to download. Default: c("sandtotal",
  "claytotal", "silttotal", "dbovendry", "ph1to1h2o", "cec7", "om",
  "wthirdbar", "wfifteenbar", "caco3", "ec", "ecec", "gypsum", "sar",
  "rfv"). Each needs a matching row in
  [`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)
  to reach the SQL query. "rfv" (rock fragment volume) is the one entry
  backed by the one-to-many `chfrags` child table rather than a plain
  `chorizon` column - see
  [`aggregate_rock_fragment_volume_working()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_rock_fragment_volume_working.md).

- include_restrictions:

  Logical. Whether to include horizon restriction data for unsuitable
  horizon detection (default: TRUE)

- cache_dir:

  Character. Directory for caching downloaded data (default: NULL for no
  caching)

- force_download:

  Logical. If TRUE, bypass cache and download fresh data (default:
  FALSE)

- validate_data:

  Logical. Perform comprehensive data validation (default: TRUE)

- mukey_raster:

  Optional, already-fetched
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  of mukey codes for this same AOI (e.g. from
  [`fetch_ssurgo_mukey_raster`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)) -
  passed through to
  [`process_aoi_and_get_mukeys_working`](https://jjmaynard.github.io/soilSIM/reference/process_aoi_and_get_mukeys_working.md)
  so it can skip its own independent
  [`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
  call. `NULL` (default): this function fetches its own grid.
  Raster-fusion callers that already fetched a mukey grid for the same
  AOI can pass it here to avoid a second network call.

- verbose:

  Logical. Provide detailed progress messages (default: FALSE)

## Value

List containing:

- ssurgo_data: Combined horizon and component data with restriction
  flags

- mu: Spatial map unit data (from soilDB::mukey.wcs)

- metadata: Download and processing metadata

- validation_results: Data validation results (if validate_data = TRUE)

- cache_info: Cache usage information (if caching enabled)

- components_missing_horizons: Data frame
  (`mukey`/`cokey`/`compname`/`comppct_l/r/h`), one row per component
  that has a real `comppct` but zero `chorizon` rows in SDA AND no AOI
  sibling (same `compname`) to recover a profile from - empty if none.
  Always empty for a cache hit (see Component recovery section below).

- components_recovered: Data frame
  (`mukey`/`cokey`/`compname`/`n_sibling_cokeys_used`), one row per
  component whose horizon profile WAS synthesized from AOI siblings -
  empty if none. Always empty for a cache hit (see Component recovery
  section below).

## Details

Property names in `properties` are matched exactly (no synonyms) against
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md);
names without a lookup row are silently left out of the SQL query.
Rock-fragment volume (`"rfv"`) is fetched from `chfrags`
(`fragvol_l/r/h` aliased to `rfv_l/r/h`) and summed per horizon by
[`aggregate_rock_fragment_volume_working()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_rock_fragment_volume_working.md);
a horizon with no `chfrags` rows gets an explicit
`rfv_l = rfv_r = rfv_h = 0`. The `unsuitable_horizon` column written
here comes from
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
with its default `exclude_organic = FALSE` (organic horizons are flagged
unsuitable); the infilling stage recomputes it with
`exclude_organic = TRUE`. Cache files are `.rds` files named from
digests of the AOI WKT, the sorted `properties` and the
`include_restrictions` flag, and are ignored once older than 30 days.

## Component recovery (on by default)

[`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)'s
`INNER JOIN chorizon` silently drops any real component with zero
`chorizon` rows in SDA - a common, verified SSURGO data-completeness
gap, especially for minor components. This function recovers such
components automatically: for each one, it searches this same AOI's own
fetched data for other cokeys sharing the missing component's `compname`
that DO have full horizon data, and averages their profiles (aligned by
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
group) to synthesize a representative one - see
[`synthesize_component_horizons_from_siblings()`](https://jjmaynard.github.io/soilSIM/reference/synthesize_component_horizons_from_siblings.md)'s
docs for the exact averaging rule. Synthesized rows are tagged
`component_synthesized = TRUE` and
`infill_method = "component_aoi_average"` in `ssurgo_data` for
traceability. A component with no AOI sibling to recover from is left
out of `ssurgo_data` but reported in `components_missing_horizons`
instead of vanishing with zero trace.

## Cache behavior

A cache hit returns the cached `ssurgo_data` exactly as it was written,
and always returns empty
`components_missing_horizons`/`components_recovered` placeholders (the
full data frames are not persisted). A cache file contains only what the
download that wrote it produced, so an entry written by an older version
has no synthesized components or rock-fragment values. Use
`force_download = TRUE` or clear `cache_dir` to refresh it.
