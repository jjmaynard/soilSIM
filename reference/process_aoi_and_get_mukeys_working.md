# Process AOI and Get Map Unit Keys

Converts the WKT AOI (EPSG:4326) to a terra vector, projects it to
EPSG:5070 and collapses it to its bounding-box polygon, then obtains the
gridded gSSURGO mukey coverage (via
[`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
unless `mukey_raster` is supplied) and its unique non-NA mukeys.

## Usage

``` r
process_aoi_and_get_mukeys_working(
  aoi_wkt,
  verbose = FALSE,
  mukey_raster = NULL
)
```

## Arguments

- aoi_wkt:

  Well-Known Text representation of area of interest

- verbose:

  Logical; provide progress messages

- mukey_raster:

  Optional, already-fetched
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  of mukey codes for this same AOI (e.g. from
  [`fetch_ssurgo_mukey_raster`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)).
  When supplied, this function skips its own
  [`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
  call entirely and derives `mu`/`mukey_list` directly from it. `NULL`
  (default): this function makes its own
  [`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
  call.

## Value

List with `aoi` (bounding-box polygon, EPSG:5070), `mu`
([`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of mukeys) and `mukey_list` (unique non-NA mukeys).
