# Build a cache key for one AOI's SSURGO mukey grid (depth-independent)

A mukey raster depends only on the AOI, not on any depth window, unlike
the cached content of
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md)'s
other callers (percentile-value rasters, aggregated draws). This calls
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md)
with fixed sentinel depths (`0`, `0`) and id `"mukey"`, so every
mukey-grid request for the same AOI maps to the same key (kind
`"mukey_grid"`) regardless of the depth window the caller works with.
[`ssurgo_tabular_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/ssurgo_tabular_cache_key.md)
applies the same pattern to the raw tabular download.

## Usage

``` r
mukey_grid_cache_key(aoi_vect)
```

## Arguments

- aoi_vect:

  A
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  (single-feature AOI).

## Value

A character string, safe for use as a filename.
