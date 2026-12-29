# Build a cache key for one AOI's raw SSURGO tabular download (depth-independent)

[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
(`R/adapter-ssurgo-acquire.R`) takes no depth-window argument - it
fetches every horizon for every AOI mukey; depth filtering happens
later, per call, in
[`aggregate_depth_window_by_replicate()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_depth_window_by_replicate.md).
The downloaded tabular data therefore depends only on the AOI (and the
fixed default `properties` list every call site uses), not on any depth
window. The key uses fixed sentinel depths (`0`, `0`), id
`"ssurgo_tabular"` and kind `"ssurgo_tabular"`, so one AOI's tabular
download is shared by every depth window and by every orchestrator (e.g.
a
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
wide-span simulation and a later single-window
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
call). Mirrors
[`mukey_grid_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/mukey_grid_cache_key.md).

## Usage

``` r
ssurgo_tabular_cache_key(aoi_vect)
```

## Arguments

- aoi_vect:

  A
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  (single-feature AOI).

## Value

A character string, safe for use as a filename.
