# Disk Cache for Raster Fusion Fetch Results

Disk cache shared by the raster fusion pipeline:
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md)/[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/
[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)/`CACHE_TTL_SECONDS`
are called by
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)/
[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
(`R/core-fusion.R`),
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)/
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
(`R/adapter-ssurgo-simulate.R`), and (for OSD series horizons)
[`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md)
(`R/core-simulation.R`).

The implementation follows the disk-RDS cache pattern of
`R/adapter-ssurgo-acquire.R`'s
[`generate_ssurgo_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/generate_ssurgo_cache_key.md)/[`check_ssurgo_cache()`](https://jjmaynard.github.io/soilSIM/reference/check_ssurgo_cache.md)/
[`cache_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/cache_ssurgo_data.md)
(`digest`-based keying, age/TTL invalidation via file mtime),
generalized to the AOI/property-id/depth/kind shape the raster fusion
code uses.

Cache files (`<key>.rds`) live under
`tools::R_user_dir("soilSIM", "cache")` (the standard R \>= 4.0
per-package cache location) rather than a caller-supplied directory,
since the orchestrators' own calls (`cache_get(key, CACHE_TTL_SECONDS)`,
`cache_set(key, "ssurgo", data)`) don't thread a directory argument
through at all. There is no explicit purge function: staleness is
decided only by the TTL (`CACHE_TTL_SECONDS`, 30 days); delete files in
that directory to force a refresh.

Helpers layered on top (all internal):
[`mukey_grid_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/mukey_grid_cache_key.md)
and
[`ssurgo_tabular_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/ssurgo_tabular_cache_key.md)
(depth-independent keys),
[`wrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)/[`unwrap_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/wrap_percentile_list.md)/[`is_valid_percentile_list()`](https://jjmaynard.github.io/soilSIM/reference/is_valid_percentile_list.md)/
[`cache_get_valid_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/cache_get_valid_percentiles.md)
(percentile-list values), and
[`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)/[`unwrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)/[`is_valid_group_result()`](https://jjmaynard.github.io/soilSIM/reference/is_valid_group_result.md)/
[`cache_get_valid_group_result()`](https://jjmaynard.github.io/soilSIM/reference/cache_get_valid_group_result.md)
(whole fusion results).
