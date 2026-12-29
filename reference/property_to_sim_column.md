# Map a Property Id to its Simulated-Data Column Name

Map a Property Id to its Simulated-Data Column Name

## Usage

``` r
property_to_sim_column(property_id)
```

## Arguments

- property_id:

  One of `"ph"`, `"ph1to1h2o"`, `"bulk_density"`, `"dbovendry"`,
  `"soc"`, `"om"`, `"cec"`, `"cec7"`, `"clay"`,
  `"claytotal"`/`"clay_total"`, `"sand"`, `"sandtotal"`/`"sand_total"`,
  `"silt"`, `"silttotal"`/`"silt_total"`,
  `"rock_fragments"`/`"rfv"`/`"fragvol"`,
  `"wthirdbar"`/`"water_retention_third_bar"`/`"wr_3b"`,
  `"wfifteenbar"`/`"water_retention_15_bar"`/`"wr_15b"`, or `"caco3"`,
  `"ec"`, `"ecec"`, `"gypsum"`, `"sar"`.

## Value

The corresponding column name in
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)'s
output (one of `"ph"`, `"db"`, `"soc"`, `"cec"`, `"clay_total"`,
`"sand_total"`, `"silt_total"`, `"rfv"`, `"wr_3b"`, `"wr_15b"`,
`"caco3"`, `"ec"`, `"ecec"`, `"gypsum"`, `"sar"`).
[`stop()`](https://rdrr.io/r/base/stop.html)s on an unrecognized id.
Note that `"om"` maps to the SOC column (SSURGO organic matter is
converted to SOC-scale inside
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)).

## See also

Other raster-fusion:
[`CACHE_TTL_SECONDS`](https://jjmaynard.github.io/soilSIM/reference/CACHE_TTL_SECONDS.md),
[`SSURGO_SIM_PROPERTY_COLUMNS`](https://jjmaynard.github.io/soilSIM/reference/SSURGO_SIM_PROPERTY_COLUMNS.md),
[`align_percentile_probs()`](https://jjmaynard.github.io/soilSIM/reference/align_percentile_probs.md),
[`build_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/build_cache_key.md),
[`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md),
[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md),
[`check_metalog_feasibility_raster()`](https://jjmaynard.github.io/soilSIM/reference/check_metalog_feasibility_raster.md),
[`closest_solus_depth_slice()`](https://jjmaynard.github.io/soilSIM/reference/closest_solus_depth_slice.md),
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md),
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
[`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md),
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md),
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
[`fit_beta_mle_newton_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mle_newton_raster.md),
[`fit_beta_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_beta_mom_raster.md),
[`fit_gamma_mom_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_gamma_mom_raster.md),
[`fit_metalog_linear_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_metalog_linear_raster.md),
[`fit_normal_raster()`](https://jjmaynard.github.io/soilSIM/reference/fit_normal_raster.md),
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md),
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md),
[`quantile_metalog_linear_with_fallback_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_with_fallback_raster.md),
[`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md),
[`remarginalize_ensemble_to_posterior()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_ensemble_to_posterior.md),
[`resolve_property_dist()`](https://jjmaynard.github.io/soilSIM/reference/resolve_property_dist.md),
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
[`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)
