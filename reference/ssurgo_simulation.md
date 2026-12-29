# Raster SSURGO Percentile Prior: Mukey Lookup and Monte Carlo Draws

The SSURGO half of the raster fusion prior/likelihood pipeline (see
`R/core-fusion.R`): given a
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
AOI, rasterizes SSURGO map units, Monte Carlo-simulates per-component
soil properties (via
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)/[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
in `R/core-simulation.R`), aggregates to a requested depth window, and
rasterizes per-mukey percentiles for
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
to consume.

Uses `R/core-correlations.R`'s
[`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)/[`.kssl_texture_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_texture_matrices.md)
genhz-keyed correlation matrices directly as
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)'s
`correlation_matrices`/ `txt_correlation_matrices` arguments (these back
`R/sysdata.rda`, built once via
`data-raw/build_kssl_reference_correlations.R`), and
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
for the generalized-horizon assignment.

[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)'s
(`R/adapter-ssurgo-acquire.R`) default `properties` and always-included
base columns (`comppct_l/r/h`, all `_l/_r/_h` horizon triplets) already
match
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)/[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)'s
expected SSURGO-stem input vocabulary directly - the only translation
table genuinely needed is
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
mapping a caller-facing property id to
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)'s
short-code *output* column name.

Organic (O) horizons are kept at their true depth (depth 0 is the true
ground surface); this pipeline never calls
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md).

Exported:
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md),
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
`SSURGO_SIM_PROPERTY_COLUMNS`,
[`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md).
Internal:
[`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md),
[`adjust_one_cokey_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/adjust_one_cokey_depth_trend.md),
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md),
[`aggregate_depth_window_by_replicate()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_depth_window_by_replicate.md),
[`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md),
[`rasterize_mukey_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/rasterize_mukey_percentiles.md),
[`percentiles_from_draws()`](https://jjmaynard.github.io/soilSIM/reference/percentiles_from_draws.md),
[`lookup_mukey_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_draws.md),
[`lookup_mukey_texture_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_texture_draws.md),
[`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md).
