# Raster SOLUS Percentile Likelihood

The SOLUS100 half of the raster fusion prior/likelihood pipeline (see
`R/core-fusion.R`): fetches SOLUS100 low/prediction/high rasters via
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
for a requested depth window, in the `list(values=, probs=)` shape
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
expects.

[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)'s
output-layer-naming assumption
(`paste0(solus_variable, "_", depth_slice, "_cm_", suffix)`) is verified
against a live
[`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
call for `output_type` `"prediction"` / `"95% low prediction interval"`
/ `"95% high prediction interval"` (suffixes `p`/`l`/`h`).

`solus_variable` is a direct per-call argument (there is no global
property registry). Note that `awc` is not a valid `fetchSOLUS()`
variable. SOLUS100's native depth slices are the single depths
`c(0, 5, 15, 30, 60, 100, 150)` cm; a requested `[top, bottom]` window
is reduced to a trapezoidal depth-average over them
([`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md)).

Exported:
[`closest_solus_depth_slice()`](https://jjmaynard.github.io/soilSIM/reference/closest_solus_depth_slice.md),
[`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
[`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md),
[`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
[`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md).
Internal:
[`fetch_solus_low_pred_high_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high_multiproperty.md),
[`fetch_solus_site_level()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_site_level.md),
[`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md),
`SOLUS_RESTRICTION_CENSOR_CM`.
