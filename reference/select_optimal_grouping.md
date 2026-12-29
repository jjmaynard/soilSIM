# Select Optimal Grouping Strategy

Walks the grouping hierarchy `soil_series` (`compname`),
`taxonomic_class` (`taxclname`), `particle_size` (`taxpartsize`),
`soil_grtgroup` (`taxgrtgroup`), `soil_suborder` (`taxsuborder`),
`soil_order` (`taxorder`), `none`, skipping strategies whose column is
absent, and returns the first one that yields at least `target_groups`
adequate groups. A group is adequate when it has at least `min_profiles`
distinct `cokey`s, at least `min_obs` rows and a `hzdept_r` range of at
least 20 cm. If no strategy reaches the target, the strategy with the
most adequate groups is returned (a warning is logged).

## Usage

``` r
select_optimal_grouping(
  data,
  min_profiles,
  min_obs,
  target_groups,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Input NRCS data

- min_profiles:

  Minimum profiles per group

- min_obs:

  Minimum observations per group

- target_groups:

  Minimum number of adequate groups desired

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

Selected grouping strategy name

## See also

Other gp-modeling:
[`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md),
[`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md),
[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md),
[`convert_to_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_property_matrices.md),
[`extract_depth_length_scale()`](https://jjmaynard.github.io/soilSIM/reference/extract_depth_length_scale.md),
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md),
[`fit_individual_gp_model()`](https://jjmaynard.github.io/soilSIM/reference/fit_individual_gp_model.md),
[`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md),
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md),
[`prepare_nrcs_training_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_nrcs_training_data.md),
[`validate_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/validate_gp_models.md),
[`validate_joint_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/validate_joint_correlation_structure.md)
