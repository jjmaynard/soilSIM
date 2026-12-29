# Execute the workflow validation pipeline

Runs, each `tryCatch`-guarded:
[`diagnose_simulation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation.md),
[`diagnose_correlation_structures()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_correlation_structures.md),
[`diagnose_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_gp_models.md)
and
[`diagnose_soil_science_realism()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_soil_science_realism.md)
(the last only when `final_data` exists); a missing component gives
`list(validation_skipped = TRUE)` and a failing step
`list(validation_failed = TRUE, error = <msg>)`. Results are stored as
`monte_carlo_validation`, `correlation_validation`,
`gp_models_validation` and `soil_science_validation`. Then computes
`performance_metrics`, `overall_assessment`
([`assess_workflow_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_workflow_quality.md)),
optional `diagnostic_plots` and `recommendations`.

## Usage

``` r
execute_validation_pipeline(
  validation_results,
  components,
  original_data,
  validation_config,
  generate_plots,
  output_dir
)
```

## Arguments

- validation_results:

  Result scaffold from
  [`initialize_validation_structure()`](https://jjmaynard.github.io/soilSIM/reference/initialize_validation_structure.md).

- components:

  Components from
  [`extract_and_validate_components()`](https://jjmaynard.github.io/soilSIM/reference/extract_and_validate_components.md).

- original_data:

  Original data for comparison.

- validation_config:

  Validation configuration (sub-configs `monte_carlo`, `correlation`,
  `gp_models`, `soil_science`).

- generate_plots:

  Whether to build diagnostic plots.

- output_dir:

  Directory for plot files, or `NULL`.

## Value

The updated `validation_results` list.
