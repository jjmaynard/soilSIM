# Extract workflow components for validation

Picks the recognised elements out of `workflow_results`:
`simulation_data` (also stores the whole list as `monte_carlo_results`),
`integrated_data` (stored as `final_data`; replaces
`monte_carlo_results` by
`list(simulation_data = original_simulation_data, metadata = original_metadata)`),
`gp_models`, `correlation_matrices` and `training_data`. Data-frame
components get a shallow
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
check (a warning if it fails). Errors are caught and warned.

## Usage

``` r
extract_and_validate_components(workflow_results)
```

## Arguments

- workflow_results:

  List of workflow outputs.

## Value

Named list of the components found.
