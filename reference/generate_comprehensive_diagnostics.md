# Generate diagnostic plots across all validated workflow components

Builds plots from `components` (the upstream workflow outputs) and
`validation_results` (this file's assessments). Each of the 5 categories
is independently `tryCatch`-wrapped, so a missing or malformed component
(or a missing Suggests package) degrades that one category to an empty
list rather than failing the whole call.

## Usage

``` r
generate_comprehensive_diagnostics(components, validation_results, output_dir)
```

## Arguments

- components:

  From extract_and_validate_components(): may contain simulation_data,
  monte_carlo_results, final_data, gp_models, correlation_matrices,
  training_data.

- validation_results:

  The accumulating validation_results list built by
  execute_validation_pipeline() (soil_science_validation,
  overall_assessment, etc.).

- output_dir:

  If non-NULL, each ggplot is additionally saved there as a PNG (the
  correlation plot is always written to a PNG, in `output_dir` or
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html)); if `NULL` the
  plot objects are returned.

## Value

List with monte_carlo_plots, correlation_plots, gp_model_plots,
soil_science_plots, summary_plots (each a named list of plot objects or
file paths, empty if that category's data wasn't available), and
plot_generation_status.
