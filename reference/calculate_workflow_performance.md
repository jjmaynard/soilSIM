# Calculate Workflow Performance

Performance metrics from `components` (fraction of the extracted
components that are non-`NULL`) and `validation_results` (fraction of
`*_validation` slots that neither were skipped nor failed; the empty
scaffold slot `gp_model_validation` counts as covered).

## Usage

``` r
calculate_workflow_performance(components, validation_results)
```

## Arguments

- components:

  Extracted workflow components (named list, possibly with `NULL`
  entries for components that could not be extracted).

- validation_results:

  Accumulated validation results, with one `<step>_validation` entry per
  pipeline step.

## Value

List with `processing_efficiency`, `validation_coverage`,
`overall_performance` ("good" when the mean is at least 0.7, "poor", or
"unknown").
