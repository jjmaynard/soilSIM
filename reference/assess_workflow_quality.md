# Assess Workflow Quality

Combines the per-component quality scores (Monte Carlo, correlation, GP
models, soil science) into an overall score with a weighted mean
(falling back to an unweighted mean when the weights are a list, as the
defaults are), a grade, critical issues and a PASSED/FAILED status.

## Usage

``` r
assess_workflow_quality(
  validation_results,
  validation_config,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- validation_results:

  Complete validation results (the accumulating result list of
  [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)).

- validation_config:

  Validation configuration; reads `quality_weights` and
  `minimum_acceptable_score`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `quality_score`, `quality_grade`, `component_scores`,
`critical_issues`, `workflow_status`, `confidence_level`,
`assessment_metadata`.
