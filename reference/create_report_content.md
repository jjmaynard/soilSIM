# Assemble report content

Assemble report content

## Usage

``` r
create_report_content(validation_results, include_plots)
```

## Arguments

- validation_results:

  Result of
  [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md).

- include_plots:

  Whether to include `diagnostic_plots`.

## Value

List with `executive_summary`, `detailed_results`, `plots`,
`recommendations`, `metadata`.
