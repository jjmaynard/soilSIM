# Export Workflow Metadata

Writes a JSON snapshot of a workflow run: `workflow_info` (timestamp, R
version, platform, versions of key dependencies), `execution_summary`,
`configuration`, `quality_assessment` and optionally `data_summary`.
Sections that cannot be found in `workflow_results` are filled with
`"Not available"`.

## Usage

``` r
export_workflow_metadata(
  workflow_results,
  output_path,
  include_data_summary = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- workflow_results:

  Workflow results (a list; the extractors look for
  `processing_metadata`, `validation_results`, `quality_report`,
  `processed_data`)

- output_path:

  Output file path

- include_data_summary:

  Whether to include data summaries

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`TRUE` if the file was written, `FALSE` (after logging an error)
otherwise.

## Usage note

Internal (not exported; reach it with
`soilSIM:::export_workflow_metadata()`). No other function in the
package calls it.
