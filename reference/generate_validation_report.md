# Generate Validation Report

Renders the result of
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
as an HTML, PDF or markdown report. HTML/PDF use `rmarkdown` (and
`tinytex` for PDF) when available and otherwise fall back to a
dependency-free rendering. Returns `FALSE` (with a logged error) instead
of throwing when the format is invalid or rendering fails.

## Usage

``` r
generate_validation_report(
  validation_results,
  output_format = "html",
  output_file = NULL,
  include_plots = TRUE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- validation_results:

  Results from
  [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md).

- output_format:

  Format for report: "html", "pdf", or "markdown".

- output_file:

  Output file path; `NULL` writes
  `soil_simulation_validation_<timestamp>.<output_format>` to the
  working directory (the extension is the format string, e.g.
  `.markdown`).

- include_plots:

  Whether to include diagnostic plots.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

`TRUE` if the report was written, `FALSE` otherwise.
