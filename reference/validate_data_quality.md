# Validate Data Quality

Composite data-quality assessment for soil data: missing-value
prevalence, numeric completeness, an informational IQR outlier count,
and consistency checks (required columns, duplicate rows), rolled into a
weighted score and a grade. Each step runs inside its own
[`tryCatch()`](https://rdrr.io/r/base/conditions.html).

## Usage

``` r
validate_data_quality(
  data,
  required_columns = character(0),
  numeric_columns = character(0),
  quality_thresholds = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Input soil data frame.

- required_columns:

  Character vector of columns that must be present; a missing one sets
  `consistency_summary$required_columns_present = FALSE` and lowers the
  consistency score.

- numeric_columns:

  Character vector of columns expected to be numeric; drives the
  numeric-completeness and outlier summaries (columns not in `data` are
  ignored).

- quality_thresholds:

  Optional list of thresholds expressed as FRACTIONS (not percent):
  `max_missing_percentage` (default 0.2; columns above it are flagged),
  `min_completeness` (default 0.8; the score cut-off for
  `validation_passed`), `max_outlier_percentage` (0.05) and
  `min_numeric_columns` (1). Omitted entries take the defaults; the last
  two are accepted but not currently used.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

A plain list with `overall_quality` (`score`, `grade`,
`validation_passed`, `component_scores` with `missing_data`,
`numeric_data`, `consistency`), `column_assessments` (always empty),
`missing_data_summary` (including a per-column `column_details` data
frame), `numeric_data_summary`, `outlier_summary` (`total_outliers`,
`outlier_columns`) and `consistency_summary`.

## Details

The score is
`0.4 * (1 - avg_missing_percentage) + 0.4 * numeric_score + 0.2 * consistency_score`,
where `numeric_score` is the mean completeness of `numeric_columns` (0.8
when none are requested) and `consistency_score` is 1, or 0.5 when a
required column is missing. Grades: `>= 0.9` "Excellent", `>= 0.8`
"Good", `>= 0.7` "Acceptable", `>= 0.6` "Needs Improvement", otherwise
"Poor". Outliers do not enter the score.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
