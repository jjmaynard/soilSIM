# Assemble the overall quality assessment

Assemble the overall quality assessment

## Usage

``` r
create_quality_assessment(
  overall_score,
  quality_grade,
  quality_scores,
  critical_issues,
  validation_config
)
```

## Arguments

- overall_score:

  Overall numeric score.

- quality_grade:

  Grade from
  [`determine_quality_grade()`](https://jjmaynard.github.io/soilSIM/reference/determine_quality_grade.md).

- quality_scores:

  Named list of component scores.

- critical_issues:

  Character vector of critical issues.

- validation_config:

  Configuration; `minimum_acceptable_score` (default 0.7) decides
  PASSED/FAILED.

## Value

List with `quality_score`, `quality_grade`, `component_scores`,
`critical_issues`, `workflow_status` ("PASSED"/"FAILED"),
`confidence_level` and `assessment_metadata`.
