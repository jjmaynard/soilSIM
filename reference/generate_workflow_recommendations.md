# Workflow recommendations

Adds "Consider improving overall workflow quality" when the overall
score is below 0.8 and "Address critical issues identified in
validation" when critical issues exist.

## Usage

``` r
generate_workflow_recommendations(validation_results)
```

## Arguments

- validation_results:

  Accumulated validation results.

## Value

Character vector of recommendations (possibly empty).
