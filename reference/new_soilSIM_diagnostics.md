# Diagnostic report

Wraps the list returned by
[`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md).
Adds [`print()`](https://rdrr.io/r/base/print.html) (status, quality
score, section names) and
[`summary()`](https://rdrr.io/r/base/summary.html) (adds component
scores, the number of critical issues and up to ten recommendations).

## Usage

``` r
new_soilSIM_diagnostics(x)
```

## Arguments

- x:

  A diagnostic-report list.

## Value

An object of class `soilSIM_diagnostics`.
