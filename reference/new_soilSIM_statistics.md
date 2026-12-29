# Descriptive-statistics result

Wraps the list returned by
[`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md).
Adds a [`print()`](https://rdrr.io/r/base/print.html) method (number of
properties analyzed, quality score, number of correlation groups).

## Usage

``` r
new_soilSIM_statistics(x)
```

## Arguments

- x:

  A list produced by
  [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md).

## Value

An object of class `soilSIM_statistics`.
