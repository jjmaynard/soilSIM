# Monte Carlo simulation result

Wraps the list returned by
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md).
The contents do not change; the class adds
[`print()`](https://rdrr.io/r/base/print.html) (properties,
realizations, horizons, success rate, quality score, processing time),
[`summary()`](https://rdrr.io/r/base/summary.html) (adds the dimensions
of `simulation_data`),
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) (returns
`simulation_data`, flattening an array to long form) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (histogram of
one property's simulated values; needs ggplot2).

## Usage

``` r
new_soilSIM_simulation(x)
```

## Arguments

- x:

  A list produced by the Monte Carlo engine.

## Value

An object of class `soilSIM_simulation`.
