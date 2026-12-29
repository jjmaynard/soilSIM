# Stratified GP depth-model set

Wraps the list returned by
[`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
(one entry per property, plus `model_summary`). Adds
[`print()`](https://rdrr.io/r/base/print.html),
[`predict()`](https://rdrr.io/r/stats/predict.html)
([`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md))
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (fitted
depth trend; needs ggplot2).

## Usage

``` r
new_soilSIM_gp_models(x)
```

## Arguments

- x:

  A list produced by
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md).

## Value

An object of class `soilSIM_gp_models`.
