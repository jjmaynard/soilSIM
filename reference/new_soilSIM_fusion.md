# Multi-source raster fusion result

Wraps the per-property result list returned by the raster-fusion
orchestrator
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
(an internal function; elements include `prior` and `likelihood`, each
`list(values =, probs =)` of rasters, and `posterior`, plus `dist`,
`route`, `n_fallback_cells`). Adds a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method that
draws the prior, likelihood and posterior rasters with
[`terra::plot()`](https://rspatial.github.io/terra/reference/plot.html);
[`print()`](https://rdrr.io/r/base/print.html) uses the generic
`soilSIM_result` method.

## Usage

``` r
new_soilSIM_fusion(x)
```

## Arguments

- x:

  A list produced by a fusion orchestrator.

## Value

An object of class `soilSIM_fusion`.
