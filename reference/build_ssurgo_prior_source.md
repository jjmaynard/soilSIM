# SSURGO as a Fusion Source

The prior adapter for
[`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md);
see
[`build_solus_likelihood_source()`](https://jjmaynard.github.io/soilSIM/reference/build_solus_likelihood_source.md)
for what a fusion source is. One `fetch()` fetches the mukey raster and
runs one Monte Carlo simulation covering every config and depth window.
The simulated property is the config's `solus_variable`, or its `id`
when that is absent.

## Usage

``` r
build_ssurgo_prior_source(
  n_mc = 1000,
  seed = NULL,
  parallel = FALSE,
  n_cores = NULL
)
```

## Arguments

- n_mc, seed, parallel, n_cores:

  Passed to
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md).
  `n_mc` and `seed` are part of the source's `cache_kind`.

## Value

A fusion source.
