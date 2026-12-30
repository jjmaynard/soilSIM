# SOLUS100 as a Fusion Source

The likelihood adapter for
[`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md).
A fusion source is a list with `name`, `cache_kind` (must encode every
source setting that changes what `fetch()` returns), `variable(config)`
(the source variable `fetch()` reads for a config, which is part of its
cache key), `has_draws` and
`fetch(aoi_vect, configs, depth_windows, draws_for, joint)`. `fetch()`
returns `NULL` when the source cannot serve the request, otherwise
`list(percentiles=, draws=)`: `percentiles[[id]][["top-bottom"]]` is
`list(values=, probs=)` or `NULL`, in the units of the config's
`bounds`; `draws[["top-bottom"]]`, for sources with `has_draws`, is
`list(unit_raster=, property=, joint=)`, where `property[[id]]` and
`joint[[group]]` are lists keyed by map unit, holding a numeric vector
and a matrix (columns in member order).

## Usage

``` r
build_solus_likelihood_source()
```

## Value

A fusion source.

## Details

SOLUS100 reads each config's `solus_variable` and has no draws.
