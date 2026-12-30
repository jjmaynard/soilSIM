# Fuse an Already-Fetched Prior and Likelihood (Stage 1 fusion tail)

Aligns one property's prior and likelihood percentiles onto one grid,
attaches the prior's per-unit draws when supplied, fuses via
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
and assembles one leaf of a fusion run.

## Usage

``` r
stage1_fuse_prior_likelihood(
  property_config,
  prior,
  likelihood,
  unit_raster = NULL,
  unit_draws = NULL,
  verbose = TRUE,
  resampling = c("down", "up")
)
```

## Arguments

- property_config:

  As in
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md).

- prior, likelihood:

  The pre-alignment `list(values=, probs=)` percentile lists.

- unit_raster, unit_draws:

  The prior's categorical map-unit raster and a list of draws keyed by
  map unit; both are needed for raw-draws fusion, otherwise `NULL`.

- verbose:

  Passed through to
  [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md).

- resampling:

  Passed through to
  [`align_prior_likelihood()`](https://jjmaynard.github.io/soilSIM/reference/align_prior_likelihood.md).

## Value

[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)'s
return list
(`list(prior=, likelihood=, posterior=, dist=, dist_source=, skew_proxy=, route=, route_detail=, n_fallback_cells=)`).
