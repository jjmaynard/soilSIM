# Turn a Fusion Run's Request into Posteriors

Combines one prior source with one likelihood source for several
properties and depth windows. Only source inputs are disk-cached, under
each source's `cache_kind`; posteriors are always re-fused. Each
source's `fetch()` is called at most once, for what the cache lacks. A
property fused against the prior's draws never reads a cached prior, so
percentiles and draws come from one `fetch()`. With a `seed`, a fetch
covers the whole request and the RNG is reset before fusing, so
repeating a call gives the same result. A different call can still leave
a percentile entry under the same cache key, and reusing it can change
the result.

## Usage

``` r
execute_fusion_run(
  aoi_vect,
  configs,
  depth_windows,
  prior_source,
  likelihood_source,
  groups = list(),
  seed = NULL,
  resampling = c("down", "up"),
  verbose = FALSE,
  simplify = FALSE
)
```

## Arguments

- aoi_vect:

  A
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  AOI.

- configs:

  Named list of property configs; each name equals its `$id`.

- depth_windows:

  List of `c(top, bottom)` pairs in cm.

- prior_source, likelihood_source:

  Fusion sources, see
  [`build_solus_likelihood_source()`](https://jjmaynard.github.io/soilSIM/reference/build_solus_likelihood_source.md).

- groups:

  Named list: composition group to its member ids, which must all be in
  `configs`. A group uses the prior's draws only when a member sets
  `prior_fusion_method = "raw_draws"`, and gets no result unless every
  member has both inputs.

- seed, resampling, verbose, simplify:

  As in
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md).

## Value

`result[[id]][["top-bottom"]]`: a leaf, or `NULL` when an input is
missing. The whole result is `NULL` when a source cannot serve the
request at all.
