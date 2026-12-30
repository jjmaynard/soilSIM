# One Source's Inputs for a Fusion Run: Cached, Else Fetched and Cached

One Source's Inputs for a Fusion Run: Cached, Else Fetched and Cached

## Usage

``` r
resolve_fusion_inputs(
  aoi_vect,
  source,
  configs,
  depth_windows,
  uncached = character(),
  draws_for = character(),
  joint = list(),
  whole = FALSE
)
```

## Arguments

- aoi_vect, configs, depth_windows:

  As in
  [`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md).

- source:

  A fusion source.

- uncached:

  Ids whose cached percentiles are not used, because their draws are
  needed.

- draws_for, joint:

  Passed to the source's `fetch()`.

- whole:

  Whether any fetch covers every config and depth window, not only what
  is missing.

## Value

`list(percentiles=, draws=)`, or `NULL` if a needed `fetch()` returned
`NULL`.
