# Lognormal adapter for `fuse_property_adaptive()`: size-adaptive general/closed-form route on log-transformed values.

Small AOI (`ncell <= threshold_cells`):
`fuse_adaptive(family = "normal", threshold_cells = Inf)` on the raw
values (the general KDE route makes no distributional assumption, so it
needs no log-space detour). Large AOI: both sides are fit Normal, moved
to log space with
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md),
fused with
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
and moment-matched back with
[`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md).

## Usage

``` r
fuse_lognormal_adaptive(
  prior_value_rasters,
  prior_probs,
  lik_value_rasters,
  lik_probs,
  ncell,
  threshold_cells,
  n_samples = 500,
  grid_resolution = NULL,
  verbose = TRUE,
  posterior_probs = NULL,
  mukey_raster = NULL,
  mukey_draws = NULL
)
```

## Arguments

- prior_value_rasters, lik_value_rasters:

  Lists of percentile-value SpatRasters.

- prior_probs, lik_probs:

  Probability vectors matching each side's value-raster list (already
  aligned to one shared vector by
  [`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)).

- ncell:

  AOI cell count
  ([`terra::ncell()`](https://rspatial.github.io/terra/reference/dimensions.html)
  of the first prior layer).

- threshold_cells:

  AOI cell count at or below which the small-AOI general branch runs.

- n_samples, grid_resolution, verbose:

  Small-AOI branch only; passed to
  [`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md).

- posterior_probs:

  Numeric probabilities (0-1) at which to report posterior percentiles.
  `NULL` (default) resolves to
  [FUSE_POSTERIOR_DEFAULT_PROBS](https://jjmaynard.github.io/soilSIM/reference/FUSE_POSTERIOR_DEFAULT_PROBS.md).
  Small-AOI branch: forwarded to
  [`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)'s
  general route unchanged (see that function's docs). Large-AOI
  closed-form branch: computed via
  [`qlnorm()`](https://rdrr.io/r/stats/Lognormal.html) on the LOG-SPACE
  fused parameters (`posterior_log$mu`/`sigma`, captured before the
  moment-match-back-to-raw-space step below) - more faithful to the
  assumed lognormal family than deriving percentiles from the raw-space
  Normal-moment approximation (`posterior$mu`/`sigma`) would be.

- mukey_raster, mukey_draws:

  Optional raw-draws inputs (see
  [`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)'s
  docs). Small-AOI branch: forwarded to
  [`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)'s
  general route unchanged. Large-AOI closed-form branch: each mukey's
  real draws are fit directly in log-space
  (`mukey_draws_closed_form_fit_raster(..., family = "lognormal")`) and
  merged over the percentile-triplet-derived log-space fit wherever a
  mukey has draws coverage - the same merge pattern used for
  normal/beta/gamma on the closed-form route.

## Value

`list(posterior = , route = , route_detail = NULL, n_fallback_cells = 0)`.
`route` is `"closed_form_lognormal"` on the large-AOI branch, or
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)'s
route name (`"bayesian_update_general"`) on the small-AOI branch.
`posterior` is `list(mu, sigma, percentiles)` in raw space.
