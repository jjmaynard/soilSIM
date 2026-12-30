# Fuse an Already-Fetched Texture Group (Stage 1 group-fusion tail)

Fuses a composition group whose members' aligned prior and likelihood
are assembled into `fetched`, against the prior's joint draws when
supplied, via
[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md).

## Usage

``` r
stage1_fuse_texture_group_from_fetched(
  fetched,
  unit_raster = NULL,
  joint_draws = NULL,
  reference_grid = fetched[[1]]$lik[[1]]
)
```

## Arguments

- fetched:

  A list (one entry per group member, in
  [`group_members()`](https://jjmaynard.github.io/soilSIM/reference/group_members.md)
  order) of
  `list(id=, prior=<aligned percentile-value rasters>, prior_probs=, lik=<value rasters>, lik_probs=)`.

- unit_raster, joint_draws:

  The prior's categorical map-unit raster and a list of draw matrices
  keyed by map unit (columns in member order); both are needed for
  raw-draws fusion.

- reference_grid:

  The grid every `fetched` member was aligned onto; the unit raster is
  moved onto it. Defaults to `fetched[[1]]$lik[[1]]`.

## Value

[`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md)'s
return value - a named list keyed by member id.
