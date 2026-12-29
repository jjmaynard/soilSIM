# Raster-Native Bayesian Fusion (Prior x Likelihood, per Cell)

Per-cell Bayesian fusion of a prior belief distribution (e.g. an
SSURGO-derived percentile raster set) with a likelihood (e.g. an
independent percentile raster set from another source), across a whole
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
AOI at once. This is the raster-native counterpart of the scalar toolkit
at the top of this file
([`?bayesian_updating`](https://jjmaynard.github.io/soilSIM/reference/bayesian_updating.md)).

The scalar/vector fusion functions -
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md),
[`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md)/[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md)/
[`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md)/[`convert_gamma_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_gamma_to_moments.md),
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md)/[`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md) -
are pure elementwise arithmetic, so the closed-form routes apply them
unchanged to `SpatRaster` inputs.
[`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md)
(the grid-KDE update) is called once per cell by the general route, and
the texture group route reuses `R/core-distributions.R`'s
[`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)/[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
with a vectorized 2x2 version of
[`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md).

## Entry points

[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)/[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
are the top-level orchestrators, wiring the fetch-and-cache layer
(`R/cache.R`, `R/adapter-ssurgo-simulate.R`, `R/adapter-solus.R`) to the
fusion core. They are internal (`@keywords internal`, not exported):
call them as `soilSIM:::run_fusion()` etc.
[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
(also internal) is the lower-level entry point for callers who already
have their own pre-fetched `prior_value_rasters`/ `lik_value_rasters`
and want to skip the fetch-and-cache wrapper; the exported route to it
is
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
on a
[`new_percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/new_percentile_rasters.md)
list.
[`fuse_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_adaptive.md)
(exported) fuses one normal/beta/gamma family directly.

## Configuration

[`group_members()`](https://jjmaynard.github.io/soilSIM/reference/group_members.md)/[`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md)
take a per-call config list/member vector directly, reusing soilSIM's
`config$monte_carlo$composition_groups` convention (see
`R/core-distributions.R`'s
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md)).
