# Bayesian Updating: Conjugate Fusion and General Grid-KDE Fusion

Scalar (plain-vector) toolkit for fusing a prior belief distribution
with a likelihood (e.g. an SSURGO-derived prior against field-measured
data).

These are pure-math building blocks with no dependence on any data
source. They are vectorized, so the raster-native fusion pipeline later
in this file (see
[`?raster_fusion`](https://jjmaynard.github.io/soilSIM/reference/raster_fusion.md))
applies them unchanged to
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
inputs. The tabular Monte Carlo pipeline reaches them through exactly
one bridge:
[`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)
(and its helper
[`fuse_one_property_prior()`](https://jjmaynard.github.io/soilSIM/reference/fuse_one_property_prior.md))
in `core-montecarlo.R`, which fuses observed data into per-horizon
priors via
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md),
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
the `convert_*()` helpers, and
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md).
Nothing in this section calls back into `core-montecarlo.R`.

Three tiers, in increasing order of generality/cost:

1.  [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md) -
    exact, closed-form, Normal-only.

2.  [`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)/[`fuse_gamma()`](https://jjmaynard.github.io/soilSIM/reference/fuse_gamma.md) -
    exact, closed-form, same-family-only (each family's kernel
    parameters simply ADD - the same principle
    [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
    uses for Normal's natural parameters, applied to Beta/Gamma), with a
    `feasible` flag and a documented moment-based fallback route when
    infeasible.

3.  [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md) -
    fully general grid-KDE Bayes' rule (any shape, any family, even
    mismatched sides), at the cost of needing raw samples (not
    distributional parameters) on both sides.

[`fuse_bivariate_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_bivariate_normal.md)/[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)
extend tier 1 to the joint 3-part-composition ILR case (clay/sand/silt
texture, in whichever role order `core-montecarlo.R`'s
`composition_groups$texture$members` configures - see
`core-distributions.R`'s ILR section header), since independent
per-fraction fusion (e.g. three separate
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)
calls) measurably breaks sum-to-100 (up to about 10 percentage points on
realistic synthetic data).
