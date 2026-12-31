# Package-wide numeric constants.
#
# Small shared magic numbers, collected here so each policy is stated once and changed in
# one place.

#' Default maximum profile depth (cm).
#'
#' The depth below which horizons are excluded from infilling / simulation unless a caller
#' overrides it. Every `max_depth = 250` default across the infilling and acquisition
#' functions resolves to this.
#' @noRd
DEFAULT_MAX_DEPTH_CM <- 250

#' Fallback half-width for a missing low/high bound, in representative-value units.
#'
#' When only the representative (`_r`) value of a low/representative/high triplet is present,
#' the missing `_l`/`_h` bounds are set to `_r -/+ RANGE_FALLBACK_HALFWIDTH`. Used for horizon
#' depths (`hzdept_*`/`hzdepb_*`) and component percentage (`comppct_*`). Deliberately tight:
#' a "no spread information" placeholder, not an uncertainty estimate.
#' @noRd
RANGE_FALLBACK_HALFWIDTH <- 2

#' Relative half-width of the Saxton-Rawls water-retention uncertainty band.
#'
#' `compute_saxton_rawls()` returns `_l`/`_h` as the point estimate -/+ this fraction.
#' A pedotransfer-function output has no native interval; this is a nominal +/-15% band.
#' @noRd
SAXTON_RAWLS_RANGE_FRAC <- 0.15

#' Organic-matter threshold (percent) above which a horizon is treated as organic material
#' (Histosol/muck/peat) rather than mineral soil, for bulk-density range limits and the
#' organic-matter bulk-density pedotransfer fallback.
#'
#' Matches Soil Taxonomy's mineral-vs-organic soil material threshold (roughly 20% OM, higher
#' with more clay; 20% is used here as a conservative single cutoff since per-clay nuance isn't
#' available at this stage of the pipeline).
#' @noRd
ORGANIC_MATERIAL_OM_THRESHOLD <- 20

#' Range-limit floor (g/cm^3) for `dbovendry`/`dbthirdbar` on organic-material horizons
#' (`om_r >= ORGANIC_MATERIAL_OM_THRESHOLD`).
#'
#' Real Histosol/muck oven-dry bulk density commonly runs 0.1-0.25 g/cm^3, well below the
#' mineral-soil floor of 0.3 - see `apply_basic_range_limits()`.
#' @noRd
ORGANIC_BULK_DENSITY_FLOOR <- 0.05

#' Assumed particle bulk density (g/cm^3) of pure organic matter and pure mineral soil material,
#' used by the Adams (1973)-style organic-matter bulk-density mixing model
#' (`estimate_organic_bulk_density()`): `Db = 100 / (om_pct / OM_BD + (100 - om_pct) / MINERAL_BD)`.
#' @noRd
ORGANIC_MATTER_PARTICLE_BD <- 0.11
MINERAL_SOIL_PARTICLE_BD <- 1.45

#' Relative half-width of the nominal +/- band `related_property_estimation()` puts around its
#' organic-matter bulk-density pedotransfer point estimate (`estimate_organic_bulk_density()`),
#' analogous to `SAXTON_RAWLS_RANGE_FRAC` - a PTF output has no native interval.
#' @noRd
ORGANIC_BD_RANGE_FRAC <- 0.2

#' Thickness threshold (cm) above which `remove_organic_layer()` treats a cokey's O horizon(s)
#' as genuine organic soil material (Histosol/muck/peat) rather than thin surface litter, and
#' leaves the profile's depths untouched instead of stripping the horizon and re-anchoring the
#' rest of the profile to 0.
#'
#' Typical Oi/Oe/Oa litter/duff horizons over mineral soil run a few cm, rarely more than
#' ~15-20 cm; this sits just above that range. Below it, thin litter is stripped
#' (mineral-soil-model depth convention); at or above it, the horizon is treated as the real soil
#' surface.
#' @noRd
ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM <- 20

#' Range-limit ceilings for water-retention (`wthirdbar`/`wfifteenbar`/`awc`) and CEC
#' (`cec7`/`cec82`/`ecec`) on organic-material horizons (`om_r >= ORGANIC_MATERIAL_OM_THRESHOLD`),
#' used by `apply_basic_range_limits()` in place of the mineral-soil ceilings.
#'
#' Real Histosol/muck water retention commonly runs 60-85% at field capacity and CEC commonly
#' runs well above 100 cmol(+)/kg - both of which the mineral-soil-calibrated ceilings would
#' otherwise clip or null as implausible "outliers".
#' @noRd
ORGANIC_WTHIRDBAR_CEILING <- 90
ORGANIC_WFIFTEENBAR_CEILING <- 70
ORGANIC_AWC_CEILING <- 0.7
ORGANIC_CEC_CEILING <- 400

# sand, silt and clay column names, in each spelling simulation data uses (clay, sand, silt order)
TEXTURE_FRACTION_COLUMNS <- list(c("clay_total", "sand_total", "silt_total"),
                                 c("claytotal", "sandtotal", "silttotal"))
