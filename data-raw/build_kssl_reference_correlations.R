# One-time, maintainer-run script - NOT part of the package build (data-raw/
# is excluded via .Rbuildignore). Regenerates R/sysdata.rda from the two
# KSSL-derived, genhz-keyed correlation-matrix RDS files bundled alongside
# this script (data-raw/global_cor_matrices.rds,
# data-raw/global_cor_texture_matrices.rds). Those files are static reference
# data fit once from KSSL lab data. See R/kssl-reference-correlations.R for
# how soilSIM consumes them. Re-run this script only if the KSSL fit is ever
# redone (and refresh the two RDS files from the new fit first).

kssl_property_matrices <- readRDS(file.path("data-raw", "global_cor_matrices.rds"))
kssl_texture_matrices <- readRDS(file.path("data-raw", "global_cor_texture_matrices.rds"))

# The KSSL fit used compositions::ilr() on (sand, silt, clay), so its ilr1 is ln(silt / sand) and its
# ilr2 is the clay balance. soilSIM's coordinates are ilr_forward(clay, sand, silt): ilr1 is the clay
# balance and ilr2 is ln(sand / silt). So new ilr1 = old ilr2 and new ilr2 = -old ilr1. A refit that
# already uses soilSIM's coordinates must drop this step.
to_soilsim_ilr <- function(m) {
  ilr <- match(c("ilr1", "ilr2"), colnames(m))
  turn <- diag(ncol(m))
  turn[ilr, ilr] <- matrix(c(0, -1, 1, 0), 2)
  structure(turn %*% m %*% t(turn), dimnames = dimnames(m))
}
kssl_property_matrices <- lapply(kssl_property_matrices, to_soilsim_ilr)

save(
  kssl_property_matrices, kssl_texture_matrices,
  file = file.path("R", "sysdata.rda"),
  compress = "xz"
)
