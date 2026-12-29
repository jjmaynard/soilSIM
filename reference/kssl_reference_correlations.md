# KSSL Reference Correlation Matrices (Optional Fallback)

Static, pre-computed, genetic-horizon-keyed (O/A/E/B/C/Cr, plus R for
the texture matrix) correlation matrices fit once from KSSL lab data.
These functions let `core-montecarlo.R`'s correlation-structure
estimation optionally fall back to this reference data (via
`config$monte_carlo$correlation_fallback = "kssl_global"`) instead of a
plain identity matrix when there isn't enough SSURGO data to estimate
correlations empirically, and supply the per-genhz matrices that
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
uses for its per-cokey correlated draws.
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
(exported) maps SSURGO horizon names to the genhz keys. The underlying
matrices are stored internally as package sysdata (see
`data-raw/build_kssl_reference_correlations.R`)

- not exported/documented as a public dataset, since they're
  implementation detail of this fallback feature, not a general-purpose
  soilSIM dataset.
