# Changelog

## soilSIM (development version)

### BREAKING: `ilr1` and `ilr2` mean the same thing everywhere

- The shipped KSSL correlation matrices applied their texture
  correlations to the wrong coordinates: they were fitted on (sand,
  silt, clay), while the SSURGO pipeline simulates (clay, sand, silt),
  and
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
  used a third order. The matrices are now in the (clay, sand, silt)
  coordinates: `ilr1` is the clay balance, `ilr2` is sand against silt.
  Simulated values change.
- [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)’s
  default `composition_groups$texture$members` is now
  `c("claytotal", "sandtotal", "silttotal")`. Set `members` to
  `c("sandtotal", "silttotal", "claytotal")` to keep the old
  coordinates.
- The fusion cache version changed, so SSURGO results cached by earlier
  code are recomputed.

### The local depth adjustment no longer moves depth means

- [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md),
  used by
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
  now only reorders draws across simulations. It no longer moves each
  depth’s mean to the GP prediction. The fitted curve normally passes
  through the simulated means, so that step had no depth trend to add,
  yet it redrew values and could shift a horizon by more than 10 points.
  With `preserve_correlations = FALSE` it changes nothing.
- Regional models (`"nrcs_gp"`) and direct
  [`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
  calls still move depth means, but return different values than before:
  with `preserve_correlations = TRUE` and the default method, a single
  property now takes the same path as several, so its depth means are
  set to the GP predictions instead of being ratio-scaled.

### One constant property switched off the whole depth adjustment

- A property that was the same at every depth (often `gypsum`, `sar` or
  `ec`), or had values at fewer than three depths, discarded every local
  GP model for that component, so nothing was adjusted. Only that
  property is skipped now. Many more components are adjusted, so
  simulated values change.
- Each depth’s draws are now reordered rather than redrawn, a single
  fitted property keeps each depth’s values, and a property that is flat
  at the surface no longer removes the correlations among the others.

### Simulated texture did not sum to 100 after the depth adjustment

- [`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)
  remapped sand, silt and clay one at a time, so components with three
  or more horizons could be several percent off 100. The three are now
  adjusted together, and each depth keeps its own compositions.
  Simulated texture, and results derived from it, change. Applying
  regional GP models (`"nrcs_gp"`) is not covered. Asking for any one
  fraction adjusts all three.

### AWC from water-retention posteriors was 100 times too small

- `remarginalize_awc(method = "direct")` divided `wr_3b` - `wr_15b` by
  100, but the simulation already returns them as volumetric fractions.
  It now expects fractions (0-1), so results are 100 times larger than
  before for posteriors built by this package. The default
  `"saxton_rawls"` method was not affected.

### Raster fusion takes its data sources as adapters

- The three fusion orchestrators share one internal
  [`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md),
  which combines any prior source with any likelihood source. SSURGO and
  SOLUS100 are the first two. Arguments and return shapes are unchanged.
- Only source inputs are cached; posteriors are fused again on every
  call. This fixes composition group results that stayed stale after
  changing `resampling`, property configs, `n_mc` or `seed`.
- SSURGO cache entries now depend on `n_mc` and `seed`, so existing ones
  are recomputed once.
- A property fused against simulated draws no longer reuses a cached
  SSURGO prior: its percentiles and draws come from one simulation.
- [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  now reads cached SOLUS100 inputs.
- Cached source inputs are also keyed by the source variable, so
  changing `solus_variable` under the same property `id` no longer
  reuses the old variable’s data. Existing entries are recomputed once.
- A composition group that asks for raw draws now returns `NULL` when
  the simulation fails.
- Raw-draws group fusion now matches the draws to members by position.
  Groups not listed as clay, sand, silt had their draws misassigned, so
  their results change.
- A SOLUS100 variable missing from a batched request is now fetched on
  its own.
- With a `seed`, the random stream is reset before fusing, so repeating
  a call gives the same result. Seeded results differ from earlier
  versions.

### One row per horizon when a component has several restrictions

- The tabular download repeated each horizon once per `corestrictions`
  record. Each horizon now keeps one record, a restrictive kind first
  and then the shallowest, so repeated layers no longer weigh twice in
  infilling.

### Fragipan horizons are now restrictive (BREAKING)

- [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
  and
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
  flag the fragipan `x` suffix after any of `A`, `B`, `C` or `E` (`Bx`,
  `Btx`, `E/Bx`), not only `Cx`. **These layers, including their
  reported values, are now left out of infilling, depth trends and
  simulation**, which changes output for soils with fragipans.

### Texture fields are now read from SSURGO

- `chtexture` was joined on the wrong key, so `texcl` and `lieutex` were
  always empty. They are now read through the representative
  `chtexturegrp` record. In-lieu textures such as bedrock, cemented and
  indurated can now mark a horizon as potentially restrictive.

### Rock-fragment volume now totals every `chfrags` record (BREAKING)

- Records without a fragment size were ignored, as were all but the
  first record of each size, so rocky horizons were undercounted or
  reported as 0%. **This changes simulated output for rocky soils.**
  Totals are capped at 95, and an unreported low or high total stays
  `NA` instead of 0.
- Rock-fragment records no longer duplicate horizon rows in the tabular
  download, which no longer returns a `fragsize_r` column.

### Organic and mineral horizons no longer borrow from each other (BREAKING)

- Infilling runs every strategy that borrows from other horizons on
  organic and mineral rows separately, using a class fixed from reported
  data. A value with no same-class source and no estimator stays `NA`,
  where it could previously take a value from the other material.
- Organic horizons no longer receive Saxton-Rawls water retention or a
  mineral organic-matter estimate. Organic matter is infilled before
  bulk density.
- Organic estimates keep reported `_l`/`_h` values, and range infilling
  no longer clamps organic horizons to mineral limits.
- Missing organic pH or bulk density in one row no longer changes how
  mineral rows are filled.
- Measured values on O horizons without `om_r` are no longer removed by
  mineral range limits.
- Organic horizons with no organic donor get organic-width default
  `_l`/`_h` ranges for water retention, CEC, bulk density and organic
  matter instead of the narrow mineral spreads.
- The organic CEC estimate is now `om_r * 2` cmol(+)/kg (was
  `om_r * 8`), held to 80-350.
- Cache keys now carry a schema version, so fusion results cached by
  earlier code are recomputed.

### Restrictive-layer detection now matches Cr, Cd, Cx and cemented horizons (BREAKING)

- [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
  and
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
  flag `Cr`, `Cd`, `Cx` and trailing lower-case `m` names, which were
  never matched before. Those layers are now left out of infilling,
  depth trends and simulation.

### Organic (O) horizon handling redesigned across the SSURGO simulation pipeline (BREAKING)

- [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  no longer calls
  [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md).
  Every organic (O) horizon - thin surface litter or a thick
  Histosol/muck/peat profile - now keeps its true `hzdept_r`/`hzdepb_r`
  depth and is represented with organic-appropriate estimated properties
  instead of being stripped and having the rest of the profile
  re-anchored to depth 0. **This changes simulated output for any mukey
  with an O horizon** - a `[0, N]` depth-window query over an O-horizon
  profile now returns that O horizon’s own properties, not a deeper
  mineral horizon’s (this was the root cause of a real Histosol, mukey
  115257 “Pungo muck”, returning bulk density ~7x too high for a `[0,5]`
  query).
  [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
  remains available (now exported) for callers who explicitly want the
  old mineral-surface-datum behavior; it only strips organic layers
  whose total thickness is under `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM`
  (20 cm) and returns thicker organic profiles unchanged.
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
  is exported as well;
  [`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
  is an internal shorthand for it.
- [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
  gained an `exclude_organic` parameter (default `FALSE`, fully backward
  compatible - every existing caller and test is unaffected) so organic
  horizons can be treated as real, infillable soil material by the
  infill pipeline while bedrock/fragipan/duripan restrictive layers
  remain excluded exactly as before.
- New
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)/internal
  [`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
  (`R/utils.R`) is now the single canonical organic-material signal
  package-wide (structural hzname/desgnmaster OR compositional
  `om_r >= 20%`), replacing three previously-disconnected ad hoc checks
  (the `organic_horizon` column,
  [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)’s
  own O-pattern check, and scattered `om_r >= 20` checks that only ever
  applied to bulk density).
- New organic-material pedotransfer estimates for water retention
  ([`estimate_organic_water_retention()`](https://jjmaynard.github.io/soilSIM/reference/estimate_organic_water_retention.md),
  a bulk-density-driven decomposition-index proxy), CEC, pH, and
  rock-fragment volume (`R/adapter-ssurgo-infill.R`), extending the
  existing Adams (1973) organic bulk-density model’s pattern. Real
  SSURGO-reported values on organic horizons are never overwritten by
  these - organic-material texture in particular is left as genuinely
  missing rather than invented, since peat/muck has no meaningful
  mineral sand/silt/clay fraction. Water-retention, CEC, and pH organic
  estimates are documented approximations pending real KSSL
  organic-horizon lab data for a calibrated fit.
- Fixed
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
  silently discarding an entire horizon’s simulated properties (bulk
  density, om, etc.) whenever just one unrelated property (e.g. pH) had
  a leftover NA in its low/representative/high triplet -
  `get_param_set()` now excludes that one property up front, and the
  remaining per-row simulation falls back to independent per-property
  draws (preserving every other property) if the joint correlated draw
  itself ever fails.

### Bug fix: rock fragment volume was never fetched at all by the default SSURGO pipeline

- [`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)‘s
  SQL query only ever selected `chf.fragsize_r` from the `chfrags`
  table, never the actual `fragvol_l`/`fragvol_r`/`fragvol_h` value
  columns - so
  [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)’s
  (and therefore
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)’s
  and the newly-exported
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md)’s)
  output never had rock-fragment data to work with, regardless of the
  zero-`chfrags`-rows fix below. `"rfv"` was also missing from
  [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)’s
  default `properties` list entirely. Both fixed:
  [`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)
  gained an `"rfv"` row aliasing `chfrags`’ real column names to
  soilSIM’s internal `rfv_l`/`rfv_r`/`rfv_h`, and `"rfv"` was added to
  the default properties list.
  `fetch_ssurgo_percentiles(aoi, "rfv", ...)` and
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  now actually return rock-fragment data instead of `NULL`/an entirely
  absent column.

### Bug fix: genuine zero rock-fragment horizons no longer get a fabricated non-zero estimate

- [`aggregate_rock_fragment_volume_working()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_rock_fragment_volume_working.md)
  (`R/adapter-ssurgo-acquire.R`) previously dropped a chorizon with zero
  `chfrags` rows (genuinely 0% rock fragments - common for fine-textured
  horizons) out of its aggregate entirely, via
  `filter(!is.na(fragsize_r))` before the sum. That left the chorizon’s
  `rfv_l`/`rfv_r`/`rfv_h` as `NA` after the aggregate’s `left_join()`,
  indistinguishable from “this chorizon’s fragment data was never
  queried” - and
  [`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
  (`R/adapter-ssurgo-infill.R`) then fabricated a non-zero estimate
  (~0.5-2%) for what was actually a real zero. Fixed: chorizons with
  zero `chfrags` rows are now explicitly set to
  `rfv_l = rfv_r = rfv_h = 0`.
- [`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
  also unconditionally floored any `rfv_r <= 0.01` (imputed or not) to
  0.1, so even a correctly-summed exact zero never survived as `0`.
  Fixed: an exact-zero triplet `(0, 0, 0)` now passes through
  unmodified -
  [`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)’s
  existing zero-width- interval handling already treats this safely as a
  degenerate “always draw exactly `r`” distribution. The floor still
  applies to a genuinely near-zero but non-zero `rfv_r` (e.g. `0.005`),
  where the generic +/-30% spread would otherwise produce an invalid
  `low > high` triplet - that case is unaffected.

### Newly exported SSURGO Monte Carlo functions

- [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
  [`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
  and
  [`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md)
  (`R/adapter-ssurgo-simulate.R`) are now exported. No behavior change -
  these already backed the SSURGO half of the raster fusion pipeline;
  external consumers can now call
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md)’s
  real per-cokey Monte Carlo simulation directly instead of
  re-implementing a fixed-percentile approximation of their own.

### Newly exported SOLUS100 depth-harmonization functions

- [`closest_solus_depth_slice()`](https://jjmaynard.github.io/soilSIM/reference/closest_solus_depth_slice.md),
  [`solus_depth_window_weights()`](https://jjmaynard.github.io/soilSIM/reference/solus_depth_window_weights.md),
  [`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md),
  [`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md),
  and
  [`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md)
  (`R/adapter-solus.R`) are now exported. No behavior change - these
  already backed the SOLUS100 half of the raster fusion pipeline
  ([`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md));
  they are now callable directly by external consumers that need
  SOLUS100’s trapezoidal depth-window averaging without going through
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)’s
  SSURGO-pairing/caching orchestration.
  [`fetch_solus_low_pred_high_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high_multiproperty.md),
  [`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md),
  and
  [`fetch_solus_site_level()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_site_level.md)
  remain internal.

## soilSIM 0.4.0

### Deprecated names removed (BREAKING)

- The ~66 pre-0.2.0 names renamed during the naming re-architecture (see
  the 0.2.0/0.2.1/0.2.2 entries below for the full old -\> new mapping)
  are **no longer defined**. Calling one now errors with “could not find
  function”, not a deprecation warning. If you are upgrading from \<
  0.3.0 and have not yet migrated, **do not skip straight to 0.4.0** -
  install `0.3.0` first, run your code with
  `options(lifecycle_verbosity = "warning")`, fix every warning it
  surfaces, then upgrade.
- `R/deprecated.R` and its shims are gone; `lifecycle` and `withr`
  dropped (both were only used by the now-removed shims and their
  tests).
- `_pkgdown.yml`’s “Deprecated” reference section removed (nothing left
  to document there).

## soilSIM 0.3.0

### Deprecation warnings now on every call

- All ~66 names renamed during the 0.2.x naming re-architecture now warn
  on **every** call via
  [`lifecycle::deprecate_warn()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html),
  not just once per session
  ([`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html)).
  If your code still uses an old name, you will now see it. Timeline:
  0.2.0 soft-deprecate, 0.3.0 **warn (this release)**, 0.4.0 **remove**.
  Update to the new names before upgrading to 0.4.0 - see
  `?soilSIM-deprecated` for the full old -\> new mapping, or the
  0.2.0/0.2.1/0.2.2 NEWS entries below.

## soilSIM 0.2.2

### S3 methods for result objects

- `predict.soilSIM_gp_models(object, new_depths, property, group = NULL)` -
  a convenience wrapper looking up the requested property/group’s fitted
  model inside a \[fit_depth_gp_models()\] result and forwarding to
  [`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md).
- [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods for `soilSIM_simulation` (marginal distribution histogram),
  `soilSIM_gp_models` (depth-trend curve), and `soilSIM_fusion`
  (prior/likelihood/posterior raster panels via
  [`terra::plot()`](https://rspatial.github.io/terra/reference/plot.html)).
  The first two require `ggplot2` (already a `Suggests` dependency) and
  degrade to a message when it isn’t installed; `soilSIM_fusion`’s
  panels are
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s,
  drawn with
  [`terra::plot()`](https://rspatial.github.io/terra/reference/plot.html)
  (already an `Imports` dependency) rather than `ggplot2`.

### Naming consistency

- `quantile_metalog_linear_with_fallback()` (the raster function) -\>
  [`quantile_metalog_linear_with_fallback_raster()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_with_fallback_raster.md),
  fixing a missing `_raster` suffix (it was the one raster/scalar pair
  in the metalog family not following the package’s own `_raster`-suffix
  convention). Old name soft-deprecated as usual.
- The internal scalar counterpart renamed
  `quantile_metalog_with_fallback()` -\>
  [`quantile_metalog_linear_fallback()`](https://jjmaynard.github.io/soilSIM/reference/quantile_metalog_linear_fallback.md)
  for the same reason (no shim - already internal).
- The four `apply_*_trend*`/`apply_*_adjustments` GP functions
  ([`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)/[`apply_nrcs_trend_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_nrcs_trend_adjustments.md)/[`apply_local_gp_adjustments()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_gp_adjustments.md)/
  [`apply_local_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_local_depth_trends.md))
  were reviewed for a possible rename/consolidation. Not renamed: they
  are a genuine 3-tier hierarchy (one shared low-level engine plus two
  orchestrators keyed by where the GP model comes from - a pre-fit
  NRCS/regional model vs. one fit fresh per component), not four
  competing near-duplicates - the existing `nrcs`/`local` naming already
  encodes that distinction correctly once the actual call graph is read.

## soilSIM 0.2.1

### Continued naming clean-up

- Remaining pre-0.2.0 names renamed to fit the verb lexicon (old names
  soft-deprecated as usual):
  - `beta_to_moments()` -\>
    [`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md),
    `gamma_to_moments()` -\>
    [`convert_gamma_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_gamma_to_moments.md)
  - `moments_to_beta()` -\>
    [`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md),
    `moments_to_gamma()` -\>
    [`convert_moments_to_gamma()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_gamma.md)
  - `normal_to_lognormal_params()` -\>
    [`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md)
  - `lognormal_to_normal_params()` -\>
    [`convert_lognormal_to_normal()`](https://jjmaynard.github.io/soilSIM/reference/convert_lognormal_to_normal.md)
  - `remarginalized_awc()` -\>
    [`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md)
- [`wrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)/[`unwrap_nested_rasters()`](https://jjmaynard.github.io/soilSIM/reference/wrap_nested_rasters.md)
  were reviewed and kept as-is - an intentional raster-serialization
  pair, not a naming inconsistency.

## soilSIM 0.2.0

### Naming and package-structure re-architecture

This release renames a large fraction of the public API for consistency
and splits `R/` into a generic-core + data-source-adapter layout.
**Every renamed function keeps working** through a
`lifecycle`-deprecated forwarding shim; the shims warn from 0.3.0 and
are removed in 0.4.0. Set `options(lifecycle_verbosity = "warning")` to
surface them now.

- **`R/` reorganized** into a generic core + data-source adapters layout
  (`core-*.R`, `adapter-ssurgo-*.R`, `adapter-solus.R`, `model-aws.R`,
  plus `geometry.R` / `logging.R` / `config.R` / `io.R` /
  `property-names.R` split out of the old `utils.R`, and `diagnostics.R`
  / `diagnostics-checks.R` out of `validation-diagnostics.R`). No
  user-visible change from the move itself.
- **S3 result objects.**
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md),
  [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md)
  and
  [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
  now return classed lists (`soilSIM_simulation`, `soilSIM_statistics`,
  `soilSIM_gp_models`) with
  [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  methods. `$`-access is unchanged.
- **Tier-1 entry points renamed** (old names soft-deprecated, forwarding
  shims kept until 0.4.0):
  - `generate_monte_carlo_realizations()` -\>
    [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
  - `build_stratified_gp_models()` -\>
    [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md)
  - `adjust_multivariate_depthwise_GP()` -\>
    [`adjust_simulation_depthwise()`](https://jjmaynard.github.io/soilSIM/reference/adjust_simulation_depthwise.md)
  - `integrate_monte_carlo_with_gp()` -\>
    [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)
  - `run_stage1_fusion()` / `_group()` / `_multi()` -\>
    [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
    /
    [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
    /
    [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  - `download_and_prepare_ssurgo()` -\>
    [`fetch_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_data.md)
  - `infill_soil_data()` -\>
    [`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md)
  - `sim_component_comp()` -\>
    [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
  - `calculate_aws_df()` -\>
    [`compute_aws()`](https://jjmaynard.github.io/soilSIM/reference/compute_aws.md)
  - `validate_complete_workflow()` -\>
    [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md)
- **Systematic renames** (also soft-deprecated with shims):
  - Migration-scar suffixes dropped: `*_working` /
    `*_working_compatible` / `*_ssurgo_compatible`
    (e.g. `create_ssurgo_property_lookup_working()` -\>
    [`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md),
    `process_horizon_data_working_compatible()` -\>
    [`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md)).
  - Config accessors: `get_default_configuration()` -\>
    [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
    `get_monte_carlo_defaults()` -\>
    [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md),
    `get_predefined_properties()` -\>
    [`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
    and siblings.
  - `calculate_*()` -\> `compute_*()` (`calculate_mode()`,
    `calculate_confidence_intervals()`, …).
  - Bayesian verbs unified under `fuse_`/`update_`: `bayes_fuse()` -\>
    [`fuse_distribution()`](https://jjmaynard.github.io/soilSIM/reference/fuse_distribution.md),
    `bayes_update_normal_normal()` -\>
    [`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
    `bayesian_update()` -\>
    [`update_prior()`](https://jjmaynard.github.io/soilSIM/reference/update_prior.md).
  - `_multi` -\> `_multiproperty`; noun-first names flipped verb-first
    (`mukey_draws_lookup()` -\>
    [`lookup_mukey_draws()`](https://jjmaynard.github.io/soilSIM/reference/lookup_mukey_draws.md)).
  - QA reporters moved from `validate_*`/`assess_*` to `diagnose_*`
    (`validate_monte_carlo_quality()` -\>
    [`diagnose_simulation()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_simulation.md),
    etc.); `validate_*` now means an assertion that returns invisibly or
    throws.

### Data infilling consolidation

- **One property-value cleaner.**
  [`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md)
  gains an `outlier_policy` argument (`"soil_aware"` default,
  `"aggressive_iqr"`, `"none"`) and is now called by both
  [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
  and
  [`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md).
  `clean_property_data_ssurgo_compatible()` is **deprecated** - a shim
  forwarding with `outlier_policy = "aggressive_iqr"`.
- **[`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
  now cleans with the soil-aware outlier policy** (physically-impossible
  values only, conservative `IQR x 5` otherwise) instead of a generic
  `IQR x 3` on every property. The old policy nulled genuine
  distribution-tail values that the infilling then re-estimated,
  narrowing the very distributions the Monte Carlo is meant to
  characterise. This changes
  [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
  output for AOIs with legitimately wide-spread properties.
- **Correctness fix**:
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
  no longer silently disables texture simulation for horizons whose
  `hzname` doesn’t map to a master horizon (e.g. the generic
  `H1`/`H2`/`H3` designations some SSURGO components use). An `NA`
  generalized-horizon value used as a list key is write-only, which fed
  a `NULL` correlation matrix into the texture draw and produced whole
  map units of `NA` in the raster-fusion output. Such horizons now fall
  back to the pooled genhz-agnostic correlation matrices.
- [`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md)
  (the raster-fusion infiller) now mirrors
  [`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)’s
  phase structure and derives `wthirdbar`/`wfifteenbar` via the
  Saxton-Rawls pedotransfer function
  (`water_retention_method = "saxton_rawls"`, default) rather than the
  generic recovery hierarchy.
- [`learn_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/learn_property_ranges.md)
  no longer errors on a tibble whose property has an `_r` column but no
  `_l`/`_h` columns.
- New internal constants: `DEFAULT_MAX_DEPTH_CM` (250),
  `RANGE_FALLBACK_HALFWIDTH` (2), `SAXTON_RAWLS_RANGE_FRAC` (0.15),
  replacing repeated bare literals.

### Other changes

- Multi-property raster fusion.
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md),
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
  and
  [`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md)
  gain a `requested_properties` argument that restricts the SSURGO Monte
  Carlo simulation to the properties actually needed - the per-cokey
  depth-trend GP fit is the pipeline’s dominant cost and scales with the
  property count.
- [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  now simulates **only** its own property (plus the full sand/silt/clay
  draw for texture members) by default. The prior is statistically
  equivalent to - not bit-identical to - the previous all-property
  simulation (the pipeline was already unseeded), and a single-property
  map can show marginally more `NA` where a map unit’s components carry
  no data for that one property. Restriction is honoured only under the
  default `vertical_correlation_method = "joint_copula"`;
  `"gp_quantile_retrofit"` falls back to a full simulation with a
  warning.
- New
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md):
  fuses many properties over an AOI (and multiple depth windows) from a
  **single** SSURGO simulation, seeding the same per-property disk
  caches
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  reads. Replaces an N-properties x M-windows loop of
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  calls (each of which re-ran the full simulation); every leaf now
  shares one draw set, so their `NA` masks are mutually consistent.
- New optional `seed` argument on
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
  [`extract_mukey_joint_ensemble()`](https://jjmaynard.github.io/soilSIM/reference/extract_mukey_joint_ensemble.md),
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md),
  [`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md),
  and
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  for opt-in reproducibility (default `NULL` = unchanged stochastic
  behavior). Seeds the sequential RNG stream and the parallel
  depth-trend `future.seed`; determinism is conditional on the live
  SSURGO/SOLUS data being unchanged.
- [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)’s
  raw SSURGO tabular-download cache is now keyed by AOI alone instead of
  AOI + depth window
  ([`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
  never depth-filters, so the cached content was already
  depth-window-independent) - one AOI’s tabular download is now shared
  across every depth window/call requested for it, including between
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)’s
  wide-span simulation and a later single-window
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
  call.
- **Correctness fix**:
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)’s
  simulated `soc` property is now a genuine soil-organic-carbon estimate
  (`om * OM_TO_SOC_FACTOR`, the Van Bemmelen factor) instead of raw
  SSURGO organic matter passed through unconverted. Previously every
  `"soc"` fusion result (via
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  with `solus_variable = "soc"`) fused SSURGO organic matter % (prior)
  against SOLUS100’s real organic carbon % (likelihood) - two different
  quantities differing by roughly a factor of 1.724. `"soc"`
  percentile/posterior values from this release will differ from earlier
  releases; the change should be read as a bug fix, not a regression. No
  change was needed to the KSSL reference correlation matrix
  (correlation is invariant under a linear rescale of one variable).
- New
  [`fetch_solus_low_pred_high_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high_multiproperty.md)
  /
  [`fetch_solus_percentiles_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles_multiproperty.md):
  fetch every needed SOLUS100 variable’s low/prediction/high rasters for
  one depth window in a **single**
  [`soilDB::fetchSOLUS()`](http://ncss-tech.github.io/soilDB/reference/fetchSOLUS.md)
  call (`variables`, `depth_slices`, and `output_type` are all requested
  as vectors at once), instead of one call per
  `(variable, output_type)`.
  [`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  now fetches SOLUS via this batched path - one call per window covering
  every standalone property and texture-group member, down from up to
  `3 * n_variables` calls per window - falling back to the existing
  per-variable scalar fetch only if the batched request itself errors.
  The scalar
  [`fetch_solus_low_pred_high()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_low_pred_high.md)
  /
  [`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md)
  (used by single-property
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md))
  are unchanged.
- SSURGO chemistry-property coverage extended to 5 new properties:
  `caco3`, `ec`, `ecec`, `gypsum`, `sar` (SSURGO chorizon column names
  live-confirmed against a real gSSURGO query).
  [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)’s
  default `properties`,
  [`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md),
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)’s
  `param_order`,
  [`property_to_sim_column()`](https://jjmaynard.github.io/soilSIM/reference/property_to_sim_column.md),
  [`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md),
  `SSURGO_SIM_PROPERTY_COLUMNS`, and
  [`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md)
  all now recognize them, so they can be fetched via
  [`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md)
  and fused via
  [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)/[`run_fusion_multiproperty()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_multiproperty.md)
  like any of the original 9 properties. They have no entry in the
  static KSSL reference correlation matrices (fit years before these
  properties existed in this pipeline) -
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  now builds its per-genhz correlation matrices via
  [`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
  (sized to the full property vocabulary), so these 5 simulate
  **uncorrelated** with everything else (and each other) rather than
  erroring; real correlations can be added later via a KSSL data re-fit
  with no code changes.
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
  also gained a defensive fallback
  ([`extend_corr_matrix_with_identity()`](https://jjmaynard.github.io/soilSIM/reference/extend_corr_matrix_with_identity.md))
  so a direct caller supplying an older correlation-matrix list that
  predates this change degrades to the same independence default instead
  of erroring. SSURGO coverage for these 5 properties is real but
  sparser than the original 9 in spot-checks (e.g. `ecec` was populated
  in only ~25% of sampled horizons for one AOI) - expect more `NA` in
  their fused output.
- New optional `restriction_depth` argument on
  [`remarginalize_awc()`](https://jjmaynard.github.io/soilSIM/reference/remarginalize_awc.md):
  bedrock/restriction-depth- aware AWC truncation. SOLUS100 predicts
  every property at every depth even for shallow soils, so without this,
  a pixel with bedrock at 40 cm was credited with water storage in depth
  windows entirely or partially below bedrock - a real, physically-wrong
  AWC inflation for shallow soils. `NULL` (default) preserves prior
  output exactly; when supplied (typically
  `fetch_solus_restriction_depth(aoi_vect)`, new below), each window’s
  thickness contribution becomes the per-pixel effective thickness
  `pmax(0, pmin(bottom, restriction_depth) - top)` - a window straddling
  the restriction gets partial credit, one entirely below it contributes
  exactly 0 (not `NA`, which would incorrectly blank the whole pixel’s
  AWC rather than just that window).
- New
  [`fetch_solus_site_level()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_site_level.md)
  /
  [`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md):
  fetch a SOLUS100 site-level (depth-independent) variable -
  `anylithicdpt` (depth to bedrock) / `resdept` (depth to restriction) -
  in one `fetchSOLUS(depth_slices = "all", ...)` call.
  [`fetch_solus_restriction_depth()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_restriction_depth.md)
  defaults to `anylithicdpt`, confirmed (per SOLUS100’s own published
  training methodology) to be trained only on lithic/paralithic bedrock
  restriction records - hard-bedrock-specific by construction, needing
  no separate SSURGO-side classifier; `resdept` (trained on every
  restriction record, any kind) is offered as a broader, more
  conservative non-default alternative. Both are right-censored at 201
  cm in SOLUS100’s training data (new `SOLUS_RESTRICTION_CENSOR_CM`
  constant) - values at/above that are recoded to `Inf` (no restriction
  detected), not treated as a literal depth.

## soilSIM 0.1.0

Initial release.

- Data-source-agnostic simulation/fusion core: percentile-triplet and
  arbitrary-percentile distribution fitting
  ([`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md),
  [`simulate_from_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_from_percentiles.md)),
  correlated Monte Carlo simulation with compositional (ILR) texture
  handling
  ([`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)),
  Gaussian-process depth-trend modeling
  ([`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md),
  [`apply_depth_gp_to_simulation()`](https://jjmaynard.github.io/soilSIM/reference/apply_depth_gp_to_simulation.md)),
  and Bayesian updating/fusion in both scalar
  (`bayes_update_normal_normal()` and family, `bayesian_update()`) and
  raster-native
  ([`fuse_property_adaptive()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property_adaptive.md),
  [`fuse_texture_group()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group.md))
  forms.
- SSURGO data-source adapter: tabular acquisition
  ([`fetch_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_data.md)),
  cleaning
  ([`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)),
  infilling
  ([`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)),
  and simulation-ready raster/percentile extraction
  ([`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)).
- SOLUS100 data-source adapter: raster percentile fetch
  ([`fetch_solus_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_solus_percentiles.md))
  supplying the likelihood side of the raster fusion pipeline.
- Profile, component, and depth simulation: component composition
  ([`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md),
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md))
  and horizon depth/thickness simulation
  ([`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md),
  `simulate_profile_depths_by_mukey()`).
- Available water storage modeling via Van Genuchten / ROSETTA
  ([`van_genuchten()`](https://jjmaynard.github.io/soilSIM/reference/van_genuchten.md),
  [`simulate_vg_aws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_vg_aws.md),
  [`compute_aws()`](https://jjmaynard.github.io/soilSIM/reference/compute_aws.md)).
- Statistics and workflow validation/diagnostics
  ([`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md),
  [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md),
  [`generate_validation_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_validation_report.md)).
- Vignettes covering the tabular Monte Carlo pipeline, profile/depth
  simulation, available water storage, multi-source raster fusion
  (SSURGO x SOLUS100), per-pixel fused ensembles, and
  function-by-function tours of each subsystem, all built against real
  SSURGO data for a Sierra Nevada foothills and Salinas Valley area of
  interest.
