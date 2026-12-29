# Profile, Component & Depth Simulation

## Overview

This functional group lives in a single source file,
`R/core-simulation.R`, and simulates the compositional and morphological
variability of SSURGO soil components and profiles. It has three parts:

1.  **Component composition and per-cokey property simulation**:
    [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
    turns component percentages into a per-component realization count,
    and
    [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
    (built on
    [`simulate_correlated_triangular()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_triangular.md))
    simulates correlated soil properties - including compositional
    sand/silt/clay texture through the package’s ILR core - from
    low/representative/high (`_l/_r/_h`) triplets. This part is used by
    the production fusion pipeline
    ([`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)).
2.  **OSD boundary distinctness**:
    [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
    and
    [`query_osd_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/query_osd_distinctness.md)
    (with the cached fetcher
    [`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md))
    derive a boundary-offset value `bound_sd` per soil series and
    generalized horizon from Official Series Descriptions.
3.  **Horizon-depth simulation** for
    [`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html)
    profiles: thickness variability by repeated top-down/bottom-up
    simulation, boundary perturbation with
    [`aqp::perturb()`](https://ncss-tech.github.io/aqp/reference/perturb.html),
    and the internal S3 generic
    [`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)
    that runs this for a collection (sequentially or in parallel) or
    straight from a mukey. This part is a stand-alone facility; nothing
    else in the package calls it.

`R/core-simulation.R` also holds two small standalone horizon-data
helpers,
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
(opt-in) and
[`slice_and_aggregate_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/slice_and_aggregate_soil_data.md).

**Exported vs internal.** Only
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
and
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
are exported from this file. Every other function below is internal
(`@keywords internal`); call them as `soilSIM:::fn()`.
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)’s
S3 methods are not registered as exported methods, but the internal
generic dispatches to them.

## Core Functions

### Depth datum convention

Every depth window in this package (`top_depth`/`bottom_depth` on
[`fetch_ssurgo_percentiles()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_percentiles.md),
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
[`aggregate_depth_window_by_replicate()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_depth_window_by_replicate.md),
etc.) is measured from the **true ground surface** (depth 0), including
any organic (O) horizon material present there - not from the top of the
mineral soil. A profile with e.g. a 30 cm-thick O horizon over mineral
soil has that O horizon at `[0, 30]` and its mineral horizon starting at
`hzdept_r = 30`; a `[0, 5]` query returns the organic horizon’s own
properties, not the underlying mineral horizon’s. Organic horizons (thin
or thick) are represented at their true depth with organic-appropriate
property estimates rather than being stripped or shifted - see
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)/[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
(`R/utils.R`) and
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)’s
organic branches (`R/adapter-ssurgo-infill.R`).
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
(below) is an opt-in exception to this convention - the default
simulation pipeline never calls it. Organic horizons routinely lack
several `_l/_r/_h` triplets;
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
simply skips any property whose triplet is incomplete for that row and
simulates the rest (see below).

### `remove_organic_layer(df)` (exported; opt-in only)

- **Parameters**: `df` - a data frame of horizon rows with `cokey`,
  `hzname`, `hzdept_r`, `hzdepb_r`, and optionally `hzdept_l`,
  `hzdepb_l`, `hzdept_h`, `hzdepb_h`.
- **Returns**: A data frame with organic horizons removed and remaining
  depths re-anchored to 0 within each `cokey` group, except groups whose
  combined O-horizon thickness reaches
  `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM`, which are returned unchanged.
  A group made up entirely of thin organic rows yields zero rows.
- **Behavior**: Groups by `cokey`. Within each group, the organic rows
  are those whose `hzname` contains a capital “O” (a case-sensitive
  `grepl("O", hzname)`, anywhere in the name). If their combined
  thickness (`hzdepb_r - hzdept_r`) is below
  `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` (20 cm - thin surface litter,
  not genuine organic soil material), the function drops them, shifts
  every `hzdep*` column by the first remaining horizon’s original
  `hzdept_r`, zeroes any low/high top-depth value of a horizon that now
  sits at depth 0, then recomputes `hzdept_r`/`hzdepb_r` (and the `_l`
  and `_h` pairs, if both columns exist and are not entirely `NA`) as
  cumulative sums of the horizon thicknesses. Groups at or above the
  thickness threshold (a real Histosol/muck/peat profile) are left
  completely untouched, because re-anchoring would shift the mineral
  horizon beneath a thick organic layer up to depth 0.
- **Not called by**
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  or any other part of the package; it is provided for callers who
  explicitly want a mineral-surface-datum convention.

### `slice_and_aggregate_soil_data(df, depth_ranges = list(c(0, 30), c(30, 100)))` (internal)

- **Parameters**:
  - `df` - a data frame with `hzdept_r`/`hzdepb_r` columns plus
    arbitrary numeric property columns (errors if either depth column is
    missing).
  - `depth_ranges` - a list of length-2 `c(top, bottom)` vectors
    defining the output depth bins.
- **Returns**: A data frame with one row per requested depth range,
  holding the mean of every numeric column across that range, plus a
  `Depth` column (the mean sliced depth); an all-`NA` row (with the
  bin’s `hzdept_r`/`hzdepb_r`) if no sliced depth falls in the range.
  Only numeric columns are returned - non-numeric columns such as
  `compname` are not carried through.
- **Behavior**: Expands every horizon row into individual 1 cm
  increments between `hzdept_r` and `hzdepb_r` (replicating that row’s
  property values at each depth, vectorized with
  [`rep()`](https://rdrr.io/r/base/rep.html) and
  [`sequence()`](https://rdrr.io/r/base/sequence.html)), then for each
  `depth_ranges` entry keeps `Depth >= top & Depth < bottom` and takes
  [`colMeans()`](https://rspatial.github.io/terra/reference/rowSums.html)
  (`na.rm = TRUE`). The output row’s `hzdept_r` is forced to the bin’s
  `top`; `hzdepb_r` is the bin’s `bottom`, or one past the actual
  maximum sliced depth if data ran out before `bottom`.

### `simulate_component_composition(data, n_simulations = 1000)` (exported)

- **Parameters**:
  - `data` - a data frame with `mukey`, `cokey`, `compname`,
    `comppct_l`, `comppct_r`, `comppct_h` (one or more rows per
    component; reduced to those six columns and deduplicated with
    [`dplyr::distinct()`](https://dplyr.tidyverse.org/reference/distinct.html)).
  - `n_simulations` - integer, number of triangular draws per component
    (default `1000`).
- **Returns**: A data frame, one row per component (`cokey`), with
  columns `mukey`, `cokey`, `compname`, `comppct_l`, `comppct_r`,
  `comppct_h` (low/high after the fallback fill) and an added
  `sim_comppct`.
- **Behavior**: A missing `comppct_l`/`comppct_h` is filled as
  `comppct_r` -/+ `RANGE_FALLBACK_HALFWIDTH` (2). For each component the
  function draws `n_simulations` triangular samples with
  [`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md)
  (low = `comppct_l`, high = `comppct_h`, mode = `comppct_r`), then sets
  `sim_comppct <- round(sum(draws) / 100)`. This makes `sim_comppct`
  approximately `round(n_simulations * comppct_r / 100)` in expectation
  (e.g. `comppct_r = 30`, `n_simulations = 1000` gives `sim_comppct`
  ~= 300) - a component-percent-weighted realization count, not an
  independently meaningful statistic; it can be `0` for a very small
  component and a small `n_simulations`. The draws consume the global
  RNG stream (there is no seed argument). This output is per
  **component**, but the property and depth simulators need
  `sim_comppct` on every **horizon** row - see Known Limitations.

### `simulate_correlated_triangular(n, params, correlation_matrix, random_seed = NULL)` (internal)

- **Parameters**:
  - `n` - integer, number of samples to generate.
  - `params` - a list of `c(a, b, c)` triples, one per distribution, in
    **`(lower, mode, upper)`** order - note this differs from
    [`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md)’s
    own `(a = lower, b = upper, c = mode)` argument convention.
  - `correlation_matrix` - a square, positive-definite correlation
    matrix, `length(params)` x `length(params)`
    ([`chol()`](https://rdrr.io/r/base/chol.html) errors otherwise).
  - `random_seed` - optional integer; if not `NULL` it calls
    [`set.seed()`](https://rdrr.io/r/base/Random.html) on the global
    stream.
- **Returns**: An `n`-row x `length(params)`-column numeric matrix (no
  column names).
- **Behavior**: Draws `n * k` independent standard normal values with
  [`stats::rnorm()`](https://rdrr.io/r/stats/Normal.html) (equivalent to
  a multivariate normal with identity covariance, so no `MASS`
  dependency), correlates them via `chol(correlation_matrix)`, converts
  each correlated-normal column to a uniform via
  [`stats::pnorm()`](https://rdrr.io/r/stats/Normal.html), then inverts
  the triangular CDF analytically (branching on whether `u` falls below
  or above the mode’s CDF value) to map each column onto its own
  triangular distribution. When `c == a` for a given parameter, that
  column is the constant `a` (degenerate triangular).

### `compute_mode(x)` (internal)

- **Parameters**: `x` - a vector.
- **Returns**: The most frequently occurring value in `x`; on ties the
  smallest value.
- **Behavior**: Counts occurrences with
  `tabulate(match(x, sort(unique(x))))` and takes
  [`which.max()`](https://rspatial.github.io/terra/reference/summarize-generics.html).
  Used by
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
  to collapse a simulated ILR-coordinate vector into the mode of a
  triangular triple.

### `OM_TO_SOC_FACTOR` (internal constant)

`OM_TO_SOC_FACTOR <- 1 / 1.724`, the inverse Van Bemmelen factor.
SSURGO’s `chorizon` table reports organic matter (`om_l/_r/_h`), but the
simulated `soc` column has to be on the SOC scale to be fused against
SOLUS100’s organic carbon. The correlation matrix needs no change
(Pearson correlation is invariant under a positive linear rescale, and
triangular min/mode/max transform linearly); only the triplet entering
the correlated draw is multiplied by this constant. `soc` is therefore
an OM-derived SOC estimate, not a laboratory carbon value.

### `extend_corr_matrix_with_identity(m, missing_names)` (internal)

- **Parameters**: `m` - a square, dimnamed correlation matrix;
  `missing_names` - names to add.
- **Returns**: `m` extended by identity rows/columns (1 on the diagonal,
  0 cross-correlation) for each name in `missing_names`.
- **Behavior**: A block-diagonal matrix of a positive-definite block and
  an identity block stays positive-definite. Used as a defensive
  fallback by
  [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
  when a caller’s matrix lacks a requested property, so it degrades to
  independence rather than failing on subscript.

### `simulate_cokey_generalized(sim_cokey, correlation_matrices, txt_correlation_matrices = NULL, requested_properties = NULL)` (internal)

- **Parameters**:
  - `sim_cokey` - a data frame of horizon rows for one cokey with
    `genhz`, `sim_comppct` (the number of realizations to simulate for
    that row - see
    [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)),
    `compname`, `mukey`, `cokey`, `hzdept_r`, `hzdepb_r`, the `_l/_r/_h`
    triplet columns, and optionally `bound_sd`.
  - `correlation_matrices` - a list of correlation matrices keyed by
    `genhz`, with row/column names drawn from (a subset of) the 14 names
    `c("db", "wr_3b", "wr_15b", "ilr1", "ilr2", "rfv", "ph", "cec", "soc", "caco3", "ec", "ecec", "gypsum", "sar")`.
    The five chemistry properties (`caco3`/`ec`/`ecec`/`gypsum`/`sar`)
    have no real KSSL-fit correlation data; the pipeline builds its
    matrices with
    [`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md),
    which supplies them as uncorrelated (identity).
  - `txt_correlation_matrices` - an optional list of texture correlation
    matrices keyed by `genhz`, in sand/silt/clay row/column order.
    `NULL` disables texture simulation.
  - `requested_properties` - `NULL` (default) simulates every property
    with a complete triplet. Otherwise a character vector of property
    identifiers in any vocabulary that
    [`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md)
    accepts, restricting the simulation to those (a texture member pulls
    in the whole sand/silt/clay draw and both ILR axes).
- **Returns**: A data frame stacking simulated property values across
  all input rows and realizations, or `NULL` if no row yields a
  simulation. Property columns are those simulated among `db`
  (`dbovendry`), `wr_3b` (`wthirdbar`, as a fraction), `wr_15b`
  (`wfifteenbar`, as a fraction), `rfv`, `ph` (`ph1to1h2o`), `cec`
  (`cec7`), `soc` (`om` x `OM_TO_SOC_FACTOR`), `caco3`, `ec`, `ecec`,
  `gypsum`, `sar`, and `sand_total`/`silt_total`/`clay_total` (percent,
  summing to 100). Identifier columns are `compname`, `mukey`, `cokey`,
  `hzdept_r`, `hzdepb_r`, `simulation_number` (1 to `sim_comppct` within
  a row) and `unique_id` (`"<cokey>-<simulation_number>"`, zero-padded
  to 2 digits, which repeats across the horizon rows of a cokey), plus
  `bound_sd` whenever `sim_cokey` itself has that column (see
  [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)),
  broadcast onto every realization.
- **Behavior**: For each row of `sim_cokey`:
  1.  Looks up the row’s `genhz`-keyed correlation matrix; an `NA`/blank
      `genhz` (e.g. generic `H1` designations that
      [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
      cannot parse) or a genhz without a matrix uses the pooled
      (unweighted average) matrix instead of failing.
  2.  Builds a parameter list from every property whose `_l/_r/_h`
      triplet columns all exist **and** contain no `NA` for that row. A
      row that lacks one property (for example pH on an organic horizon)
      still gets all its other properties simulated.
  3.  If sand/silt/clay triplets are all present and
      `txt_correlation_matrices` was supplied and texture is requested,
      texture is simulated first and separately: the texture matrix is
      nudged to positive-definite
      ([`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
      cached per genhz),
      [`simulate_correlated_triangular()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_triangular.md)
      draws `sim_comppct` correlated sand/silt/clay values,
      [`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)
      converts them to ILR coordinates, and each of `ilr1`/`ilr2` is
      collapsed to a `(min, compute_mode(), max)` triple that becomes an
      ordinary triangular parameter set. A failure here is caught and
      logged with [`message()`](https://rdrr.io/r/base/message.html);
      that row then has no texture.
  4.  Rows with no usable property are skipped with a
      [`message()`](https://rdrr.io/r/base/message.html).
  5.  Runs one joint
      [`simulate_correlated_triangular()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_triangular.md)
      draw over all present parameters against the local correlation
      matrix subset (extended with identity rows for any name the matrix
      lacks, via
      [`extend_corr_matrix_with_identity()`](https://jjmaynard.github.io/soilSIM/reference/extend_corr_matrix_with_identity.md)).
      If the joint draw fails, it falls back to independent per-property
      draws so one bad property does not discard the others.
  6.  Rescales `wr_3b`/`wr_15b` by `/ 100`; if ILR columns were
      simulated, inverts them with `ilr_inverse(total = 100)` to
      `sand_total`/`silt_total`/`clay_total` and drops them. Results
      across rows are combined with
      [`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html)
      (rows whose texture failed are filled with `NA` in the texture
      columns).

### `fetch_ssurgo_aws_data(mukeys)` (internal)

- **Parameters**: `mukeys` - a vector of string or numeric map unit
  keys.
- **Returns**: A data frame, one row per horizon, ordered by `cokey` and
  top depth, with `mukey`, `cokey`, `compname`, `comppct_l/r/h`,
  `chkey`, `hzname`, `hzdept_l/r/h`, `hzdepb_l/r/h`, `hzthk_l/r/h`,
  `sandtotal_l/r/h`, `silttotal_l/r/h`, `claytotal_l/r/h`,
  `dbovendry_l/r/h`, `wthirdbar_l/r/h`, `wfifteenbar_l/r/h` and rock
  fragment volume `rfv_l/r/h`.
- **Behavior**: Builds and submits a SQL query (via
  [`soilDB::SDA_query()`](http://ncss-tech.github.io/soilDB/reference/SDA_query.md),
  live network, not cached) joining `mapunit`/`component`/`chorizon`
  (inner joins) and `chfrags` (left join, `fragvol_l/r/h` aliased to
  `rfv_l/r/h`). Because a horizon can have several `chfrags` rows (one
  per fragment class), results are grouped by `chkey` and
  `rfv_l`/`rfv_r`/`rfv_h` are summed with `na.rm = TRUE` before being
  re-joined and deduplicated. A horizon with no `chfrags` rows therefore
  gets `rfv_* = 0` (not `NA`). This is a deliberately narrow,
  AWS/depth-simulation-specific query; it does not reuse
  [`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)
  (`R/adapter-ssurgo-acquire.R`), which builds the much wider,
  `properties`-driven column set of
  [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
  together with that function’s own caching and component-recovery
  machinery.

### `fetch_osd_horizons_cached(compnames)` (internal)

- **Parameters**: `compnames` - a character vector of soil series names.
- **Returns**: A data frame with `id`, `hzname`, `distinctness` (one row
  per OSD horizon across all requested series; ids as
  [`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
  returns them, i.e. upper-cased).
- **Behavior**: A per-series disk cache in front of
  [`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md).
  Each series is stored with
  [`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
  under the key `"osd_series_"` plus the MD5 digest of the upper-cased
  name (same cache directory, RDS files and default 30-day TTL as the
  package’s other cached fetches, see `R/cache.R`). Only series not
  already cached are requested, in one `fetchOSD()` call; the combined
  result is split back into per-series entries by case-insensitive `id`
  match (a series with no OSD rows is cached as an empty data frame).
  Errors if the fetched OSD horizons lack `distinctness`, `top`,
  `bottom`, `hzname` or `id`. `fetchOSD()` returns ids upper-cased
  regardless of the requested case, so callers joining by series name
  must compare case-insensitively.

### `query_osd_distinctness(horizon_data)` (internal)

- **Parameters**: `horizon_data` - a data frame with at least `compname`
  and `hzname`.
- **Returns**: A data frame with columns `id` (series/component name),
  `hzname`, `distinctness` (a boundary-distinctness term such as
  abrupt/clear/gradual/diffuse), `genhz` and `bound_sd` (the offset
  derived from the distinctness).
- **Behavior**: Derives `genhz` for the input horizons with
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
  if not already present, renames `compname` to `id`, retrieves the OSD
  horizons of the unique component names through
  [`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md),
  computes `genhz` for the OSD horizons with
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md),
  appends placeholder rows (`distinctness = NA`) for any `genhz` present
  in the input but missing from the OSD data, calls
  [`infill_missing_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_distinctness.md)
  for the remaining `NA` values, and converts distinctness to numeric
  offsets with
  [`aqp::hzDistinctnessCodeToOffset()`](https://ncss-tech.github.io/aqp/reference/hzDistinctnessCodeToOffset.html)
  (very abrupt 0.25, abrupt 1, clear 2.5, gradual 7.5, diffuse 10; an
  unresolved value becomes `0`). It prints
  [`message()`](https://rdrr.io/r/base/message.html) lines about added
  or missing `genhz` values.

### `attach_osd_boundary_distinctness(hz_data)` (internal)

- **Parameters**: `hz_data` - a data frame with at least `compname`,
  `hzname` and `genhz` columns (the shape
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  builds right after
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md));
  it stops otherwise.
- **Returns**: `hz_data` with a `bound_sd` numeric column
  added/overwritten - one value per `compname`/`genhz` combination, `NA`
  for any combination the OSD lookup does not resolve. On any OSD lookup
  failure (e.g. no network access) it degrades to an all-`NA` `bound_sd`
  column rather than erroring.
- **Behavior**: Calls
  [`query_osd_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/query_osd_distinctness.md),
  averages its `bound_sd` per upper-cased series id and `genhz`
  (`dplyr::group_by |> summarise(mean(..., na.rm = TRUE))`), and
  left-joins the result onto `hz_data` by upper-cased `compname` and
  `genhz`, preserving row count and order. The join is case-insensitive
  because
  [`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
  upper-cases its ids (“Placentia” from SSURGO must match “PLACENTIA”).
  The resulting `bound_sd` gates the joint-copula vertical-correlation
  depth kernel (see the GP Depth Modeling & Multivariate Adjustment
  module,
  [`build_depth_correlation_kernel()`](https://jjmaynard.github.io/soilSIM/reference/build_depth_correlation_kernel.md));
  gating itself is off by default
  (`config$monte_carlo$vertical_correlation_gating`). It is called
  unconditionally from
  [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)
  (`R/adapter-ssurgo-simulate.R`) immediately after
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md),
  so `bound_sd` (all-`NA` or resolved) is always present in that
  pipeline.

### `infill_missing_distinctness(horizon_data)` (internal)

- **Parameters**: `horizon_data` - a data frame with `hzname` and
  `distinctness` columns.
- **Returns**: The same data frame (with `genhz` added if absent) with
  missing `distinctness` filled.
- **Behavior**: Derives `genhz` with
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
  (classes `O/A/E/B/C/Cr/R`) if not already present. For each row with a
  missing `distinctness`, looks up a default by `genhz` first, falling
  back to `hzname`; leaves `NA` if neither matches. Default table: O =
  diffuse, A = clear, E = clear, B = gradual, C = gradual, Cr = gradual,
  R = abrupt.

### `infill_missing_depth_variability(horizon_data)` (internal)

- **Parameters**: `horizon_data` - a data frame with `hzdept_r`,
  `hzdept_l`, `hzdept_h`, `hzdepb_r`, `hzdepb_l`, `hzdepb_h` columns.
- **Returns**: The same data frame with missing low/high depth bounds
  filled in.
- **Behavior**: Replaces any missing `hzdept_l`/`hzdepb_l` with
  `hzdept_r - 2`/`hzdepb_r - 2` and any missing `hzdept_h`/`hzdepb_h`
  with `hzdept_r + 2`/`hzdepb_r + 2` (the constant
  `RANGE_FALLBACK_HALFWIDTH`), clamped to a minimum of 0 via
  [`pmax()`](https://rdrr.io/r/base/Extremes.html).

### `simulate_soil_profile_top_down(horizon_data)` (internal)

- **Parameters**: `horizon_data` - a data frame with `hzname`,
  `hzdepb_l`, `hzdepb_r`, `hzdepb_h` columns, one row per horizon in
  profile order.
- **Returns**: A data frame with `hzname`, `top`, `bottom` - one
  simulated top/bottom depth pair per horizon.
- **Behavior**: Starts the first horizon’s `top` at 0 and walks horizons
  top-to-bottom; each subsequent horizon’s `top` is the previous
  horizon’s simulated `bottom`. Each `bottom` is drawn from
  `tri_dist(n = 1, a = bottom_low, b = bottom_high, c = bottom_mode)`,
  where `bottom_low`/ `bottom_high`/`bottom_mode` are the horizon’s
  `hzdepb_l`/`hzdepb_h`/`hzdepb_r` clamped so they never fall below the
  horizon’s own simulated `top` (preventing an invalid triangular
  distribution or a negative-thickness horizon). The draw is rounded,
  and if it still falls below `top` it is set to `top`.

### `simulate_soil_profile_bottom_up(horizon_data)` (internal)

- **Parameters**: `horizon_data` - a data frame with `hzname`,
  `hzdept_l`, `hzdept_r`, `hzdept_h`, `hzdepb_l`, `hzdepb_r`, `hzdepb_h`
  columns, one row per horizon in profile order (at least two horizons).
- **Returns**: A data frame with `hzname`, `top`, `bottom`.
- **Behavior**: Walks horizons bottom-to-top. For the deepest horizon,
  both `bottom` (from its own `hzdepb_l/r/h` triangular distribution)
  and `top` (from its own `hzdept_l/r/h`, clamped so `top <= bottom`)
  are simulated. For every horizon above, `bottom` is fixed to the
  already-simulated `top` of the horizon below (guaranteeing no gaps)
  and `top` is drawn from that horizon’s own `hzdept_l/r/h`
  distribution, clamped to not exceed the fixed `bottom`. After the loop
  the uppermost horizon’s `top` is forced to 0 (its `bottom` is raised
  if that would invert it), and a final pass enforces that each `bottom`
  exactly equals the next horizon’s `top`.

### `simulate_soil_profile_thickness(horizon_data, n_simulations = 500)` (internal)

- **Parameters**:
  - `horizon_data` - a data frame with `hzname`, `hzdept_r`, `hzdepb_r`,
    `hzdept_l`, `hzdept_h`, `hzdepb_l`, `hzdepb_h` columns.
  - `n_simulations` - integer, number of repeated simulations (default
    `500`).
- **Returns**: A data frame with `hzname`, `top`, `bottom` (the
  representative `hzdept_r`/`hzdepb_r` of the input) and `thickness_sd`
  (the standard deviation of simulated horizon thickness across all
  repetitions, rounded to 2 decimals).
- **Behavior**: Calls
  [`infill_missing_depth_variability()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_depth_variability.md)
  on a local copy of the input. Then, `n_simulations` times, flips a
  coin (`stats::runif(1) < 0.5`) to choose between
  [`simulate_soil_profile_top_down()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_profile_top_down.md)
  and
  [`simulate_soil_profile_bottom_up()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_profile_bottom_up.md),
  records each horizon’s simulated `Thickness = bottom - top`, and
  stacks all iterations. Groups by `hzname`, computes `sd(Thickness)`
  per horizon, and merges that onto the representative depths. Horizons
  are keyed by `hzname` alone, so horizons that repeat a name within one
  profile share a pooled `thickness_sd` (and the final merge duplicates
  their rows). This is a variability-estimation pass, distinct from the
  perturbation applied by
  [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md).

### `simulate_and_perturb_soil_profiles(soil_profile)` (internal)

- **Parameters**: `soil_profile` - a single-profile
  [`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html)
  whose horizons have `mukey`, `id`, `cokey`, `compname`, `hzname`,
  `sim_comppct`, `hzdept_l/r/h`, `hzdepb_l/r/h` and `hzthk_l` (missing
  columns make the initial `select()` fail).
- **Returns**: A `SoilProfileCollection` with `n_simulations` perturbed
  realizations of the profile, where `n_simulations` is the profile’s
  (single) `sim_comppct` value - see Known Limitations. Its horizon
  columns are `mukey`, `id`, `cokey`, `compname`, `hzname`,
  `sim_comppct`, `hzdept_r`, `hzdepb_r`, `thickness_sd`, `bound_sd`,
  plus `top`/`bottom` holding the final clamped simulated depths.
- **Behavior**: Derives `genhz`. If the profile has only one horizon
  (e.g. an R-only profile), it skips perturbation and any OSD lookup and
  returns `n_simulations` verbatim copies, each renamed with a
  `_sim_<i>` profile-ID suffix. Otherwise:
  1.  [`simulate_soil_profile_thickness()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_profile_thickness.md)
      gives a per-horizon `thickness_sd`;
  2.  [`query_osd_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/query_osd_distinctness.md)
      provides `bound_sd`, averaged by `id`/`genhz` into a lookup table;
  3.  thickness and distinctness data are merged (by `genhz`) and joined
      back onto the profile’s horizons by `hzname`;
  4.  `aqp::perturb(n = n_simulations, thickness.attr = "thickness_sd")`
      creates the thickness- perturbed copies of the whole profile at
      once;
  5.  a second, per-copy
      `aqp::perturb(n = 1, boundary.attr = "bound_sd")` pass perturbs
      the horizon boundary depths with the OSD-derived offsets, and the
      copies are recombined with
      [`aqp::combine()`](https://ncss-tech.github.io/aqp/reference/combine-SoilProfileCollection-method.html);
  6.  an internal `adjust_out_of_range_profiles()` helper clamps each
      simulated horizon’s `top`/ `bottom` back inside the original
      horizon’s `hzdept_l`/`hzdepb_h` (only where those bounds are
      present), so perturbation cannot push a boundary outside its
      observed low/high range.

### `simulate_profile_depths(x, ...)` (internal S3 generic)

A single entry point for horizon depth/thickness simulation. It
dispatches on the class of `x` and returns a `SoilProfileCollection` of
simulated/perturbed profiles.

#### `simulate_profile_depths.SoilProfileCollection(x, seed = 123, parallel = FALSE, n_cores = 6, ...)`

- **Parameters**: `x` - a multi-profile
  [`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html)
  (each profile needs the horizon columns and `sim_comppct` described
  for
  [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md));
  `seed` - integer, applied with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) (default `123`);
  `parallel` - logical (default `FALSE`); `n_cores` - workers when
  `parallel = TRUE` (default `6`).
- **Returns**: A single combined `SoilProfileCollection` of simulated
  profiles for every input profile; with `parallel = TRUE`, `NULL`
  (after a warning) if the parallel run errors.
- **Behavior**: Sets the seed, then for each profile `x[i, ]` calls
  [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)
  and combines the results with
  [`aqp::combine()`](https://ncss-tech.github.io/aqp/reference/combine-SoilProfileCollection-method.html).
  Sequentially it is a plain
  [`lapply()`](https://rdrr.io/r/base/lapply.html). With
  `parallel = TRUE` it dispatches through
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  (`R/parallel.R`, the package’s shared `future`/`future.apply` helper,
  [`future::multisession`](https://future.futureverse.org/reference/multisession.html)
  workers, `future_seed = TRUE`, `catch_errors = FALSE`); the caller’s
  own
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  is restored afterward, and the method’s own
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) turns an error
  into a warning
  ([`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md))
  and a `NULL` return. `future`/`globals` auto-detection of the
  `soilSIM`-namespaced call inside the worker closure only works when
  `soilSIM` is installed and attached in the calling session (not merely
  `devtools::load_all()`’d).

#### `simulate_profile_depths.default(x, n_simulations = 100, seed = 123, ...)`

- **Parameters**: `x` - a string or numeric mukey; `n_simulations` -
  integer (default `100`), the number of triangular draws per component
  used to derive `sim_comppct` (so the number of realizations per
  component is about `n_simulations * comppct_r / 100`); `seed` -
  integer (default `123`); `...` is passed on to the
  `SoilProfileCollection` method (`parallel`, `n_cores`).
- **Returns**: A combined `SoilProfileCollection` of simulated/perturbed
  profiles for every component of the mukey.
- **Behavior**: Fetches the horizons with
  [`fetch_ssurgo_aws_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_aws_data.md)
  (errors with “No data found …” if that returns `NULL`), derives
  `sim_comppct` with
  [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
  and left-joins it onto every horizon by `cokey`, derives an `id`
  column from `compname` (required because
  [`query_osd_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/query_osd_distinctness.md)
  and the internal `adjust_out_of_range_profiles()`/
  [`evaluate_simulated_depths()`](https://jjmaynard.github.io/soilSIM/reference/evaluate_simulated_depths.md)
  helpers use a literal `id` column), promotes the data to a
  `SoilProfileCollection` with
  `aqp::depths(mu_data) <- id ~ hzdept_r + hzdepb_r` and
  `aqp::hzdesgnname(mu_data) <- "hzname"`, and delegates to the
  `SoilProfileCollection` method. The `sim_comppct` draw happens before
  `seed` is applied (the method sets the seed), so `seed` controls the
  depth simulation but not `sim_comppct` itself.

### `evaluate_simulated_depths(simulated_profiles, horizon_data)` (internal)

- **Parameters**:
  - `simulated_profiles` - a `SoilProfileCollection` of simulated
    profiles.
  - `horizon_data` - the original horizon data frame with `hzname`,
    `hzdept_l`, `hzdepb_h`.
- **Returns**: A data frame (`mukey`, `cokey`, `compname`, `hzname`,
  `top`, `bottom`, `hzdept_l`, `hzdepb_h`, `out_of_range`) of the
  horizons whose simulated depths fall outside the original low/high
  range.
- **Behavior**: Extracts `mukey`/`cokey`/`compname`/`hzname`/`top`
  (`hzdept_r`)/`bottom` (`hzdepb_r`) from the simulated profiles, merges
  by `hzname` with the original `hzdept_l`/`hzdepb_h` bounds, flags
  `out_of_range <- (top < hzdept_l) | (bottom > hzdepb_h)`, and returns
  the flagged rows. A quality-control check on
  [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)
  (which already clamps to this range, so it is mainly for auditing that
  clamp). Horizons whose `hzdept_l`/`hzdepb_h` are `NA` cannot be
  assessed: their flag is `NA` and they come back as all-`NA` rows.

## Internal Connections

    tri_dist() [R/core-distributions.R]
        │
        ├──► simulate_component_composition() ──► one row per cokey, + sim_comppct
        │                                            │  dplyr::left_join(by = "cokey") onto horizon rows
        │                                            ▼
        └──► simulate_correlated_triangular() ◄── ilr_forward()/ilr_inverse() [R/core-distributions.R]
                      │                                (texture only)
                      ▼
             simulate_cokey_generalized() ──► one row per horizon x realization,
                  │   (uses compute_mode(),       + compname/mukey/cokey/hzdept_r/hzdepb_r/
                  │    extend_corr_matrix_with_    simulation_number/unique_id (+ bound_sd)
                  │    identity(), OM_TO_SOC_FACTOR,
                  │    ensure_positive_definite_matrix())
                  ▲
       simulate_ssurgo_mapunit_draws() [R/adapter-ssurgo-simulate.R]
                  │  classify_genhz() ──► attach_osd_boundary_distinctness()
                  │                           └──► query_osd_distinctness()
                  │                                   ├──► fetch_osd_horizons_cached() ──► cache_get()/cache_set(), soilDB::fetchOSD()
                  │                                   ├──► infill_missing_distinctness()
                  │                                   └──► aqp::hzDistinctnessCodeToOffset()
                  └──► simulate_component_composition()  (not remove_organic_layer())

    remove_organic_layer() ─────────────────► standalone opt-in horizon-cleanup helper
    slice_and_aggregate_soil_data() ────────► standalone depth-binning helper


    fetch_ssurgo_aws_data() ──► raw SSURGO horizon data (SDA_query)
         │
         ▼
    simulate_profile_depths(<mukey>)   [.default]
         │  simulate_component_composition() + left_join(by = "cokey"), id <- compname,
         │  aqp::depths<-, aqp::hzdesgnname<-
         ▼
    simulate_profile_depths(<SoilProfileCollection>)   [.SoilProfileCollection; set.seed(seed);
         │                                              lapply, or run_parallel_lapply() when parallel = TRUE]
         ▼
    simulate_and_perturb_soil_profiles()   *** requires horizons$sim_comppct ***
         │
         ├──► simulate_soil_profile_thickness()
         │        ├──► infill_missing_depth_variability()
         │        ├──► simulate_soil_profile_top_down()   [tri_dist()]
         │        └──► simulate_soil_profile_bottom_up()  [tri_dist()]
         │
         ├──► query_osd_distinctness() ──► fetch_osd_horizons_cached(), infill_missing_distinctness()
         │
         ├──► aqp::perturb() x2 (thickness, then boundary)
         │
         └──► adjust_out_of_range_profiles() [nested; clamps to original l/h bounds]
         ▼
    simulated SoilProfileCollection
         │
         ▼
    evaluate_simulated_depths()  ──► QC report of any still-out-of-range horizons

## Dependencies

- **`aqp`** - `SoilProfileCollection` construction/manipulation
  (`aqp::depths<-`,
  [`aqp::horizons()`](https://ncss-tech.github.io/aqp/reference/horizons.html),
  `aqp::hzdesgnname<-`,
  [`aqp::hzDistinctnessCodeToOffset()`](https://ncss-tech.github.io/aqp/reference/hzDistinctnessCodeToOffset.html),
  [`aqp::perturb()`](https://ncss-tech.github.io/aqp/reference/perturb.html),
  [`aqp::combine()`](https://ncss-tech.github.io/aqp/reference/combine-SoilProfileCollection-method.html),
  `aqp::profile_id<-`), used by the depth-simulation half of
  `R/core-simulation.R` (also by `R/core-gp.R` and `R/model-aws.R`
  elsewhere in the package). The component-composition and
  property-simulation half has no `aqp` dependency.
- **`soilDB`** -
  [`soilDB::SDA_query()`](http://ncss-tech.github.io/soilDB/reference/SDA_query.md)
  ([`fetch_ssurgo_aws_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_aws_data.md))
  and
  [`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md)
  ([`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md))
  for live SSURGO/OSD database access.
- **`digest`** - series-name cache keys in
  [`fetch_osd_horizons_cached()`](https://jjmaynard.github.io/soilSIM/reference/fetch_osd_horizons_cached.md).
- **`future` / `future.apply`** - parallel backend for
  `simulate_profile_depths(..., parallel = TRUE)`, reached through
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  (`R/parallel.R`).
- **`dplyr`** - data manipulation throughout (`group_by`, `mutate`,
  `left_join`, `select`, `summarise`, `bind_rows`, etc.).
- **soilSIM internals**:
  [`tri_dist()`](https://jjmaynard.github.io/soilSIM/reference/tri_dist.md),
  [`ilr_forward()`](https://jjmaynard.github.io/soilSIM/reference/ilr_forward.md)/[`ilr_inverse()`](https://jjmaynard.github.io/soilSIM/reference/ilr_inverse.md)
  and
  [`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)
  (`R/core-distributions.R`);
  [`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
  (`R/core-correlations.R`);
  [`cache_get()`](https://jjmaynard.github.io/soilSIM/reference/cache_get.md)/[`cache_set()`](https://jjmaynard.github.io/soilSIM/reference/cache_set.md)
  (`R/cache.R`);
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  (`R/parallel.R`);
  [`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md)
  (`R/logging.R`);
  [`normalize_requested_properties()`](https://jjmaynard.github.io/soilSIM/reference/normalize_requested_properties.md)
  (`R/adapter-ssurgo-simulate.R`); the constants
  `RANGE_FALLBACK_HALFWIDTH` and `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM`
  (`R/constants.R`).
- **`R/adapter-ssurgo-acquire.R`** -
  [`fetch_ssurgo_aws_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_aws_data.md)
  runs its own narrower SDA query instead of reusing
  [`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md),
  but both read the same SSURGO tables.
- **Downstream consumers**:
  - **`R/adapter-ssurgo-simulate.R`’s
    [`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md)**
    is the live in-package consumer of the component/property half of
    this group. It calls
    [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
    and
    [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md),
    performs the `sim_comppct` component-to-horizon join itself, then
    calls
    [`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)
    per cokey (with matrices from
    [`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)),
    as the SSURGO prior-side data for `R/core-fusion.R`’s fusion
    functions. It does not call
    [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
    and it does not use any of the profile-depth functions.
  - **The profile-depth functions**
    ([`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)
    and everything below it) have no in-package caller; they are a
    stand-alone facility (see the profile-depth vignette).
  - **AWS / van Genuchten modeling** (`R/model-aws.R`) has no
    function-level call to or from this file; it is self-contained.

## Data Flow In/Out

**In:** - SSURGO component data (`mukey`, `cokey`, `compname`,
`comppct_l/r/h`) - input to
[`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md). -
SSURGO horizon data (`hzname`, `genhz`, `sim_comppct`,
texture/bulk-density/water-retention/RFV/pH/ CEC/OM and further
`_l/_r/_h` triplets) - input to
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md);
horizon depth triplets (`hzdept_*`, `hzdepb_*`) - input to the
depth-simulation functions. - OSD horizon distinctness data, fetched
live (and cached per series) via
[`soilDB::fetchOSD()`](http://ncss-tech.github.io/soilDB/reference/fetchOSD.md). -
A mukey (string/numeric) - input to
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)’s
default method, which queries SSURGO itself. - An existing
[`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html) -
input to
[`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)
and
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)’s
collection method.

**Out:** - Simulated component percentages: one row per component with
`sim_comppct`
([`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)). -
Simulated per-cokey property realizations: one row per horizon x
realization with simulated bulk density, water retention, texture, RFV,
pH, CEC, SOC and chemistry columns plus identifiers and `bound_sd`
([`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md)). -
`bound_sd` on horizon data
([`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)). -
Horizon-thickness variability: one row per horizon with `thickness_sd`
([`simulate_soil_profile_thickness()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_profile_thickness.md)). -
Simulated/perturbed `SoilProfileCollection`s: `sim_comppct` realizations
per input profile with perturbed horizon depths
([`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md),
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)). -
QC data frames flagging out-of-range simulated depths
([`evaluate_simulated_depths()`](https://jjmaynard.github.io/soilSIM/reference/evaluate_simulated_depths.md)).

## Known Limitations

- **[`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)**
  requires `soil_profile`’s horizons to already carry a `sim_comppct`
  column (used to derive `n_simulations`).
  [`simulate_component_composition()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_composition.md)
  produces it at per-**component** grain, not per-**horizon** grain, so
  callers who use this function *directly* (not via
  [`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md))
  must
  [`dplyr::left_join()`](https://dplyr.tidyverse.org/reference/mutate-joins.html)
  the two by `cokey` before calling it, or it errors with a
  missing-column condition. `sim_comppct` must be a single value per
  profile; `sim_comppct = 0` is not guarded.
- **[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)’s
  default method** derives and joins `sim_comppct` internally, but the
  draw is not controlled by `seed` (the seed is applied afterward,
  inside the collection method), so identical `seed` values give
  identical depth simulation only conditional on the same `sim_comppct`.
- **`hzname`-keyed profile logic**:
  [`simulate_soil_profile_thickness()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_profile_thickness.md)
  and the final clamping step of
  [`simulate_and_perturb_soil_profiles()`](https://jjmaynard.github.io/soilSIM/reference/simulate_and_perturb_soil_profiles.md)
  identify horizons by `hzname` alone; profiles that repeat a horizon
  name are pooled/duplicated.
- **Depth-bound clamping needs bounds**: when a component has no
  `hzdept_l`/`hzdepb_h` (common in SSURGO), the thickness simulation
  uses +/-2 cm fallback bounds but the final clamp to the original
  low/high range is not applied, and
  [`evaluate_simulated_depths()`](https://jjmaynard.github.io/soilSIM/reference/evaluate_simulated_depths.md)
  cannot assess those horizons.
- **Live services**:
  [`fetch_ssurgo_aws_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_aws_data.md)
  needs Soil Data Access and
  [`query_osd_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/query_osd_distinctness.md)
  needs the OSD service (the latter is cached per series;
  [`attach_osd_boundary_distinctness()`](https://jjmaynard.github.io/soilSIM/reference/attach_osd_boundary_distinctness.md)
  degrades to `bound_sd = NA` when it is unavailable).
- **Parallel workers** require `soilSIM` to be installed and attached,
  not merely loaded with `devtools::load_all()`.

## Usage Example

``` r

library(soilSIM)

# simulate_profile_depths() is internal, so call it with `:::`. It derives and joins
# sim_comppct itself (simulate_component_composition() -> left_join by cokey).
# Requires live network access (SSURGO Soil Data Access + Official Series Descriptions).
simulated_profiles <- soilSIM:::simulate_profile_depths("123456", n_simulations = 100, seed = 123)

# Calling simulate_and_perturb_soil_profiles() directly (bypassing simulate_profile_depths())
# requires the manual component-to-horizon join:
component_data <- simulate_component_composition(ssurgo_component_data, n_simulations = 100)
horizon_data <- dplyr::left_join(
  ssurgo_horizon_data,
  component_data[, c("cokey", "sim_comppct")],
  by = "cokey"
)
horizon_data$id <- horizon_data$compname
aqp::depths(horizon_data) <- id ~ hzdept_r + hzdepb_r
aqp::hzdesgnname(horizon_data) <- "hzname"

simulated_profiles <- soilSIM:::simulate_and_perturb_soil_profiles(horizon_data[1, ])
```
