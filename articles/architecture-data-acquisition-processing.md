# Data Acquisition & Processing

## Overview

This functional group is soilSIM’s SSURGO data-source adapter. It is the
entry point of the tabular soilSIM pipeline: it acquires raw tabular
soil survey data from USDA-NRCS’s Soil Data Access (SDA) service for a
user-specified area of interest, cleans and standardizes that data
(parsing malformed strings, removing statistical/physical outliers,
aggregating rock-fragment fractions, flagging restrictive and organic
horizons, recovering components that have no horizon rows), and then
infills missing low/representative/high (“triplet”) property values
using a hierarchy of pedologically-informed recovery strategies
(horizon-name matching, depth-weighted averaging, within- and
cross-component interpolation, related-property estimation, and
pedotransfer functions such as Saxton-Rawls and organic-material
estimates). The three files covered here - `adapter-ssurgo-acquire.R`,
`adapter-ssurgo-process.R`, and `adapter-ssurgo-infill.R` - together
turn a WKT polygon and a list of property names into a horizon/component
data set with `_l`/`_r`/`_h` triplet columns filled wherever a value can
be recovered, ready to be handed to the [Statistics &
Diagnostics](https://jjmaynard.github.io/soilSIM/articles/architecture-statistics-diagnostics.md)
module and the [Monte Carlo
Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-monte-carlo-simulation.md)
core. The downloader also relies on two shared validation files,
`geometry.R` (WKT/geometry validation) and `property-names.R`
(property-name lists and synonym validation), documented in
[Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md).

**Exported vs. internal.** Exported from these three files:
[`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md),
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md),
[`process_ssurgo_components()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_components.md),
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md),
[`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md),
[`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md),
[`create_custom_property_config()`](https://jjmaynard.github.io/soilSIM/reference/create_custom_property_config.md),
[`create_validation_config()`](https://jjmaynard.github.io/soilSIM/reference/create_validation_config.md),
[`add_range_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_range_rule.md),
[`add_relationship_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_relationship_rule.md),
[`apply_validation_rules()`](https://jjmaynard.github.io/soilSIM/reference/apply_validation_rules.md),
[`summarize_unsuitable_horizons()`](https://jjmaynard.github.io/soilSIM/reference/summarize_unsuitable_horizons.md),
[`learn_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/learn_property_ranges.md),
[`property_contextual_ranges()`](https://jjmaynard.github.io/soilSIM/reference/property_contextual_ranges.md),
[`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md),
[`infill_water_retention_saxton_rawls_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_water_retention_saxton_rawls_integrated.md),
and
[`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md).
Everything else described below - notably
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md),
[`fetch_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_data.md),
[`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md),
[`compute_mukey_horizon_quantiles()`](https://jjmaynard.github.io/soilSIM/reference/compute_mukey_horizon_quantiles.md)
and every `*_working` helper - is internal and reached with
`soilSIM:::name()`. Two helpers from `R/utils.R` that this group leans
on are exported:
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
and
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md).

**Organic horizons and rock fragments.** Organic (O) horizons are
treated as real soil material: they keep their true depth, are infilled
(never excluded) by the infilling functions, and receive
organic-appropriate estimated properties instead of mineral pedotransfer
values; real reported SSURGO values are never overwritten, and organic
texture is left `NA`. Rock-fragment volume is fetched from the `chfrags`
table (`fragvol_l/r/h`), summed per horizon, and a horizon with no
`chfrags` rows is a genuine 0%. See [Organic-horizon
handling](#organic-horizon-handling) and [Rock-fragment
volume](#rock-fragment-volume).

## Core Functions

### 1. **`download_ssurgo_tabular()`** - Master Download Function (internal)

**Purpose**: Downloads SSURGO tabular horizon/component/restriction data
for an AOI from Soil Data Access, with input validation, caching,
rock-fragment aggregation, unsuitable-horizon flagging, component
recovery, and data-quality validation.

**Parameters**:

``` r

download_ssurgo_tabular(
  aoi_wkt,                     # Character. WKT representation of the area of interest (EPSG:4326).
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry", "ph1to1h2o",
                 "cec7", "om", "wthirdbar", "wfifteenbar",
                 "caco3", "ec", "ecec", "gypsum", "sar",   # 5 chemistry properties
                 "rfv"),                                   # rock fragment volume (chfrags)
  include_restrictions = TRUE, # Logical. Include restriction/horizon-suitability fields.
  cache_dir = NULL,            # Character. Directory for caching; NULL disables caching.
  force_download = FALSE,      # Logical. Bypass cache and force a fresh download.
  validate_data = TRUE,        # Logical. Run data-quality validation on the result.
  mukey_raster = NULL,         # Optional pre-fetched terra::SpatRaster of mukeys for the same AOI.
  verbose = getOption("ssurgo.verbose", FALSE)  # Logical. Emit progress log messages.
)
```

`properties` are matched exactly against the rows of
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md);
a name without a lookup row is not requested (validation may accept it
as a synonym, but the SQL query does not). Passing `mukey_raster` (for
example from
[`fetch_ssurgo_mukey_raster()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_mukey_raster.md))
skips the function’s own
[`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
call.

**Returns**: A list with `ssurgo_data` (combined horizon/component data
with restriction flags), `mu` (the gridded map-unit key coverage, a
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)),
`metadata` (download/processing metadata), `validation_results` (from
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
if `validate_data = TRUE`), `cache_info` (cache hit/write status),
`components_missing_horizons` (components with a real `comppct` but no
horizon rows and no AOI sibling to recover from: `mukey`, `cokey`,
`compname`, `comppct_l/r/h`) and `components_recovered` (components
whose profile was synthesized from AOI siblings: `mukey`, `cokey`,
`compname`, `n_sibling_cokeys_used`). On a cache hit the two component
data frames are always empty placeholders.

**Algorithm**: Validates inputs via
[`validate_download_inputs_ssurgo()`](https://jjmaynard.github.io/soilSIM/reference/validate_download_inputs_ssurgo.md);
if `cache_dir` is set and not bypassed, checks
[`check_ssurgo_cache()`](https://jjmaynard.github.io/soilSIM/reference/check_ssurgo_cache.md)
and returns cached data immediately on a hit (re-validating if
requested). On a cache miss, it builds the property lookup table
([`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)),
resolves the AOI to map unit keys
([`process_aoi_and_get_mukeys_working()`](https://jjmaynard.github.io/soilSIM/reference/process_aoi_and_get_mukeys_working.md)),
executes the SDA SQL query
([`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)),
aggregates rock-fragment volume if `"rfv"` was requested
([`aggregate_rock_fragment_volume_working()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_rock_fragment_volume_working.md)),
adds restriction/unsuitable-horizon indicators
([`add_restriction_indicators_working()`](https://jjmaynard.github.io/soilSIM/reference/add_restriction_indicators_working.md),
or a bare
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
call when restrictions are excluded), recovers horizonless components
([`fetch_ssurgo_all_components_working()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_all_components_working.md)
then
[`recover_missing_horizon_components()`](https://jjmaynard.github.io/soilSIM/reference/recover_missing_horizon_components.md)),
validates the result
([`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)),
writes it to cache if enabled
([`cache_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/cache_ssurgo_data.md)),
and finally assembles timing/quality metadata
([`create_download_metadata()`](https://jjmaynard.github.io/soilSIM/reference/create_download_metadata.md)).

### 2. **`build_ssurgo_property_lookup()`**

**Purpose**: Builds the property-name lookup table mapping the 15
supported SSURGO property base names to their `_l`/`_r`/`_h` SQL column
expressions.

**Parameters**: None.

**Returns**: A data frame with columns `Property`, `SSURGO_Label_Low`,
`SSURGO_Label_Rep`, `SSURGO_Label_High`, one row per supported property:
`sandtotal`, `claytotal`, `silttotal`, `dbovendry`, `ph1to1h2o`, `cec7`,
`om`, `wthirdbar`, `wfifteenbar`, the chemistry properties `caco3`,
`ec`, `ecec`, `gypsum`, `sar`, and `rfv`. Every row is a plain
`chorizon` column except `rfv`, whose expressions are
`chf.fragvol_l AS rfv_l`, `chf.fragvol_r AS rfv_r` and
`chf.fragvol_h AS rfv_h` (the `chfrags` child table aliased to soilSIM’s
internal `rfv_*` names).

**Algorithm**: Static
[`data.frame()`](https://rdrr.io/r/base/data.frame.html) construction -
a hardcoded lookup, not derived from the input properties.
`predefined_properties("ssurgo")` returns its `Property` column.

### 3. **`process_aoi_and_get_mukeys_working(aoi_wkt, verbose = FALSE, mukey_raster = NULL)`**

**Purpose**: Converts a WKT area of interest into the set of SSURGO map
unit keys (mukeys) that intersect it.

**Parameters**: `aoi_wkt` - WKT geometry string; `verbose` - emit debug
log messages; `mukey_raster` - optional already-fetched mukey
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
for the same AOI (used instead of a new network call).

**Returns**: A list with `aoi` (the reprojected `terra` polygon, as a
bounding-box extent polygon), `mu` (the
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of mukeys, from
[`soilDB::mukey.wcs()`](http://ncss-tech.github.io/soilDB/reference/mukey.wcs.md)
or the supplied `mukey_raster`), and `mukey_list` (unique, non-`NA`
mukey values).

**Algorithm**: `terra::vect(aoi_wkt, crs = "epsg:4326")` →
[`terra::project()`](https://rspatial.github.io/terra/reference/project.html)
to `EPSG:5070` (CONUS Albers) → collapses to its bounding-box polygon
via `terra::as.polygons(terra::ext(aoi))` →
`soilDB::mukey.wcs(aoi, db = "gssurgo")` to fetch the gridded map-unit
key coverage (skipped when `mukey_raster` is supplied) → extracts unique
non-`NA` mukey values. The mukey lookup therefore covers the bounding
box of the input polygon. Both the spatial conversion and the mukey
fetch are wrapped in
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) blocks that
[`stop()`](https://rdrr.io/r/base/stop.html) with a descriptive message
on failure.

### 4. **`execute_ssurgo_query_working(mukey_list, properties, ssurgo_lookup, include_restrictions = TRUE, verbose = FALSE)`**

**Purpose**: Constructs and executes the SQL query against Soil Data
Access for the requested mukeys and properties.

**Parameters**: `mukey_list` - mukeys to filter on (coerced with
[`as.integer()`](https://rdrr.io/r/base/integer.html)); `properties` -
requested property base names (exact match against the lookup);
`ssurgo_lookup` - lookup table from
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md);
`include_restrictions` - whether to join `corestrictions`/`chtexture`
and select restriction fields; `verbose` - log query submission/result
details.

**Returns**: A data frame of raw query results (component, horizon,
requested property `_l/_r/_h` columns, `chfragskey` (when `rfv` is
requested), and, if requested, restriction fields `texcl`, `lieutex`,
`desgnmaster`, `reskind`, `resdept_l/r/h`, `resthk_l/r/h`), or an empty
[`data.frame()`](https://rdrr.io/r/base/data.frame.html) if the query
returns no rows.

**Algorithm**: Filters the lookup table to the requested properties,
formats the mukey list as a quoted SQL `IN (...)` clause, builds the
`SELECT` column list (component/horizon core columns + `chf.chfragskey`
when `"rfv"` is requested + the requested `_l/_r/_h` property
expressions + optional restriction columns), and joins `mapunit` →
`component` → `chorizon` (INNER JOINs) → `chfrags` (LEFT JOIN, only when
`"rfv"` is requested) and, if restrictions requested, `corestrictions`
and the representative `chtexturegrp` → `chtexture` (LEFT JOINs),
ordered by `cokey, hzdept_r`. A layered horizon has several texture
rows; their `texcl`/`lieutex` values are joined with `"; "` so they do
not repeat the horizon. Where a component has several restriction
records, each horizon keeps one (a restrictive `reskind` first, then the
shallowest top). Because of the INNER JOIN on `chorizon`, a component
with no horizon rows is absent from the result (see component recovery
below). Executes via
[`soilDB::SDA_query()`](http://ncss-tech.github.io/soilDB/reference/SDA_query.md);
on error, logs the failing query and re-raises via
[`stop()`](https://rdrr.io/r/base/stop.html).

### 5. **`aggregate_rock_fragment_volume_working(ssurgo_data, verbose = FALSE)`**

**Purpose**: Collapses per-fragment-size-class rock fragment volume rows
into a single summed RFV value per horizon, and represents a horizon
with no fragment rows as a genuine zero.

**Parameters**: `ssurgo_data` - data frame containing `rfv_l/_r/_h`,
`chkey`, and `chfragskey`; `verbose` - log aggregation stats.

**Returns**: `ssurgo_data` with per-record duplicate rows and
`chfragskey` removed, and RFV columns replaced by the per-`chkey` sum
over every `chfrags` record (data without `rfv_*` or
`chkey`/`chfragskey` columns is returned unchanged). Totals are capped
at 95; a total no record reports stays `NA`. A chorizon with zero
`chfrags` rows gets `rfv_l = rfv_r = rfv_h = 0`, not `NA`, so it is
distinguishable from a horizon whose fragment data was never queried.

**Algorithm**: No-ops if the RFV columns or `chkey`/`chfragskey` aren’t
present. Otherwise coerces available RFV columns to numeric, keeps one
row per `chfrags` record (`chkey` + `chfragskey`, which removes
duplicate joins from other tables), then sums by `chkey`; a column with
no reported value stays `NA` and totals are capped at 95. Horizons with
no record are appended with `0/0/0`. Drops the per-record RFV columns
and `chfragskey` from `ssurgo_data`, left-joins the totals back on
`chkey`, and de-duplicates rows.

### 6. **`add_restriction_indicators_working(ssurgo_data, verbose = FALSE)`**

**Purpose**: Derives a suite of restriction/suitability flag columns
from horizon names, texture class, and restriction-kind fields, then
applies
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
to produce the `unsuitable_horizon` flag.

**Parameters**: `ssurgo_data` - data frame with restriction-related
columns (`reskind`, `resdept_l/_r`, `texcl`, `lieutex`, `hzname`,
`desgnmaster`, `hzdept_r`); `verbose` - log detection counts.

**Returns**: `ssurgo_data` with added columns
`missing_required_properties`, `restriction_top`,
`hz_below_restriction`, `has_reskind_restriction`, `is_cemented`,
`horizon_suggests_restriction`, `organic_horizon`,
`texture_suggests_restriction`, `is_potentially_restrictive`, and
`unsuitable_horizon`.

**Algorithm**: Checks which representative-value (`_r`) property columns
among `dbovendry_r`, `rfv_r`, `claytotal_r`, `ph1to1h2o_r`,
`sandtotal_r`, `silttotal_r`, `cec7_r`, `om_r`, `wthirdbar_r`,
`wfifteenbar_r` are present and flags rows missing any of them
(`missing_required_properties`); computes an effective restriction top
depth (`dplyr::coalesce(resdept_l, resdept_r)`) and whether the horizon
lies at/below it; pattern-matches `reskind` against bedrock/pan/cemented
keywords combined with the missing-properties and below-restriction
flags (`has_reskind_restriction`); flags cemented/indurated texture
(`is_cemented`); pattern-matches `hzname`/`desgnmaster` for
restriction-suggestive designations (`Cr`/`Cd`/`Cx`, “R” master,
fragipan/duripan/etc., or an `m`-suffix) and for organic horizons
(`organic_horizon`); flags cemented/indurated/bedrock texture class or
in-lieu-texture (`texture_suggests_restriction`); ORs the restriction
indicators into `is_potentially_restrictive`. Finally calls
`is_unsuitable(ssurgo_data, hzname_col = "hzname")` (default
`exclude_organic = FALSE`, so organic horizons are flagged unsuitable
here) inside a `tryCatch`, falling back to a simplified regex +
organic/restrictive-flag combination if that call errors. The infilling
functions later recompute the flag with `exclude_organic = TRUE`.

### 7. **Component recovery** - `fetch_ssurgo_all_components_working()`, `recover_missing_horizon_components()`, `synthesize_component_horizons_from_siblings()`

**Purpose**: SSURGO has real components (with a `comppct`) that have
zero `chorizon` rows in SDA - a common gap for minor components. The
INNER JOIN in
[`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)
silently drops them. Recovery is always on in
[`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
and runs after rock-fragment and restriction processing (so it averages
fully processed sibling columns) and before validation and caching.

- **`fetch_ssurgo_all_components_working(mukey_list, verbose = FALSE)`** -
  queries the `component` table alone (no horizon join) and returns
  `mukey`, `cokey`, `compname`, `comppct_l/r/h`; a best-effort step that
  logs a warning and returns an empty data frame if the query fails.
- **`recover_missing_horizon_components(ssurgo_data, all_components, verbose = FALSE)`** -
  finds cokeys in `all_components` that are absent from `ssurgo_data`;
  for each, looks for other cokeys with the same `compname` in
  `ssurgo_data` and builds a profile from them. Returns
  `list(ssurgo_data, components_missing_horizons, components_recovered)`.
  The `chkey` column is coerced to character when synthesized rows are
  appended; `infill_method` and `component_synthesized` are backfilled
  (`""`/`FALSE`) on the real rows.
- **`synthesize_component_horizons_from_siblings(target_component, sibling_horizons)`** -
  aligns sibling horizons by `classify_genhz(hzname)` group
  (`O`/`A`/`E`/`B`/`C`/`Cr`/`R`; unclassifiable names are dropped) and
  averages within each group: numeric columns by arithmetic mean,
  `hzname` and other character/logical columns by most frequent non-`NA`
  value; `mukey`/`cokey`/`compname`/`comppct_*` come from the target and
  `chkey` is `"synth_<cokey>_<genhz>"`. Synthesized rows carry
  `infill_method = "component_aoi_average"` and
  `component_synthesized = TRUE`.

Components without an AOI sibling stay out of `ssurgo_data` and are
reported in `components_missing_horizons`.

## Utility Functions (adapter-ssurgo-acquire.R)

- **`validate_download_inputs_ssurgo(aoi_wkt, properties, include_restrictions = TRUE, strict_geometry = TRUE, max_area_deg2 = 100)`** -
  SSURGO-specific input validator; runs
  [`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md)
  for basic type/range checks, then
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md)
  (bounds `[-180,180] x [-90,90]`, area limits, vertex/part complexity
  warnings) and
  `validate_properties_with_synonyms(property_lookup = "ssurgo")`,
  merging errors/warnings into one result with `valid`, `errors`,
  `warnings`, `corrected_parameters`, and `validation_metadata`.
- **`validate_download_inputs_ssurgo_with_config(aoi_wkt, properties, include_restrictions = TRUE, config_file = NULL, log_validation = TRUE)`** -
  config-file-aware variant of the same geometry/property validation,
  loading defaults via
  [`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md)/`default_config("validation")`
  (`strict_geometry` and `max_area_deg2` default to `TRUE`/`100` when
  absent) and optionally generating a report via
  [`diagnose_ssurgo_download()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_ssurgo_download.md).
  Not called by the download path.
- **`diagnose_ssurgo_download(validation_results)`** - turns a
  validation-results list into a summary report (`PASSED`/`FAILED`
  status, error/warning counts, geometry and property summaries),
  defensively handling missing/malformed metadata.
- **`check_ssurgo_cache(aoi_wkt, properties, include_restrictions, cache_dir, max_age_days = 30, verbose = FALSE)`** -
  looks up a cache file keyed by
  [`generate_ssurgo_cache_key()`](https://jjmaynard.github.io/soilSIM/reference/generate_ssurgo_cache_key.md),
  rejecting it if missing, older than `max_age_days`, or structurally
  invalid (must contain `data`/`mu`/`metadata`).
  [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
  always uses the 30-day default.
- **`cache_ssurgo_data(data, mu, aoi_wkt, properties, include_restrictions, cache_dir, compress = TRUE, verbose = FALSE)`** -
  writes an `.rds` cache file (creating `cache_dir` if needed)
  containing the data, spatial `mu`, and metadata (timestamp, request
  parameters, row/cokey counts, R version).
- **`generate_ssurgo_cache_key(aoi_wkt, properties, include_restrictions)`** -
  builds a filename-safe cache key from truncated
  [`digest::digest()`](https://eddelbuettel.github.io/digest/man/digest.html)
  hashes of the AOI WKT and sorted property list, plus a
  restrictions-flag suffix. The key does not depend on `mukey_raster`.
- **`create_download_metadata(start_time, end_time, aoi_wkt, properties, include_restrictions, mukey_count, data_rows, unique_cokeys, spatial_result, validation_results, components_missing_horizons = NULL, components_recovered = NULL)`** -
  assembles the timing, request, spatial-area (`aoi_area_m2`),
  component-recovery counts (`components_missing_horizons_count`,
  `components_recovered_count`), and validation-pass/fail metadata list
  returned alongside downloaded data.
- **`fetch_ssurgo_data(aoi_wkt, properties = c("clay","sand","silt","db","ph","cec","rfv","w3b","w15b"), max_depth = 250, cache_dir = NULL, verbose = FALSE)`**
  (internal) - convenience wrapper that always downloads with
  restrictions + validation on, then depth-filters `ssurgo_data` to
  `hzdepb_r <= max_depth` and attaches a `preparation_metadata` element
  (`max_depth_applied`, `ready_for_simulation = TRUE`,
  `compatible_with_infill_functions = TRUE`). Pass explicit base
  property names (`"sandtotal"`, `"claytotal"`, …): the short names in
  its default value are not rows of the property lookup, so the SQL
  query does not request them.

### 8. **`process_ssurgo_data()`** - Main Processing Entry Point

**Purpose**: Turns raw downloaded SSURGO data into a cleaned,
standardized, infill-ready data set, producing horizon-level,
component-level, and combined views plus a quality report.

**Parameters**:

``` r

process_ssurgo_data(
  raw_data,                    # Raw SSURGO data from download functions.
  processing_options = list(), # Overrides merged over defaults (see below).
  validate_results = TRUE,     # Logical. Run validate_data_quality() (utils.R) on the output.
  max_depth = 250,             # Numeric. Maximum depth (cm) retained in the horizon view.
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

Default `processing_options` (each independently overridable):
`detect_unsuitable = TRUE`, `advanced_cleaning = TRUE`,
`standardize_names = TRUE`, `remove_invalid = TRUE`,
`calculate_derived = TRUE`, `validate_logic = TRUE`,
`preserve_compatibility = TRUE`.

**Returns**: A list with `processed_data` (the main combined output),
`horizon_data`, `component_data`, `processing_metadata` (timing, options
used, row counts, per-stage stats), `validation_results`, and
`quality_report`.

**Algorithm**: Merges user `processing_options` over the defaults via
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md),
then runs three sub-pipelines in sequence:
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md)
for horizon-level cleaning,
[`process_ssurgo_components()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_components.md)
for component-level extraction, and
[`prepare_ssurgo_for_infill()`](https://jjmaynard.github.io/soilSIM/reference/prepare_ssurgo_for_infill.md)
to build the single combined data frame consumed by the infilling
functions. If `validate_results` (or `options$validate_logic`, which is
`TRUE` by default) is true, runs
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
and
[`generate_processing_quality_report()`](https://jjmaynard.github.io/soilSIM/reference/generate_processing_quality_report.md)
on the result. `max_depth` is passed to
[`process_ssurgo_horizons()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_horizons.md);
the combined `processed_data` is filtered by
[`prepare_ssurgo_for_infill()`](https://jjmaynard.github.io/soilSIM/reference/prepare_ssurgo_for_infill.md)
at its own default of 250 cm. The `unsuitable_horizon` column of the
output is computed with
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)
at its default `exclude_organic = FALSE`, so organic horizons are
flagged there.

### 9. **`process_ssurgo_horizons()`**

**Purpose**: Horizon-level cleaning pipeline: standardizes names, flags
unsuitable horizons, cleans each known soil-property column, drops
invalid records, computes derived properties, and tracks statistics at
each stage.

**Parameters**:

``` r

process_ssurgo_horizons(
  raw_data,
  detect_unsuitable = TRUE,   # Flag unsuitable horizons via is_unsuitable().
  advanced_cleaning = TRUE,   # Run clean_property_data(outlier_policy = "soil_aware") per property.
  standardize_names = TRUE,   # Run standardize_property_names(target_standard = "ssurgo").
  remove_invalid = TRUE,      # Drop invalid horizon rows.
  calculate_derived = TRUE,   # Add hzthk_r/hz_midpoint/awc_r if derivable.
  max_depth = 250,
  verbose = FALSE
)
```

**Returns**: A list with `processed_data` (cleaned horizon data frame)
and `processing_stats` (initial/final row counts, retention rate,
unsuitable-horizon count, per-property cleaning reports, removed-invalid
count, depth range/avg thickness, unique cokey count, property
completeness).

**Algorithm**: Sequentially applies each enabled step in a fixed order
(standardize → detect-unsuitable → per-property cleaning via
[`identify_soil_property_columns_working()`](https://jjmaynard.github.io/soilSIM/reference/identify_soil_property_columns_working.md) +
`clean_property_data(outlier_policy = "soil_aware")` →
[`remove_invalid_horizons_working_compatible()`](https://jjmaynard.github.io/soilSIM/reference/remove_invalid_horizons_working_compatible.md)
→
[`calculate_derived_horizon_properties_working()`](https://jjmaynard.github.io/soilSIM/reference/calculate_derived_horizon_properties_working.md)),
recording counts/statistics into `processing_stats` after each stage,
finishing with
[`calculate_property_completeness_working()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_completeness_working.md).

### 10. **`process_ssurgo_components(raw_data, standardize_names = TRUE, remove_invalid = TRUE, verbose = FALSE)`**

**Purpose**: Extracts and cleans the component-level
(one-row-per-`cokey`) subset of the raw data.

**Returns**: A list with `processed_data` (distinct component rows for
the available component columns) and `processing_stats` (row counts,
retention rate, unique cokeys, component-percent range/average).

**Algorithm**: Intersects a fixed list of known component columns
(`cokey`, `compname`, `comppct_r`, taxonomic fields, `mukey`,
`compkind`, `hydgrp`, `hydric`, etc.) with what’s present in `raw_data`,
selects distinct rows on those columns, optionally standardizes names
([`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md)),
removes invalid rows
([`remove_invalid_components_working()`](https://jjmaynard.github.io/soilSIM/reference/remove_invalid_components_working.md)),
and computes derived flags
([`calculate_component_stats_working()`](https://jjmaynard.github.io/soilSIM/reference/calculate_component_stats_working.md)).
Returns an empty result immediately if none of the known component
columns are present.

### 11. **`prepare_ssurgo_for_infill(raw_data, horizon_processing, component_processing, options, verbose = FALSE)`** (internal)

**Purpose**: Builds the single main data frame - starting from
`raw_data` rather than the separately-processed horizon/component
outputs - that downstream infilling functions consume.

**Returns**: A processed data frame: unsuitable-horizon flagged (if
`options$detect_unsuitable`), property-cleaned (if
`options$advanced_cleaning`), with essential columns guaranteed
([`ensure_essential_columns_working()`](https://jjmaynard.github.io/soilSIM/reference/ensure_essential_columns_working.md)),
depth-filtered to `options$max_depth %||% 250`, and sorted by
`cokey, hzdept_r`.

**Algorithm**: Re-derives `unsuitable_horizon` and re-runs
`clean_property_data(outlier_policy = "soil_aware")` per identified
property column directly on `raw_data` (the
`horizon_processing`/`component_processing` arguments are not read;
those outputs exist mainly for their statistics), then guarantees
essential columns exist/typed, filters `hzdepb_r <= max_depth` (keeping
`NA` depths), and arranges rows by component then top depth.

### 12. **`clean_property_data(df, property_name, outlier_policy = c("soil_aware", "aggressive_iqr", "none"), validation_config = NULL, generate_report = FALSE, verbose = FALSE)`**

**Purpose**: The single property-value cleaner for the package: string
parsing, type conversion, infinite-value handling, statistical outlier
flagging, and physical range-limit enforcement, for a property’s
`_l`/`_r`/`_h` columns. Called by both
[`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
and
[`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md).

**Returns**: A list with `data` (cleaned data frame) and, if
`generate_report = TRUE`, `report` (cleaning actions, type-conversion
success rates, outliers detected, string-parsing metadata).

**Algorithm**: For each available `_l/_r/_h` column: parses
character/factor values via
[`advanced_string_parser_vectorized()`](https://jjmaynard.github.io/soilSIM/reference/advanced_string_parser_vectorized.md)
or numerically converts via
[`vectorized_type_conversion()`](https://jjmaynard.github.io/soilSIM/reference/vectorized_type_conversion.md);
coerces non-finite values to `NA`; for the `_r` column only, optionally
applies caller-supplied range-rule validation
([`validate_numeric_ranges()`](https://jjmaynard.github.io/soilSIM/reference/validate_numeric_ranges.md)),
then outlier flagging per `outlier_policy` - `"soil_aware"` (default;
[`detect_statistical_outliers_soil_aware()`](https://jjmaynard.github.io/soilSIM/reference/detect_statistical_outliers_soil_aware.md) -
physically-impossible values for pH/texture/BD, conservative `IQR x 5`
otherwise), `"aggressive_iqr"` (generic
`detect_outliers(method = "iqr", threshold = 3.0)`), or `"none"` - then
[`apply_basic_range_limits()`](https://jjmaynard.github.io/soilSIM/reference/apply_basic_range_limits.md)
for hardcoded plausibility bounds (always; organic-aware when an `om_r`
column is present).
[`clean_ssurgo_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_ssurgo_property_data.md)
is an internal, deprecated shim that forwards here with
`outlier_policy = "aggressive_iqr"`.

### 13. **`compute_mukey_horizon_quantiles(hz_data)`** (internal)

**Purpose**: Computes per-mukey, per-depth 5th/50th/95th percentile
statistics and 90% prediction-interval widths (`_PIW90`) across
simulated horizon data for a wide basket of soil properties, plus (when
texture data and the optional `soiltexture` package are available) the
most probable USDA texture class and its simulation-frequency
probability. This is a downstream/reporting function operating on
already-simulated (`sim_*`-style) data rather than raw acquisition
output; it is co-located here as a reporting utility.

**Parameters**: `hz_data` - simulated horizon data frame with `mukey`,
`hzdept_r`, `hzdepb_r`, and any of a recognized property set
(`sand_total`, `silt_total`, `clay_total`, `db`, `wr_3b`/`wr_15b` water
retention, `rfv`, `ph`, `cec`, `soc`, and optionally van Genuchten
parameters `theta_r`/`theta_s`/`alpha`/`npar`/`ksat`).

**Returns**: A data frame with one row per `mukey`/depth combination,
`_05`/`_50`/`_95`/`_PIW90`-suffixed quantile columns (alphabetically
ordered) for each available property, and, when texture columns and
`soiltexture` are present, the most probable texture class and its
probability.

**Algorithm**: Renames the available recognized property columns to
short internal names, computes grouped (`mukey`, `top`) quantiles at
`q = c(0.05, 0.5, 0.95)` in one
[`dplyr::summarize()`](https://dplyr.tidyverse.org/reference/summarise.html)
pass (multi-function `across()`), derives `_PIW90` as the
95th-minus-5th-percentile difference, reorders columns alphabetically,
then re-attaches `bottom` depth. If `sand`/`silt`/`clay` are present and
`soiltexture` is installed, classifies each simulated row into a USDA
texture class via
[`soiltexture::TT.points.in.classes()`](https://rdrr.io/pkg/soiltexture/man/TT.points.in.classes.html),
tallies per-(mukey, top) class frequency divided by the number of
distinct `simulation_number` values and keeps the modal class and its
probability; otherwise emits a
[`warning()`](https://rdrr.io/r/base/warning.html) and skips texture
classification. It errors if none of the recognized property columns
exist.

### 14. **`generate_processing_quality_report(original_data, processed_data, horizon_stats, component_stats, validation_results)`**

**Purpose**: Blends whichever quality signals are available (validation
score, row-retention rate, horizon property completeness, component
retention) into one weighted 0-1 score and letter grade, renormalizing
weights over only the signals actually present so a missing signal
doesn’t zero out the score.

**Returns**: A list with `overall_quality_score`, `quality_grade`
(`"Excellent"`/`"Good"`/`"Acceptable"`/`"Needs Improvement"`/`"Poor"`/`"Unknown"`),
`data_retention_rate`, a human-readable `processing_summary` string, and
the passed-through stats/validation inputs.

**Algorithm**: Coalesces each of the four candidate signals to
`NA_real_` if unavailable (validation score weight 0.40, retention 0.25,
horizon completeness 0.25, component retention 0.10), takes the weighted
mean over only the non-`NA` signals (renormalizing the weights actually
used), and maps the resulting score to a letter grade via fixed
thresholds (\>=0.9 Excellent, \>=0.8 Good, \>=0.7 Acceptable, \>=0.6
Needs Improvement, else Poor).

## Utility Functions (adapter-ssurgo-process.R)

- **`identify_soil_property_columns_working(df)`** - returns the base
  names (e.g. `"sandtotal"`) of columns in `df` ending in `_r` that
  match a fixed list of 14 known SSURGO properties (`sandtotal`,
  `claytotal`, `silttotal`, `dbovendry`, `dbthirdbar`, `ph1to1h2o`,
  `cec7`, `om`, `rfv`, `wthirdbar`, `wfifteenbar`, `awc`, `ksat`,
  `fragvol`). The chemistry properties `caco3`, `ec`, `ecec`, `gypsum`
  and `sar` are not in the list, so
  [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
  does not pre-clean them;
  [`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md)
  cleans them when it infills them.
- **`calculate_property_completeness_working(df)`** - fraction of
  non-`NA` `_r` values per identified property.
- **`remove_invalid_horizons_working_compatible(df, max_depth = 250, verbose = FALSE)`** -
  drops rows with negative/missing/inconsistent depths
  (`hzdepb_r <= hzdept_r`, `hzdepb_r > max_depth`,
  `hzdept_r >= max_depth`) or missing/empty `cokey`; a horizon that
  straddles `max_depth` is dropped, not truncated.
- **`remove_invalid_components_working(df, verbose = FALSE)`** - drops
  rows with missing/empty `cokey` or `comppct_r` outside `[0, 100]`.
- **`calculate_component_stats_working(df, verbose = FALSE)`** - adds
  `is_major_component` (`comppct_r >= 15`) and
  `has_taxonomic_classification` (non-`NA` `taxclname`) flags.
- **`calculate_derived_horizon_properties_working(df, verbose = FALSE)`** -
  adds `hzthk_r`, `hz_midpoint`, and `awc_r`
  (`wthirdbar_r - wfifteenbar_r`) when derivable and not already
  present.
- **`ensure_essential_columns_working(df)`** - synthesizes placeholder
  `cokey`/`hzname` if missing, coerces `hzdept_r`/`hzdepb_r` to numeric.

### 15. **`infill_soil_property()`** - Core Per-Property Infilling Function (internal)

**Purpose**: Fills missing representative (`_r`) and range (`_l`/`_h`)
values for a single soil property, using a six-strategy recovery
hierarchy. Restrictive layers (bedrock/R, Cr/Cd, fragipan/duripan,
cemented, and the strict-mode C-designations of
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md))
are excluded from both being infilled and being used as sources; organic
(O) horizons are not excluded - they are infilled and receive
organic-appropriate estimates.

**Parameters**:

``` r

infill_soil_property(
  df,                          # Input soil data frame.
  property_name,               # Single property base name (e.g. "claytotal"); "rfv" is special-cased.
  property_config = NULL,      # Optional config from default_property_config()/create_custom_property_config(); auto-looked-up if NULL.
  max_depth = 250,              # Depth (cm) constraint on which rows are eligible for infilling.
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Returns**: `df` with the property’s `_r` column infilled where
possible, `_l`/`_h` range values infilled, and `unsuitable_horizon`,
`infill_method` (audit trail string per row) and
`property_data_complete` columns added/updated.

**Algorithm**: Delegates to
[`infill_rfv_property_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_rfv_property_integrated.md)
for `property_name == "rfv"`. Otherwise: ensures bookkeeping columns
exist
([`ensure_infilling_columns()`](https://jjmaynard.github.io/soilSIM/reference/ensure_infilling_columns.md)),
cleans the property
([`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md)),
computes `unsuitable_horizon` via
`is_unsuitable(exclude_organic = TRUE)` (overwriting any existing
column), resolves `property_config` via
[`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md)
if not supplied, and identifies “problematic” cells (missing, suitable,
within `max_depth`). If nothing is problematic, only applies range
infilling and returns early. Otherwise groups by `cokey` (or `compname`,
via
[`determine_grouping_column()`](https://jjmaynard.github.io/soilSIM/reference/determine_grouping_column.md))
and applies, in order: **Strategy 1-3** inside
[`process_property_group()`](https://jjmaynard.github.io/soilSIM/reference/process_property_group.md)
→
[`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md)
(horizon-name matching, then depth-weighted averaging, then
within-component interpolation - each only proceeding if the prior
strategy left cells unfilled); **Strategy 4**
[`cross_component_property_interpolation()`](https://jjmaynard.github.io/soilSIM/reference/cross_component_property_interpolation.md)
(whole-dataset level, uses other components’ data at similar depths);
**Strategy 5**
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)
(whole-dataset level, pedological relationships e.g. texture-sum,
Saxton-Rawls water retention, clay/OM-based CEC, and the
organic-material estimates); **Strategy 6**
[`process_property_group_fallback()`](https://jjmaynard.github.io/soilSIM/reference/process_property_group_fallback.md)
→
[`apply_group_fallback_mean()`](https://jjmaynard.github.io/soilSIM/reference/apply_group_fallback_mean.md)
(per-group depth-weighted or plain mean, last resort). Finishes with
[`infill_property_range_values()`](https://jjmaynard.github.io/soilSIM/reference/infill_property_range_values.md)
to fill `_l`/`_h` and enforce `_l <= _r <= _h` ordering. Only cells that
are `NA` (after cleaning) are filled; reported values are kept.
Strategies 1-4 and 6, and the range infill, run on organic and mineral
rows separately, so neither class borrows from the other; a cell with no
same-class source and no estimate stays `NA`.

### 16. **`process_soil_properties_comprehensive()`** - the single infilling orchestrator

**Purpose**: Orchestrates
[`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md)
(and RFV’s special path) across a whole property set in three phases,
with optional post-hoc filtering. Both the tabular pipeline and the
raster-fusion pipeline (via the internal
[`infill_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_ssurgo_data.md)
wrapper in `adapter-ssurgo-simulate.R`, which passes the 15 standard
SSURGO properties present in the data) route through this.

**Parameters**:

``` r

process_soil_properties_comprehensive(
  df,
  properties = NULL,           # NULL = auto-detect via auto_detect_soil_properties().
  max_depth = 250,
  water_retention_method = c("saxton_rawls", "generic"),
  remove_unsuitable = FALSE,   # Drop unsuitable-horizon rows from the output.
  remove_incomplete = FALSE,   # Drop rows incomplete in required_properties.
  required_properties = NULL,  # Defaults to `properties` if remove_incomplete and NULL.
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

**Returns**: `df` with all requested properties infilled, plus
`processing_log`, `processing_time`, and `properties_processed`
attributes attached (`attr(df, ...)`).

**Algorithm**: Auto-detects properties if not given
([`auto_detect_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/auto_detect_soil_properties.md)),
validates them
([`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md),
warnings only), ensures bookkeeping columns
([`ensure_infilling_columns()`](https://jjmaynard.github.io/soilSIM/reference/ensure_infilling_columns.md)),
then processes in three phases: **Phase 1** foundation properties
(`sandtotal`, `claytotal`, `silttotal`, `dbovendry`, `om`, `rfv`, in
that order - `om` here so the water-retention step can read it) via
[`process_single_property()`](https://jjmaynard.github.io/soilSIM/reference/process_single_property.md);
**Phase 2** water retention (`wthirdbar`, `wfifteenbar`) -
`infill_water_retention_saxton_rawls_integrated(overwrite = FALSE)`
where texture + bulk density columns are all present and
`water_retention_method = "saxton_rawls"` (default), followed by a
[`process_single_property()`](https://jjmaynard.github.io/soilSIM/reference/process_single_property.md)
generic-hierarchy pass for any remaining gaps (including organic-horizon
rows); `"generic"` sends water retention straight through the hierarchy
(which itself falls back to Saxton-Rawls at strategy 5); **Phase 3**
remaining (“chemical”) properties (for example `ph1to1h2o`, `cec7`,
`caco3`, `ec`, `ecec`, `gypsum`, `sar`) via
[`process_single_property()`](https://jjmaynard.github.io/soilSIM/reference/process_single_property.md).
Optionally applies
[`apply_data_filtering()`](https://jjmaynard.github.io/soilSIM/reference/apply_data_filtering.md)
afterward, and logs a summary
([`generate_processing_summary()`](https://jjmaynard.github.io/soilSIM/reference/generate_processing_summary.md))
if verbose. After the call `unsuitable_horizon` no longer marks organic
horizons (it was recomputed with `exclude_organic = TRUE`).

### 17. **`infill_rfv_property_integrated(df, max_depth = 250, verbose = FALSE)`** (internal)

**Purpose**: Specialized rock-fragment-volume infilling, applying
row-level texture-informed imputation rather than the general
multi-strategy hierarchy, plus a near-zero fill for organic material.

**Returns**: `df` with `rfv_l/_r/_h` populated for suitable, in-depth
rows, and `infill_method` annotated `"rfv_specialized; "` (or
`"rfv:related_organic_near_zero; "` for organic rows).

**Algorithm**: Determines the suitable + within-`max_depth` row set
(uses an existing `unsuitable_horizon` column, else
`is_unsuitable(exclude_organic = TRUE)`). Organic-material rows with a
missing `rfv_r` are filled up front with `rfv_r = 0.5`, `rfv_l = 0`,
`rfv_h = 3` (organic material structurally carries essentially no rock
fragments) and skipped by the loop. For each remaining row it calls
[`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md),
then finishes with
[`infill_property_range_values()`](https://jjmaynard.github.io/soilSIM/reference/infill_property_range_values.md)
for any remaining range gaps. Because the row imputation runs on every
suitable in-depth row, the `_l`/`_h` of reported values are re-spread
(see next entry).

### 18. **`impute_rfv_values(row)`** (exported)

**Purpose**: Row-level RFV imputation used by
[`infill_rfv_property_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_rfv_property_integrated.md).

**Returns**: A one-row data frame (input fields carried through) with
`rfv_l`/`rfv_r`/`rfv_h` set.

**Algorithm**: If `rfv_r` is missing: `0.5` (`_l` 0.1, `_h` 1.0) when
sand + silt + clay sum to 95-105, else `2.0` (`_l` 0.5, `_h` 5.0). An
exact zero passes through unchanged as `(0, 0, 0)` - a genuine
zero-fragment horizon is a valid value, and
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)’s
zero-width-interval handling treats it as a degenerate “always draw
exactly `r`” distribution. A non-zero value `<= 0.01` becomes
`rfv_r = 0.1` (`_l` 0.05, `_h` 0.5), since the generic spread would
otherwise produce `low > high`. Any other value is clamped to
`[0.1, 85]` with a +/-30% `_l/_h` spread (`_l` at least 0.05, `_h` at
most 85).

### 19. **`infill_water_retention_saxton_rawls_integrated()`**

**Purpose**: Estimates missing field-capacity (`wthirdbar`) and
wilting-point (`wfifteenbar`) values from texture, bulk density, rock
fragments, and organic matter via the Saxton-Rawls pedotransfer
function.

**Parameters**:

``` r

infill_water_retention_saxton_rawls_integrated(
  df,
  max_depth = 250,
  add_ranges = TRUE,    # Also populate _l/_h range columns.
  overwrite = FALSE,    # If TRUE, re-estimate even where _r already has a value.
  verbose = FALSE
)
```

**Returns**: `df` with `wthirdbar_r`/`wfifteenbar_r` (and `_l`/`_h` if
`add_ranges`) filled where texture + bulk density inputs are complete;
unchanged if `claytotal_r`/`sandtotal_r`/`silttotal_r`/`dbovendry_r`
aren’t all present.

**Algorithm**: Requires all four texture/bulk-density columns to be
present (returns `df` unchanged with a warning log otherwise).
Computes/reuses `unsuitable_horizon`
(`is_unsuitable(exclude_organic = TRUE)` when the column is absent),
builds a suitable+in-depth processing mask, and (unless `overwrite`)
restricts to rows where the target `_r` value is still missing and
texture + bulk density are finite. Row by row, calls
[`compute_saxton_rawls()`](https://jjmaynard.github.io/soilSIM/reference/compute_saxton_rawls.md)
with the row’s texture/bulk-density/RFV(default 0)/OM(default 2%) values
and writes back `field_capacity`/`wilting_point` (and their `_l`/`_h`
spreads if `add_ranges`), annotating `infill_method`. Organic horizons
have no real mineral texture, so they are filled later by the organic
water-retention estimate in
[`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)
rather than here.

## Organic-horizon handling

Organic (O) horizons - thin surface litter or a thick Histosol/muck/peat
profile - keep their true `hzdept_r`/`hzdepb_r` depth and are
represented with organic-appropriate estimated properties. The pieces in
this group:

- **Classification** (`R/utils.R`):
  `classify_horizon_material(data, hzname_col = "hzname", om_col = "om_r", om_threshold = ORGANIC_MATERIAL_OM_THRESHOLD)`
  (exported) returns `"organic"`, `"mineral"` or `"restrictive"` per
  row. A horizon is `"organic"` if the structural signal
  (hzname/desgnmaster is an O horizon) OR the compositional signal
  (`om_r >= 20`, `ORGANIC_MATERIAL_OM_THRESHOLD`) fires; `"restrictive"`
  (bedrock, Cr/Cd, fragipan/duripan, cemented) takes priority. Internal
  [`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
  is `classify_horizon_material(...) == "organic"`.
- **Suitability** (`R/utils.R`):
  `is_unsuitable(data, hzname_col = "hzname", strict_mode = TRUE, custom_exclusions = NULL, exclude_organic = FALSE, verbose = ...)`.
  With the default `exclude_organic = FALSE`, organic horizons are
  flagged unsuitable exactly as before (this is what the download step
  and `process_ssurgo_*()` do). With `exclude_organic = TRUE`, only
  restrictive layers (and strict-mode C-designations and
  `hzdept_r > 250`) are flagged. Every infilling function
  ([`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md),
  [`infill_water_retention_saxton_rawls_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_water_retention_saxton_rawls_integrated.md),
  [`infill_rfv_property_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_rfv_property_integrated.md),
  `process_property_group*()`) uses `exclude_organic = TRUE`.
- **Real values win.** Only `NA` cells are filled, so reported SSURGO
  values on organic horizons are never overwritten by the estimates
  below; organic texture (`sandtotal`/`claytotal`/`silttotal`) is left
  `NA` because peat/muck has no meaningful mineral fractions.
- **Estimates for missing organic values** (all inside
  [`related_property_estimation()`](https://jjmaynard.github.io/soilSIM/reference/related_property_estimation.md)
  except rfv):
  - *Bulk density* - `estimate_organic_bulk_density(om_pct)`: an
    Adams (1973) organic-matter/mineral mixing model,
    `100 / (om/ORGANIC_MATTER_PARTICLE_BD + (100-om)/MINERAL_SOIL_PARTICLE_BD)`
    (0.11 and 1.45 g/cm^3 particle densities; `om` clamped 0.1-100,
    rounded to 3 places), with `_l`/`_h` set to +/-20%
    (`ORGANIC_BD_RANGE_FRAC`) of the point estimate and `_l` floored at
    `ORGANIC_BULK_DENSITY_FLOOR` (0.05).
  - *Water retention* -
    `estimate_organic_water_retention(db, property_name)`: a
    bulk-density-driven decomposition-index proxy; `db` (clamped
    0.05-0.35 g/cm^3, or the Adams estimate if bulk density is itself
    missing) is interpolated between fibric (field capacity ~85%,
    wilting point ~45%) and sapric (~60%, ~25%) bracket values. It is a
    documented approximation pending calibrated organic-soil data, not a
    calibrated pedotransfer function.
  - *CEC* - `pmin(350, pmax(80, om * 2))` cmol(+)/kg (150 if `om_r` is
    missing; about 200 per unit organic matter at pH 7) instead of the
    mineral clay + organic-matter formula.
  - *pH* - 5.5 with an explicit wide `_l`/`_h` band of 3.5/7.5.
  - *Rock fragments* - `rfv_r = 0.5`, `rfv_l = 0`, `rfv_h = 3`
    ([`infill_rfv_property_integrated()`](https://jjmaynard.github.io/soilSIM/reference/infill_rfv_property_integrated.md)).
- **No mixing of organic and mineral material**: each horizon is
  classified once, from reported data, before anything is infilled.
  Every strategy that borrows from other horizons (and the learned
  `_l`/`_h` spreads) runs within one class. Organic rows never get
  Saxton-Rawls water retention or the mineral organic-matter estimate.
  [`apply_basic_range_limits()`](https://jjmaynard.github.io/soilSIM/reference/apply_basic_range_limits.md),
  [`detect_statistical_outliers_soil_aware()`](https://jjmaynard.github.io/soilSIM/reference/detect_statistical_outliers_soil_aware.md)
  and the range infill use relaxed limits for organic rows (bulk-density
  floor 0.05; water-retention/AWC/CEC ceilings raised to
  `ORGANIC_WTHIRDBAR_CEILING` 90, `ORGANIC_WFIFTEENBAR_CEILING` 70,
  `ORGANIC_AWC_CEILING` 0.7, `ORGANIC_CEC_CEILING` 400). Organic
  estimates keep any reported `_l`/`_h`. Where no organic row has a
  complete triplet to learn from, water retention gets 60-85 (1/3 bar)
  or 25-45 (15 bar), CEC 80-350, and bulk density and organic matter get
  `_r` +/- 20%.
- [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
  (`R/core-simulation.R`, exported) is still available for callers who
  want the mineral-surface-datum behavior explicitly; the SSURGO
  simulation path no longer calls it.

## Rock-fragment volume

1.  **Fetch**: `"rfv"` is in
    [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)’s
    default `properties` and in the property lookup, where it maps to
    `chf.fragvol_l/r/h AS rfv_l/r/h` from the LEFT-JOINed `chfrags`
    table.
2.  **Aggregate**:
    [`aggregate_rock_fragment_volume_working()`](https://jjmaynard.github.io/soilSIM/reference/aggregate_rock_fragment_volume_working.md)
    sums every `chfrags` record into one horizon total (capped at 95); a
    horizon with zero `chfrags` rows becomes `0/0/0` (a genuine 0%), not
    `NA`.
3.  **Impute**:
    [`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
    passes an exact-zero triplet through unmodified and only floors a
    genuinely near-zero, non-zero `rfv_r` (`<= 0.01`); organic rows get
    the near-zero organic fill. Missing values (horizons whose fragment
    data was never queried) get a texture-informed default (0.5% or 2%).

## Utility Functions (adapter-ssurgo-infill.R)

- **[`clean_property_data()`](https://jjmaynard.github.io/soilSIM/reference/clean_property_data.md)** -
  see entry 12.
  [`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md)
  calls it with the default `outlier_policy = "soil_aware"`; so does
  [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md).
- **`default_property_config(property_name)`** (exported; backed by the
  internal `.default_property_config_raw()`) - returns a built-in config
  of class `soilSIM_property_config` (`type`, `units`, `typical_range`,
  `fallback_range`, and property-specific flags like
  `clay_dependent`/`horizon_effects`/`related_properties`) for texture,
  bulk density, water retention, RFV, CEC, pH, and organic-matter/carbon
  properties, or a generic fallback (which covers `caco3`, `ec`,
  `gypsum`, `sar`).
- **`create_custom_property_config(property_name, property_type = "generic", units = "unknown", typical_range = NULL, fallback_range = 5, related_properties = NULL, special_options = NULL)`** -
  builds a custom property config with input validation.
- **`validate_property_config(config, property_name)`** - checks a
  config has `type`/`units`/`fallback_range` and well-formed
  `typical_range`; stops with an error otherwise.
- **`rfv_range_category(rfv_value)`** - categorizes an RFV percentage
  into `"none"`/`"low"`/`"moderate"`/`"high"`/`"very_high"`/`"extreme"`.
- **`apply_property_constraints(values, property_config)`** - clamps
  values to `typical_range` and type-specific bounds (e.g. `[0,100]`
  texture, `[0,14]` pH, `[0.01,95]` rock fragments).
- **[`create_validation_config()`](https://jjmaynard.github.io/soilSIM/reference/create_validation_config.md)
  /
  [`add_range_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_range_rule.md)
  /
  [`add_relationship_rule()`](https://jjmaynard.github.io/soilSIM/reference/add_relationship_rule.md)
  /
  [`apply_validation_rules()`](https://jjmaynard.github.io/soilSIM/reference/apply_validation_rules.md)** -
  a small pluggable rule-configuration system for range/relationship
  checks; relationship rules are recorded but **not** enforced by
  [`apply_validation_rules()`](https://jjmaynard.github.io/soilSIM/reference/apply_validation_rules.md),
  which enforces only range rules for the named property.
- **`summarize_unsuitable_horizons(df, hzname_col = "hzname")`** -
  reporting companion to
  [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md);
  returns count and unique horizon names of excluded horizons, logging
  via
  [`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md).
- **`infill_property_range_values(df, property_name, property_config)`** -
  fills missing `_l`/`_h` (where `_r` is present and the horizon
  suitable) from learned
  ([`learn_property_ranges()`](https://jjmaynard.github.io/soilSIM/reference/learn_property_ranges.md))
  and contextual
  ([`property_contextual_ranges()`](https://jjmaynard.github.io/soilSIM/reference/property_contextual_ranges.md))
  spreads via
  [`calculate_property_lower_bound()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_lower_bound.md)/[`calculate_property_upper_bound()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_upper_bound.md),
  then enforces `_l <= _r <= _h`.
- **`learn_property_ranges(df, property_name, property_config)`** -
  learns median `_r - _l` / `_h - _r` spreads from complete,
  suitable-horizon rows, broken out by horizon name (\>= 3 rows), by
  depth zone (surface 0-30, subsurface 30-100, deep 100-200 cm; \>= 3
  rows), and overall.
- **`property_contextual_ranges(df, property_name, property_config)`** -
  hardcoded pedological-knowledge spread tables per property type
  (texture, bulk density by horizon letter, water retention, RFV
  category).
- **[`calculate_property_lower_bound()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_lower_bound.md)
  /
  [`calculate_property_upper_bound()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_upper_bound.md)** -
  per-row bound calculation using a priority order: horizon-learned →
  depth-learned → overall-learned → contextual → fallback spread (the
  first available estimate is used).
- **`get_contextual_spread(row, property_name, context_ranges, property_config, bound_type)`** -
  looks up the appropriate contextual spread for
  [`calculate_property_lower_bound()`](https://jjmaynard.github.io/soilSIM/reference/calculate_property_lower_bound.md)/`_upper_bound()`
  (texture and bulk density only; otherwise the config’s
  `fallback_range`).
- **`auto_detect_soil_properties(df)`** - returns which of a fixed
  physical/chemical/water-retention property list (`sandtotal`,
  `claytotal`, `silttotal`, `dbovendry`, `rfv`, `cec7`, `ph1to1h2o`,
  `om`, `wthirdbar`, `wfifteenbar`) have a corresponding `_r` column
  present.
- **`ensure_infilling_columns(df, verbose = FALSE)`** - guarantees
  `infill_method`, `cokey` (synthesized from `compname` or row index if
  absent), and `hzname` (`"Unknown"` if absent) exist; coerces depth
  columns numeric.
- **`determine_grouping_column(df)`** - returns `"cokey"` if present,
  else `"compname"`, else `NULL`.
- **[`process_single_property()`](https://jjmaynard.github.io/soilSIM/reference/process_single_property.md)
  /
  [`apply_data_filtering()`](https://jjmaynard.github.io/soilSIM/reference/apply_data_filtering.md)
  /
  [`generate_processing_summary()`](https://jjmaynard.github.io/soilSIM/reference/generate_processing_summary.md)** -
  per-property logging wrapper, post-hoc unsuitable/incomplete-row
  filtering, and a verbose text summary, all used by
  [`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md).
- **`advanced_string_parser_vectorized(value_strings)` /
  `parse_single_string_advanced(value_string)`** - the canonical string
  parser (ranges like `"15-20"`, comparison operators `"<5"`/`">50"`, a
  qualitative-term table like `"TRACE"`/`"LOW"`/`"HIGH"`, percentages,
  and plain numerics), each parse tagged with a `type` and `confidence`
  score.
- **`vectorized_type_conversion(values)`** -
  factor/character/numeric-safe coercion to numeric, stripping
  non-numeric characters from strings.
- **`detect_statistical_outliers_soil_aware(values, df, property_name)`** -
  property-aware outlier rules: conservative absolute bounds for
  pH/texture/bulk-density (only physically-impossible values flagged;
  the bulk-density floor is 0.05 for organic-material rows, else 0.3),
  else a very-conservative (factor 5.0) IQR rule.
- **`apply_basic_range_limits(values, property_name, is_organic = NULL)`** -
  hardcoded per-property plausibility bounds (texture `[0,100]`, bulk
  density `[0.3,3.0]`, water retention `wthirdbar`
  `[0,70]`/`wfifteenbar` `[0,60]`, AWC `[0,0.5]`, CEC `[0,200]`, pH
  `[2.5,11.0]`/`[2.0,10.5]`, OM `[0,100]`/OC `[0,60]`, RFV `[0,95]`,
  `caco3`/`gypsum`/`ec`/`sar` `[0,100]`); values outside are set `NA`;
  unknown properties get a non-negative floor only. When `is_organic` is
  supplied, those rows get the relaxed bulk-density floor and
  water-retention/AWC/CEC ceilings listed under Organic-horizon
  handling.
- **`standardize_horizon_name(hzname)` /
  `calculate_horizon_similarity(hz1, hz2)`** - name normalization
  (uppercase, strip trailing digits/punctuation) and a 0-1 similarity
  score (exact match = 1.0, same leading letter = 0.8 +
  character-overlap bonus, else 0; a 0.6 score for related
  horizon-letter groups exists in the code but is not reachable because
  only the leading letter is compared).
- **`compute_saxton_rawls(sand_pct, clay_pct, silt_pct, bulk_density, rfv_pct = 0, om_pct = 2)`** -
  the Saxton-Rawls pedotransfer math itself (clamps inputs, renormalizes
  texture to 100 if off by \>5 points, computes saturated water
  content/field-capacity/wilting-point via the published regression
  equations in `.saxton_rawls_gravimetric()` - shared with the raster
  path - applies bulk-density and RFV volumetric correction, and returns
  `field_capacity`/`wilting_point` plus `_l`/`_h` (+/-15%,
  `SAXTON_RAWLS_RANGE_FRAC`) and `available_water_capacity`).
- **`estimate_organic_bulk_density(om_pct)` /
  `estimate_organic_water_retention(db, property_name)`** - the
  organic-material estimators described under Organic-horizon handling.
- **[`depth_weighted_property_infill()`](https://jjmaynard.github.io/soilSIM/reference/depth_weighted_property_infill.md)
  /
  [`within_component_property_interpolation()`](https://jjmaynard.github.io/soilSIM/reference/within_component_property_interpolation.md)** -
  Strategies 2 and 3 inside
  [`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md):
  nearest-depth (\<=20cm tolerance) inverse-distance-weighted mean, then
  [`approx()`](https://rdrr.io/r/stats/approxfun.html)-based linear
  interpolation within a component.
- **`cross_component_property_interpolation(group, property_col)`** -
  Strategy 4: fills missing suitable-horizon values using other
  components’ suitable horizons within 15cm depth tolerance (midpoint
  distance), inverse-distance weighted.
- **`related_property_estimation(group, property_name, property_config)`** -
  Strategy 5: property-type-specific pedological relationships. Texture:
  sum-to-100 (never for organic rows). Water retention: Saxton-Rawls per
  row when sand/silt/clay/bulk density are present, a clay-linear model
  only as the last resort, and the organic estimate for organic rows.
  CEC: clay + OM formula (organic rows: `om * 8`, 80-350). pH:
  horizon/OM-adjusted 6.2 baseline (organic rows: 5.5 with a 3.5-7.5
  band). Organic matter: depth/horizon/clay-adjusted (mineral rows
  only). Bulk density: Adams organic estimate for organic rows,
  texture-adjusted otherwise. Property types without a branch (rock
  fragments, generic properties such as `caco3`/`ec`/`gypsum`/`sar`)
  fall through to Strategy 6. Each filled cell is tagged
  (`related_texture_sum`, `related_saxton_rawls`,
  `related_clay_linear_lastresort`, `related_organic_ptf`,
  `related_clay_om`, `related_organic_om`, `related_horizon_om`,
  `related_organic_wide_uncertainty`, `related_depth_horizon`,
  `related_texture`, `related_organic_matter_ptf`).
- **`calculate_depth_weighted_mean(group, property_col)`** /
  **[`apply_group_fallback_mean()`](https://jjmaynard.github.io/soilSIM/reference/apply_group_fallback_mean.md)** -
  Strategy 6 (last resort): thickness-weighted (or plain) mean of
  suitable horizons in a group.
- **[`infill_property_by_horizon_name()`](https://jjmaynard.github.io/soilSIM/reference/infill_property_by_horizon_name.md)
  /
  [`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md)** -
  Strategy 1 (horizon-name similarity matching, weighted mean of matches
  with similarity \> 0.5) and its orchestration across Strategies 1-3.
- **[`process_property_group()`](https://jjmaynard.github.io/soilSIM/reference/process_property_group.md)
  /
  [`process_property_group_fallback()`](https://jjmaynard.github.io/soilSIM/reference/process_property_group_fallback.md)** -
  per-group
  ([`dplyr::group_modify()`](https://dplyr.tidyverse.org/reference/group_map.html)-invoked)
  wrappers that recompute the problematic-cell mask locally before
  delegating to
  [`infill_missing_property_data()`](https://jjmaynard.github.io/soilSIM/reference/infill_missing_property_data.md)
  /
  [`apply_group_fallback_mean()`](https://jjmaynard.github.io/soilSIM/reference/apply_group_fallback_mean.md)
  respectively.

## Internal Connections

    download_ssurgo_tabular() [adapter-ssurgo-acquire.R, MASTER]
    ├── validate_download_inputs_ssurgo()
    │   ├── validate_parameters()                   [config.R]
    │   ├── validate_wkt_geometry()                 [geometry.R]
    │   └── validate_properties_with_synonyms()     [property-names.R]
    ├── check_ssurgo_cache()                       [cache hit -> early return]
    ├── build_ssurgo_property_lookup()
    ├── process_aoi_and_get_mukeys_working()       [skips soilDB::mukey.wcs() if mukey_raster given]
    ├── execute_ssurgo_query_working()
    ├── aggregate_rock_fragment_volume_working()    [if "rfv" requested]
    ├── add_restriction_indicators_working()        [if include_restrictions]
    │   └── is_unsuitable()                         [utils.R]
    ├── fetch_ssurgo_all_components_working()
    ├── recover_missing_horizon_components()
    │   └── synthesize_component_horizons_from_siblings()
    │       └── classify_genhz()                    [core-correlations.R]
    ├── validate_data_quality()                     [utils.R]
    ├── cache_ssurgo_data()
    │   └── generate_ssurgo_cache_key()
    └── create_download_metadata()

    fetch_ssurgo_data() [adapter-ssurgo-acquire.R, convenience wrapper]
    └── download_ssurgo_tabular()

    process_ssurgo_data() [adapter-ssurgo-process.R, MAIN ENTRY]
    ├── process_ssurgo_horizons()
    │   ├── standardize_property_names()            [utils.R]
    │   ├── is_unsuitable()                         [utils.R]
    │   ├── identify_soil_property_columns_working()
    │   ├── clean_property_data(outlier_policy = "soil_aware")  [per property]
    │   │   ├── advanced_string_parser_vectorized()  [adapter-ssurgo-infill.R]
    │   │   ├── vectorized_type_conversion()         [adapter-ssurgo-infill.R]
    │   │   ├── detect_statistical_outliers_soil_aware() [adapter-ssurgo-infill.R]
    │   │   ├── detect_outliers()                    [utils.R, "aggressive_iqr" only]
    │   │   └── apply_basic_range_limits()           [adapter-ssurgo-infill.R]
    │   ├── remove_invalid_horizons_working_compatible()
    │   ├── calculate_derived_horizon_properties_working()
    │   └── calculate_property_completeness_working()
    ├── process_ssurgo_components()
    │   ├── standardize_property_names()             [utils.R]
    │   ├── remove_invalid_components_working()
    │   └── calculate_component_stats_working()
    ├── prepare_ssurgo_for_infill()
    │   ├── is_unsuitable()                          [utils.R]
    │   ├── clean_property_data(outlier_policy = "soil_aware")  [per property]
    │   └── ensure_essential_columns_working()
    ├── validate_data_quality()                      [utils.R]
    └── generate_processing_quality_report()

    compute_mukey_horizon_quantiles() [adapter-ssurgo-process.R, standalone - downstream/reporting use]

    infill_soil_property() [adapter-ssurgo-infill.R, PER-PROPERTY CORE]
    ├── infill_rfv_property_integrated()             [if property_name == "rfv"]
    │   ├── is_organic_material()                    [utils.R; organic near-zero fill]
    │   └── impute_rfv_values()
    ├── ensure_infilling_columns()
    ├── clean_property_data()
    │   ├── advanced_string_parser_vectorized() / vectorized_type_conversion()
    │   ├── detect_statistical_outliers_soil_aware()
    │   └── apply_basic_range_limits()
    ├── is_unsuitable(exclude_organic = TRUE)        [utils.R]
    ├── default_property_config()                [if property_config = NULL]
    ├── determine_grouping_column()
    ├── process_property_group()                     [Strategies 1-3, per group]
    │   └── infill_missing_property_data()
    │       ├── infill_property_by_horizon_name()       [Strategy 1]
    │       ├── depth_weighted_property_infill()      [Strategy 2]
    │       └── within_component_property_interpolation() [Strategy 3]
    ├── cross_component_property_interpolation()      [Strategy 4, whole dataset]
    ├── related_property_estimation()                 [Strategy 5, whole dataset]
    │   ├── is_organic_material()                     [utils.R]
    │   ├── estimate_organic_bulk_density()
    │   ├── estimate_organic_water_retention()
    │   └── compute_saxton_rawls()                    [mineral water retention]
    ├── process_property_group_fallback()             [Strategy 6, per group]
    │   └── apply_group_fallback_mean()
    │       └── calculate_depth_weighted_mean()
    └── infill_property_range_values()
        ├── learn_property_ranges()
        ├── property_contextual_ranges()
        ├── calculate_property_lower_bound()
        │   └── get_contextual_spread()
        └── calculate_property_upper_bound()
            └── get_contextual_spread()

    process_soil_properties_comprehensive() [adapter-ssurgo-infill.R, MULTI-PROPERTY WORKFLOW]
    ├── auto_detect_soil_properties()                [if properties = NULL]
    ├── validate_properties_with_synonyms()          [property-names.R]
    ├── ensure_infilling_columns()
    ├── process_single_property()                    [Phase 1 + Phase 3, per property]
    │   ├── infill_rfv_property_integrated()         [property == "rfv"]
    │   └── infill_soil_property()                   [all other properties]
    ├── infill_water_retention_saxton_rawls_integrated() [Phase 2]
    │   └── compute_saxton_rawls()          [per row]
    ├── apply_data_filtering()                       [if remove_unsuitable/remove_incomplete]
    └── generate_processing_summary()                [if verbose]

    infill_ssurgo_data() [adapter-ssurgo-simulate.R, internal wrapper used by simulate_ssurgo_mapunit_draws()]
    └── process_soil_properties_comprehensive()      [15 standard properties present in df]

## Dependencies

**From elsewhere in soilSIM**:
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md),
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md),
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)
(`R/logging.R`);
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
(`R/config.R`);
[`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md)
(`R/io.R`);
[`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md)
and its granular validators (`R/geometry.R`);
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
(`R/property-names.R`);
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
[`validate_numeric_ranges()`](https://jjmaynard.github.io/soilSIM/reference/validate_numeric_ranges.md),
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)/[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md),
[`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md),
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
(`R/utils.R`, see
[Utilities](https://jjmaynard.github.io/soilSIM/articles/architecture-utilities.md));
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
(`R/core-correlations.R`);
[`new_soilSIM_property_config()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_property_config.md)
(`R/classes.R`); the organic and Saxton-Rawls constants
(`R/constants.R`); and the `%||%` null-coalescing helper
(`R/soilSIM-package.R`).

**External packages**: `soilDB` (`mukey.wcs()` for spatial mukey lookup,
`SDA_query()` for the SDA SQL query itself); `terra` (`vect()`,
`project()`, `as.polygons()`, `ext()`, `values()`, `expanse()` for AOI
geometry handling); `dplyr` (`mutate`, `filter`, `group_by`/`summarise`,
`case_when`, joins, `across`, `bind_rows` - used throughout for
data-frame transformations); `stringr` (`str_replace`/`str_replace_all`
in
[`standardize_horizon_name()`](https://jjmaynard.github.io/soilSIM/reference/standardize_horizon_name.md));
`rlang` (`sym()` for programmatic grouping); `digest` (cache key
hashing); `stats` (`quantile`, `approx`, `weighted.mean`); `soiltexture`
(optional, `Suggests`; USDA texture classification in
[`compute_mukey_horizon_quantiles()`](https://jjmaynard.github.io/soilSIM/reference/compute_mukey_horizon_quantiles.md),
guarded by [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)).

**Downstream consumers**: The cleaned/infilled horizon+component data
frames (with `_l/_r/_h` triplet columns) produced by this group feed the
**[Statistics &
Diagnostics](https://jjmaynard.github.io/soilSIM/articles/architecture-statistics-diagnostics.md)**
module (descriptive statistics, correlation analysis over the property
triplets), the **[Monte Carlo
Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-monte-carlo-simulation.md)**
core (percentile-triplet distribution fitting and correlated sampling
consume the triplet columns this group fills), and, through
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
the [Multi-Source Raster Fusion
Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md).
[`compute_mukey_horizon_quantiles()`](https://jjmaynard.github.io/soilSIM/reference/compute_mukey_horizon_quantiles.md)
runs in the opposite direction - it consumes *already-simulated* horizon
data (post Monte Carlo) to produce per-mukey/depth summary statistics,
so it is better understood as a reporting utility co-located here rather
than a pure acquisition/processing step.

## Data Flow In/Out

**Inputs required from the caller**:

- An **AOI** as a WKT string in `EPSG:4326` (geographic WGS84)
  coordinates, valid per
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md)
  (bounded to `[-180,180] x [-90,90]`, default area warning above 100
  deg^2, warnings above 1000 vertices / 100 parts).
- A **property name list** drawn from the SSURGO base names in
  [`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md):
  `sandtotal`, `claytotal`, `silttotal`, `dbovendry`, `ph1to1h2o`,
  `cec7`, `om`, `wthirdbar`, `wfifteenbar`, `caco3`, `ec`, `ecec`,
  `gypsum`, `sar` and `rfv` (the default set is all 15). Validation also
  accepts synonyms such as `clay`, but the SQL query only requests names
  that are rows of the lookup.
- Optionally, a `cache_dir` for download caching, and a `max_depth` (cm)
  governing how deep into the profile processing/infilling extends
  (default 250 cm throughout).

**Outputs produced**:

- [`download_ssurgo_tabular()`](https://jjmaynard.github.io/soilSIM/reference/download_ssurgo_tabular.md)
  → raw `ssurgo_data` (one row per horizon per component, `_l/_r/_h`
  columns per requested property, restriction/unsuitable-horizon flags
  if requested, synthesized rows for recovered components) + spatial
  `mu` + metadata + component-recovery reports.
- [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md)
  → `processed_data` (the infill-ready combined data frame - cleaned,
  standardized column names, essential columns guaranteed,
  depth-filtered, sorted by `cokey`/depth), plus separate
  `horizon_data`/`component_data` views and a quality report.
- [`infill_soil_property()`](https://jjmaynard.github.io/soilSIM/reference/infill_soil_property.md)
  /
  [`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)
  → the same data frame shape with `NA`s filled in suitable, in-depth
  `_r` cells for the processed properties (to the extent recoverable),
  `_l`/`_h` ranges satisfying `_l <= _r <= _h`, an `unsuitable_horizon`
  logical flag (organic horizons not flagged), and an `infill_method`
  audit-trail string per row documenting which strategy filled each
  cell.

A caller wiring this group into a larger pipeline should expect to
supply only the WKT + property list, and should treat
`unsuitable_horizon == TRUE` rows as excluded from simulation inputs by
convention: restrictive layers are never used as infilling *sources*,
and callers may filter them out entirely via `remove_unsuitable = TRUE`
in
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md).
Organic horizons are not flagged after infilling and are simulated as
real material.

## Behavioral Notes and Limitations

- **Property matching is exact in the SQL query.**
  [`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
  accepts synonyms but does not translate them;
  [`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)
  requests only names present in the lookup. Names without a lookup row
  are silently omitted.
- **AOI is a bounding box.**
  [`process_aoi_and_get_mukeys_working()`](https://jjmaynard.github.io/soilSIM/reference/process_aoi_and_get_mukeys_working.md)
  replaces the polygon with its EPSG:5070 bounding box before the mukey
  lookup.
- **Cache**: `.rds` files keyed by AOI WKT + sorted properties +
  restrictions flag, 30-day expiry, independent of `mukey_raster`; a
  cache hit returns empty component-recovery data frames.
- **Depth**: `max_depth` gates which rows are infilled
  (`hzdepb_r <= max_depth`); deeper rows can still act as sources.
  [`remove_invalid_horizons_working_compatible()`](https://jjmaynard.github.io/soilSIM/reference/remove_invalid_horizons_working_compatible.md)
  drops rather than truncates horizons that extend past `max_depth`. In
  [`process_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/process_ssurgo_data.md),
  `max_depth` applies to `horizon_data`; `processed_data` is filtered at
  250 cm.
- **Strict-mode
  [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md)**
  also flags `^C$`/`^C[0-9]`/`BC`/`CB`/`2C`/`3C`/`4C` designations and
  horizons with `hzdept_r > 250`; these are neither infilled nor used as
  sources.
- **Reported values are kept**, with one exception:
  [`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
  runs on every suitable in-depth row, so reported `rfv_l`/`rfv_h` are
  replaced by the +/-30% spread around `rfv_r`.
- **Approximations**: the organic water-retention, CEC and pH estimates
  are documented approximations pending real organic-horizon lab data;
  the clay-linear water-retention model is only a last resort; the
  Saxton-Rawls `_l`/`_h` band is a nominal +/-15%.
- **RFV edge case**: a horizon’s total is capped at 95, and
  [`impute_rfv_values()`](https://jjmaynard.github.io/soilSIM/reference/impute_rfv_values.md)
  later replaces `rfv_l`/`rfv_h` with `rfv_r` +/- 30%.

## Usage Example

``` r

library(soilSIM)

# 1. Download raw SSURGO tabular data for an AOI.
#    download_ssurgo_tabular() is internal, so it is reached with `:::`.
dl <- soilSIM:::download_ssurgo_tabular(
  aoi_wkt = "POLYGON((-120.5 46.5, -120.4 46.5, -120.4 46.6, -120.5 46.6, -120.5 46.5))",
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry", "om", "wthirdbar", "wfifteenbar", "rfv"),
  include_restrictions = TRUE,
  cache_dir = "cache/ssurgo",
  verbose = TRUE
)
dl$components_recovered   # components synthesized from AOI siblings (if any)

# 2. Clean and standardize into an infill-ready data set
proc <- process_ssurgo_data(
  raw_data = dl$ssurgo_data,
  max_depth = 200,
  verbose = TRUE
)

# 3. Infill missing values property by property (or all at once)
infilled <- process_soil_properties_comprehensive(
  df = proc$processed_data,
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry", "om", "rfv",
                 "wthirdbar", "wfifteenbar"),
  max_depth = 200,
  remove_unsuitable = FALSE,
  verbose = TRUE
)

# `infilled` now has sandtotal_r/_l/_h, claytotal_r/_l/_h, ... triplets filled wherever a value
# could be recovered, ready for Statistics & Diagnostics and the Monte Carlo simulation core.
```
