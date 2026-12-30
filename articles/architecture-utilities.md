# Utilities

## Overview

The shared support layer sits underneath every other functional group in
`soilSIM`. It is spread over these files:

| File | What it holds | Documented here |
|----|----|----|
| `R/utils.R` | horizon-material classification (organic / restrictive), data-quality validation, data-transformation and statistical helpers, small file/backup/metadata helpers | yes |
| `R/logging.R` | [`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md), [`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md), [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md), [`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md), [`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md) | yes |
| `R/config.R` | [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md), [`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md), [`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md), [`export_workflow_metadata()`](https://jjmaynard.github.io/soilSIM/reference/export_workflow_metadata.md) | yes |
| `R/io.R` | [`read_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/read_soil_data.md), [`write_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/write_soil_data.md), [`backup_data()`](https://jjmaynard.github.io/soilSIM/reference/backup_data.md), [`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md) | yes |
| `R/parallel.R` | [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md), the single `future`/`future.apply` dispatcher | yes |
| `R/constants.R` | package-wide numeric constants (incl. the organic-horizon constants) | yes |
| `R/classes.R` | S3 result classes: constructors and `print`/`summary`/`plot`/`predict`/`as.data.frame` methods | yes |
| `R/soilSIM-package.R` | package documentation, `@importFrom` block, `%||%`, `.onLoad()`, [`globalVariables()`](https://rdrr.io/r/utils/globalVariables.html) | yes |
| `R/sysdata.rda` | two bundled KSSL correlation-matrix objects (see [Bundled data](#bundled-data-rsysdatarda)) | yes |
| `R/geometry.R` | WKT / geometry validation used before an AOI-based SSURGO query | yes |
| `R/property-names.R` | property-name and synonym validation | yes |
| `R/cache.R` | disk cache for raster fusion | see [Multi-Source Raster Fusion Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md) |

The layer is a **leaf** dependency in the sense that nothing here
depends on the simulation, fitting or fusion code. Two narrow reaches
into the SSURGO adapter exist: `predefined_properties("ssurgo")` (in
`property-names.R`) calls
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)
from `R/adapter-ssurgo-acquire.R` inside a
[`tryCatch()`](https://rdrr.io/r/base/conditions.html), and the SSURGO
property-synonym table
[`.ssurgo_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/dot-ssurgo_property_synonyms.md)
(in `utils.R`) is SSURGO vocabulary shared with `property-names.R`.

**What is exported.** Only a handful of functions in these files are
exported:
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md)
(all `@family utilities`), the six `new_soilSIM_*()` constructors, and
the S3 methods in `classes.R` (registered through `S3method()`;
[`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md)
also has its own help page). Everything else in this document (logging,
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md),
[`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md),
file I/O,
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md),
the statistical helpers, constants) is documented with
`@keywords internal` or is undocumented; call it as `soilSIM:::name()`.
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md)
(also `@family utilities`, exported) lives in `R/core-simulation.R` and
is documented in [Profile, Component & Depth
Simulation](https://jjmaynard.github.io/soilSIM/articles/architecture-profile-component-depth-simulation.md).

## Core Functions

### Horizon-material classification

#### `is_unsuitable(data, hzname_col = "hzname", strict_mode = TRUE, custom_exclusions = NULL, exclude_organic = FALSE, verbose = getOption("ssurgo.verbose", FALSE))` (exported)

**Purpose**: Flags horizons that should be excluded from property
modeling and imputation. It is the one centralized flag used by SSURGO
acquisition, processing and infilling and by the GP and Monte Carlo
engines.

**Parameters**: - `data` - horizon data frame. - `hzname_col` - column
with horizon designations (default `"hzname"`). If absent, the function
logs a WARN and returns all `FALSE`. - `strict_mode` - also apply the
depth and transitional-horizon rules (default `TRUE`). -
`custom_exclusions` - extra regular expressions, matched
case-sensitively against the horizon name as given. -
`exclude_organic` - when `FALSE` (default) organic (O) horizons are
flagged like restrictive layers; when `TRUE` they are NOT flagged
(restrictive layers still are). The SSURGO infill pipeline always passes
`TRUE`, so organic horizons are kept and given organic-appropriate
estimates. - `verbose` - raise the log level to `INFO` for this call
(see [Logging](#logging--error-handling)).

**Returns**: logical vector, one element per row; `TRUE` = unsuitable.

**Algorithm**: OR-combination of: 1.
`restrictive <- .is_restrictive_horizon_vec(data, hzname_col)` and
`organic <- .is_organic_designated_vec(data, hzname_col)`; result starts
as `restrictive | (organic & !exclude_organic)`. 2. If all of
`is_potentially_restrictive`, `missing_required_properties`, `hzdept_r`
and `restriction_top` exist: horizons with `hzdept_r >= restriction_top`
that are potentially restrictive and missing required properties. 3. If
an `organic_horizon` column exists and `exclude_organic = FALSE`: its
`TRUE` rows. 4. `strict_mode`: `hzdept_r > 250`, plus the case-sensitive
regexes `^C$`, `^C[0-9]`, `BC`, `CB`, `2C`, `3C`, `4C` on the name as
given (a lower-case `"bc"` does not match). 5. `custom_exclusions`.

The count and percentage of flagged horizons are logged at `INFO`, and
up to ten distinct flagged names at `DEBUG`.

#### `.is_restrictive_horizon_vec(data, hzname_col = "hzname")` and `.is_organic_designated_vec(data, hzname_col = "hzname")` (internal)

Vectorized structural tests on `hzname` (upper-cased and trimmed, `NA`
treated as `""`) and, when present, `desgnmaster`. Both return `FALSE`
vectors when `hzname_col` is absent. - Restrictive:
`desgnmaster == "R"`, or a bedrock name (`(^|[0-9]+)R$`), or
`(^|[0-9]+)(Cr|Cd)` or a fragipan `x` suffix (`[ABCE][a-z]*x`,
e.g. `Bx`, `Btx`, `Cx`) in the original case, or one of the whole words
`fragipan`, `duripan`, `petrocalcic`, `petrogypsic`, `cemented`,
`indurated` (case-insensitive), or a name longer than one character
ending in a lower-case `m` (so `2M` is not matched). - Organic:
`desgnmaster == "O"` or the name matches `(^|[0-9]+)O` (`Oi`, `Oa`,
`2Oe`, `Om`; not `BO`).

#### `classify_horizon_material(data, hzname_col = "hzname", om_col = "om_r", om_threshold = ORGANIC_MATERIAL_OM_THRESHOLD)` (exported)

**Purpose**: The canonical, package-wide “is this organic material”
signal. Returns a character vector (`"organic"`, `"mineral"` or
`"restrictive"`) of length `nrow(data)`.

**Rule**: a horizon is `"organic"` if EITHER the structural signal
([`.is_organic_designated_vec()`](https://jjmaynard.github.io/soilSIM/reference/dot-is_organic_designated_vec.md))
OR the compositional signal (`om_col` present, non-`NA`,
`>= om_threshold`, default 20 % organic matter) fires; the rule is
deliberately inclusive because the two disagree at the edges (an O-named
horizon that still reports real texture; a mineral-named horizon that is
organic by content). `"restrictive"` overrides `"organic"`; everything
else is `"mineral"`. It is pure: no logging, no options.

`is_organic_material(data, hzname_col, om_col, om_threshold)` (internal)
is `classify_horizon_material(...) == "organic"`; it is called by the
SSURGO infill adapter (`R/adapter-ssurgo-infill.R`, eight sites)
wherever a logical organic mask is needed.

### Validation & QC

#### `build_depth_window_name(window)` (internal)

Names a `c(top, bottom)` depth window `"<top>-<bottom>"`, as fusion
results are keyed. Used by the fusion sources and
[`execute_fusion_run()`](https://jjmaynard.github.io/soilSIM/reference/execute_fusion_run.md).

#### `validate_data_quality(data, required_columns = character(0), numeric_columns = character(0), quality_thresholds = NULL, verbose = getOption("ssurgo.verbose", FALSE))` (exported)

**Purpose**: Composite data-quality assessment, rolled into a score and
a grade.

**Parameters**: - `required_columns` - columns that must exist; a
missing one sets `consistency_summary$required_columns_present = FALSE`
and the consistency score to 0.5. - `numeric_columns` - columns expected
to be numeric; drives the numeric-completeness and outlier summaries
(columns not in `data` are ignored). - `quality_thresholds` - optional
list of FRACTIONS (not percent): `max_missing_percentage` (default 0.2;
columns above it are flagged), `min_completeness` (default 0.8; the
cut-off for `validation_passed`), `max_outlier_percentage` (0.05) and
`min_numeric_columns` (1). Omitted entries are back-filled with these
defaults via `%||%`. The last two are accepted but not read.

**Returns**: a plain (unclassed) list: `overall_quality` (`score`,
`grade`, `validation_passed`, `component_scores` with `missing_data`,
`numeric_data`, `consistency`), `column_assessments` (always empty),
`missing_data_summary` (`total_columns`, `high_missing_columns`,
`avg_missing_percentage`, `max_missing_percentage`, `column_details`
data frame), `numeric_data_summary`, `outlier_summary`
(`total_outliers`, `outlier_columns`), `consistency_summary`
(`required_columns_present`, `duplicate_rows`, `consistency_score`,
optionally `missing_required_columns`).

**Algorithm**: each step runs in its own
[`tryCatch()`](https://rdrr.io/r/base/conditions.html). 1. Per-column
`mean(is.na(col))` (a zero-length column counts as 100 % missing). 2. If
`numeric_columns` is given: per existing column the total, finite,
missing and infinite counts and `completeness = finite / total`;
`avg_completeness` is their mean. 3. An inline 1.5 x IQR outlier count
over the numeric columns (needs more than 4 finite values per column).
It does not call
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
and does not enter the score. 4. Required-column check and
`sum(duplicated(data))`. 5.
`score = 0.4 * (1 - avg_missing_percentage) + 0.4 * numeric_score + 0.2 * consistency_score`,
where `numeric_score` is `avg_completeness` or 0.8 when no numeric
columns were requested. Grade: `>= 0.9` Excellent, `>= 0.8` Good,
`>= 0.7` Acceptable, `>= 0.6` Needs Improvement, else Poor.
`validation_passed = score >= (quality_thresholds$min_completeness %||% 0.8)`.

**Callers**: `adapter-ssurgo-acquire.R` (2), `adapter-ssurgo-process.R`,
`core-gp.R` (2), `core-montecarlo.R`, `statistics.R`, `diagnostics.R`
(4), `diagnostics-checks.R`, and
[`read_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/read_soil_data.md).

The statistics engine’s
[`get_default_quality_thresholds()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_thresholds.md)
(internal) uses different units: PERCENT (`max_missing_percentage = 20`,
`outlier_threshold = 3`, `min_sample_size = 10`,
`correlation_threshold = 0.95`).

#### `check_required_columns(data, column_specifications, strict_mode = TRUE)` (internal)

Checks that each name in `column_specifications` exists in `data` and,
when `strict_mode` and a `$type` are given, that `class(data[[col]])[1]`
equals it. Returns `missing_columns`, `type_mismatches`
(`"col (expected: X, actual: Y)"`) and `validation_passed`. No logging;
no callers in the package.

#### `validate_numeric_ranges(data, property_ranges, action = "warn")` (internal)

`property_ranges` is a named list of `list(min =, max =)`. `action` is
`"warn"` (log and continue), `"error"` (stop at the first violating
property; later properties are not checked) or `"clip"` (clamp violating
rows in `corrected_data`). Only numeric columns present in both `data`
and `property_ranges` are checked. Returns `range_violations` (per
property: `n_violations`, `violation_indices`, `out_of_range_values`)
and `corrected_data`. Callers: `adapter-ssurgo-infill.R` (with `"warn"`)
and `diagnostics.R`.

#### `validate_parameters(parameters, parameter_specs, strict_mode = TRUE)` (internal, `R/config.R`)

Spec-driven argument validation run ahead of expensive operations. Each
spec may hold `required`, `type` (`"character"`, `"numeric"`,
`"integer"`, `"logical"`, `"list"`; an unknown type counts as valid;
`"integer"` accepts whole-number numerics), `range` (`c(min, max)`,
numeric values only), `choices`, `min_length`, `max_length`. Absent
(`NULL`/zero-length) parameters are skipped unless `required`. Range and
`max_length` violations are errors under `strict_mode` and warnings
otherwise; type, choices, required and `min_length` violations are
always errors. Returns `valid`, `errors`, `warnings` and
`corrected_parameters` (identical to the input; nothing is modified).
Callers: `adapter-ssurgo-acquire.R` (2), `core-gp.R`,
`core-montecarlo.R` (2), `statistics.R`, `diagnostics.R`.

### WKT / geometry validation (`R/geometry.R`)

All functions here are internal except
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md).
They are used by the SSURGO downloader before an AOI-based query (see
[Data Acquisition &
Processing](https://jjmaynard.github.io/soilSIM/articles/architecture-data-acquisition-processing.md));
all need `terra` except
[`validate_wkt_string()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_string.md).

#### `validate_wkt_geometry(wkt_string, crs = "epsg:4326", validation_context = "geographic", area_limits = list(min = 0.0001, max = 100, max_action = "warn"), complexity_limits = list(max_vertices = 1000, max_parts = 100), bounds_check = list(xmin = -180, xmax = 180, ymin = -90, ymax = 90), strict_mode = TRUE, return_geometry = FALSE)` (internal)

**Purpose**: the single WKT validation entry point, called by
`adapter-ssurgo-acquire.R` (twice). It delegates to the granular
validators below.

**Algorithm**:
[`validate_wkt_string()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_string.md)
(a failure returns immediately, without `geometry_stats`) -\>
`terra::vect(wkt_string, crs = crs)` -\>
`validate_geometry_validity(geom, strict_mode)` -\> bounding box and
vertex count from
[`terra::crds()`](https://rspatial.github.io/terra/reference/crds.html)
(a hard-coded default `geometry_stats` if coordinates cannot be
extracted) -\> area from `terra::expanse(unit = "m")`, converted to
square degrees by the crude factor `1 / 111000^2` (least accurate away
from the equator) -\>
`validate_geometry_complexity(geom, complexity_limits)` (warnings only;
stored in `geometry_stats$complexity_validation`) -\> a context check
chosen by `validation_context` (`"geographic"` -\>
[`validate_geographic_context()`](https://jjmaynard.github.io/soilSIM/reference/validate_geographic_context.md),
`"projected"` -\>
[`validate_projected_context()`](https://jjmaynard.github.io/soilSIM/reference/validate_projected_context.md),
other values none) -\> an inline bounds check (warning only) -\> an
inline area check (below `min` is a warning; above `max` is a warning
when `area_limits$max_action == "warn"`, otherwise an error).

**Returns**: `list(valid, errors, warnings, geometry_stats)` where
`geometry_stats` holds `bbox` (xmin, ymin, xmax, ymax), `area_deg2`,
`area_value` (m^2), `area_units` (always `"degrees^2"`),
`geometry_type`, `n_vertices`, `complexity_validation`; plus `geometry`
when `return_geometry = TRUE`. A `terra` parse error is caught:
`valid = FALSE` with an error message and a default (fictitious)
`geometry_stats`, so callers must read `valid`/`errors`, not rely on an
exception.

#### Granular validators (internal)

- `validate_wkt_string(wkt_string)` - string-level checks with no
  parsing: `NULL`/empty/non-character is an error; a vector of length \>
  1 warns (first element used); a name outside POINT, LINESTRING,
  POLYGON, MULTIPOINT, MULTILINESTRING, MULTIPOLYGON, GEOMETRYCOLLECTION
  warns; unbalanced parentheses is an error; over 100,000 characters
  warns. Called by
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md).
- `validate_geometry_validity(geom, strict_mode = TRUE)` -
  [`terra::is.valid()`](https://rspatial.github.io/terra/reference/is.valid.html);
  an invalid geometry is an error in strict mode (a warning otherwise)
  and
  [`terra::makeValid()`](https://rspatial.github.io/terra/reference/is.valid.html)
  is tried to advise. Called by
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md).
- `validate_geometry_complexity(geom, complexity_limits)` - vertex and
  part counts,
  [`compute_complexity_score()`](https://jjmaynard.github.io/soilSIM/reference/compute_complexity_score.md),
  warnings (never errors) above `max_vertices`/`max_parts`. Called by
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md).
- `compute_complexity_score(n_vertices, n_parts, geometry_type)` -
  `(log10(vertices) + log10(parts))` times a geometry-type multiplier
  (POINT 1.0 up to GEOMETRYCOLLECTION 2.5), rounded to 2 decimals.
- `validate_geographic_context(geom, strict_mode = TRUE)` - warns if the
  geometry is not lon/lat; in strict mode longitude outside +/-180 or
  latitude outside +/-90 are errors; warns when the bounding box
  collapses to a point.
  `validate_projected_context(geom, crs, strict_mode = TRUE)` - warns if
  the geometry is lon/lat or coordinate magnitudes exceed 1e8. Both are
  called by
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md).
- `parse_wkt_geometry(wkt_string, crs)`,
  `validate_geometry_area(geom, area_limits, context = "general")`,
  `validate_coordinate_bounds(geom, bounds_check, context = "general")` -
  standalone, no callers in the package.
  [`parse_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/parse_wkt_geometry.md)
  returns the parsed geometry with per-geometry statistics (a
  bounding-box area in deg^2 for lon/lat data,
  [`terra::expanse`](https://rspatial.github.io/terra/reference/expanse.html)
  m^2 otherwise);
  [`validate_geometry_area()`](https://jjmaynard.github.io/soilSIM/reference/validate_geometry_area.md)
  applies `min`/`max` with `min_action`/`max_action == "error"`
  escalation;
  [`validate_coordinate_bounds()`](https://jjmaynard.github.io/soilSIM/reference/validate_coordinate_bounds.md)
  treats any bounds violation as an ERROR (unlike the warning-only
  inline check).

#### `default_diagnostics_config(context, crs)` (exported, `@family utilities`)

Returns a named list of default geometry-validation parameters
(`area_limits`, `complexity_limits`, `bounds_check`) selected by
`context`: `"geographic"` (area 0.0001 to 100 deg^2 with
`max_action = "warn"`, 1000 vertices / 100 parts, +/-180 and +/-90),
`"projected"` (1 m^2 to 1e12 m^2, 10000 / 1000), `"custom"` (5000 /
500), and a fallback for any other value (1000 / 100, no area or bounds
limits). The `crs` argument is not used. Despite the name it returns
geometry-validation defaults, not diagnostics settings. No callers in
the package.

### Property-name validation (`R/property-names.R`)

#### `validate_properties(properties, property_lookup = "ssurgo", strict_mode = TRUE, max_invalid_pct = 50, performance_threshold = 10)` (internal)

Exact-match validation of property names against
`available_properties(property_lookup)`. Non-character or empty input is
rejected; if the lookup yields no properties, validation is skipped with
a warning. Otherwise, in `strict_mode`, an invalid percentage above
`max_invalid_pct` fails; zero valid properties always fails; more valid
properties than `performance_threshold` only warns. Returns
`list(valid, errors, warnings, property_stats)` with `total_requested`,
`valid_properties` and `invalid_properties` (counts),
`validation_method = "direct_match"`, `invalid_property_names`. Callers:
`core-gp.R` and `diagnostics.R` (four sites), always with
`"laboratory"`, and
[`create_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/create_property_lookup.md).

#### `available_properties(property_lookup)` and `predefined_properties(source_name)` (exported)

[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md)
normalizes a lookup to a character vector: a length-1 string goes to
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
a function is called, a longer character vector is returned as is, a
data frame goes through
[`extract_properties_from_dataframe()`](https://jjmaynard.github.io/soilSIM/reference/extract_properties_from_dataframe.md)
(internal; the first present column of `property`, `Property`, `name`,
`variable`, `column`, else the first column); anything else, or an
error, gives a warning and `character(0)`.
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md)
returns `"ssurgo"` = the `Property` column of
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)
(in `R/adapter-ssurgo-acquire.R`, wrapped in
[`tryCatch()`](https://rdrr.io/r/base/conditions.html)), `"nrcs"`
(clay_pct, sand_pct, silt_pct, bulk_density, ph, organic_matter, cec,
available_water_capacity), `"laboratory"` (clay, sand, silt,
bulk_density, ph_water, ph_cacl2, organic_carbon, total_nitrogen, cec,
base_saturation) or `"basic"` (clay, sand, silt, bulk_density, ph,
organic_matter); an unknown source warns and returns `character(0)`.
Caller of
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md)
outside this file: `core-gp.R` (`"laboratory"`).

#### `validate_properties_with_synonyms(properties, property_lookup = "ssurgo", strict_mode = TRUE, max_invalid_pct = 50, performance_threshold = 10)` (internal)

Synonym-aware validator used by the SSURGO, Monte Carlo and statistics
paths. It matches each requested name against the table derived from
[`.ssurgo_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/dot-ssurgo_property_synonyms.md)
(each property keyed by its base name with base, `_r` and alias
spellings, e.g. `clay`, `clay_total`, `bulk_density`, `ph`, `fc`, `rfv`,
`fragvol`), first directly and then after stripping a trailing `_r`,
`_l` or `_h`. The `property_lookup` argument is ignored (always the
SSURGO table) and `strict_mode` is not read; an invalid percentage above
`max_invalid_pct` always fails, a smaller non-zero invalid count only
warns, and more than `performance_threshold` properties warns. It only
validates: it does not translate synonyms into the names the SSURGO
query lookup uses. Returns
`list(valid, errors, warnings, property_stats)` with `total_requested`,
`valid_properties`/`invalid_properties` (counts), `success_rate`,
`synonym_matches`, `validation_method = "enhanced_with_synonyms"`,
`valid_property_names`, `invalid_property_names`. Callers:
`adapter-ssurgo-acquire.R` (2), `adapter-ssurgo-infill.R`,
`core-montecarlo.R` (2), `statistics.R`.

#### `default_property_synonyms(property_lookup)` (exported) and `create_property_lookup(properties, synonyms = NULL, metadata = NULL)` (internal)

[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md)
returns a canonical-name -\> synonyms list: `"ssurgo"` = the seven core
entries of
[`.ssurgo_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/dot-ssurgo_property_synonyms.md),
`"nrcs"` and `"laboratory"` small hand-written lists, anything else
[`list()`](https://rdrr.io/r/base/list.html).
[`create_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/create_property_lookup.md)
builds a `property_lookup`-classed list (`properties`, `synonyms`,
`metadata`, and closures `get_properties()` and
`validate(props, strict_mode = TRUE)`, the latter dispatching to
[`validate_properties()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties.md)
or, when synonyms were supplied,
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)).
Neither has callers in the package.

### Data transformation

#### `standardize_property_names(data, property_mapping = NULL, target_standard = "ssurgo", verbose = ...)` (internal)

For each canonical name in the mapping, the FIRST source name present in
`data` is renamed to the canonical name and any further present source
names are DROPPED (logged at `DEBUG`). The default mapping is
`get_default_property_mapping(target_standard)`. Callers:
`adapter-ssurgo-process.R` (horizon and component processing,
`target_standard = "ssurgo"`) and `core-gp.R`.

#### `get_default_property_mapping(standard)` and `.ssurgo_property_synonyms()` (internal)

`get_default_property_mapping("ssurgo")` returns the first seven entries
of the synonym table (`claytotal_r`, `sandtotal_r`, `silttotal_r`,
`dbovendry_r`, `ph1to1h2o_r`, `om_r`, `cec7_r`); `"nrcs"` returns a
small hand-written list keyed by `clay_pct`, `sand_pct`, `silt_pct`,
`bulk_density`, `pH`, `organic_matter`, `cec`; any other value is an
error.
[`.ssurgo_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/dot-ssurgo_property_synonyms.md)
is the single source of truth for SSURGO property aliases: a list keyed
by the 18 canonical `_r` names (`claytotal_r`, `sandtotal_r`,
`silttotal_r`, `dbovendry_r`, `dbthirdbar_r`, `ph1to1h2o_r`, `cec7_r`,
`om_r`, `wthirdbar_r`, `wfifteenbar_r`, `awc_r`, `rfv_r`, `ksat_r`,
`ec_r`, `caco3_r`, `ecec_r`, `gypsum_r`, `sar_r`).
[`get_default_property_mapping()`](https://jjmaynard.github.io/soilSIM/reference/get_default_property_mapping.md),
`default_property_synonyms("ssurgo")` and
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
all derive from it, so they cannot drift.

#### `convert_depth_units(depths, from_unit, to_unit, round_digits = 2)` (internal)

Converts between `"cm"`, `"m"`, `"in"` and `"ft"` through a
to-centimetre factor table (1, 100, 2.54, 30.48); identity when the
units are equal; an unsupported unit is an error; `round_digits = NULL`
skips rounding. No callers.

#### `safe_coalesce(data, column_names, target_type = "numeric", default_value = NA)` (internal)

Coalesces the existing subset of `column_names` in priority order,
coercing each column to `target_type` (`"numeric"`, `"character"`,
`"logical"`). Numeric targets fill positions where the result is `NA`;
character/logical targets fill where it is `NA`, `""` or equal to
`default_value`. If no candidate column exists it logs a WARN and
returns an all-`default_value` vector. Caller: `core-gp.R`.

#### `handle_missing_values(data, strategy = "interpolate", columns = NULL, group_by = NULL, verbose = ...)` (internal)

Applies
[`handle_missing_values_vector()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values_vector.md)
to each selected column (default: all numeric columns) that contains
`NA`s, per group via `dplyr` when `group_by` names exist in `data`, else
globally. Strategies: `"interpolate"` (linear, `approx(rule = 2)`;
unchanged if all `NA`), `"mean"`, `"median"`, `"forward_fill"`,
`"remove"`. `"remove"` shortens the vector, so it cannot be assigned
back to a data-frame column with `NA`s and should not be used through
this function. Caller: `statistics.R` (default strategy, grouped by
`genhz`).

### Statistical helpers (all internal)

#### `safe_correlation(x, y = NULL, method = "pearson", handle_constant = "warn", verbose = ...)`

Matrix mode (`y = NULL`, `x` a data frame or matrix): drops non-numeric
columns, removes (`"remove"`) or warns about (`"warn"`)
constant/all-`NA` columns, returns a 1 x 1 matrix of 1 if fewer than two
columns remain, computes `cor(use = "pairwise.complete.obs")`, retries a
Pearson result containing `NA`s as Spearman, and returns an identity
matrix if the computation fails. Pair mode: requires equal lengths, uses
complete cases, returns `NA` for fewer than three, and returns 0
(`"zero"`, `"warn"`) or `NA` for a constant variable. Callers:
`statistics.R` (5), `diagnostics.R` (3), `diagnostics-checks.R`.

#### `compute_confidence_intervals(data, statistic = "mean", confidence_level = 0.95, method = "normal", n_bootstrap = 1000)`

Drops `NA`s (logging how many were removed, counted before removal); an
empty vector returns `NA` bounds. `"bootstrap"` draws `n_bootstrap`
resamples with the ambient RNG and takes the percentile bounds of the
requested `statistic`. `"normal"` and `"t"` use
`mean +/- (z or t) * sd / sqrt(n)`; the `estimate` is always the mean
there (`"median"` and `"proportion"` are only honoured for
`"bootstrap"`; `"proportion"` is the mean). Returns `lower`, `upper`,
`estimate`, `confidence_level`, `method`. Caller: `statistics.R` (`"t"`,
0.95).

#### `detect_outliers(data, method = "iqr", threshold = NULL, return_indices = FALSE)`

Default thresholds are 1.5 (`"iqr"`), 3 (`"zscore"`), 3.5
(`"modified_zscore"`). Dispatches to `detect_outliers_iqr()`,
`detect_outliers_zscore()` or `detect_outliers_modified_zscore()`
(`0.6745 * (x - median) / MAD`) and returns a logical vector or
[`which()`](https://rdrr.io/r/base/which.html) indices. Callers:
`adapter-ssurgo-infill.R`, `core-montecarlo.R` (2), `statistics.R` (2),
`diagnostics.R`, `diagnostics-checks.R` (2).

#### `normalize_values(x, method = "minmax", center = TRUE, scale = TRUE)`

`"minmax"` (a constant vector maps to 0.5), `"zscore"`
([`scale()`](https://rspatial.github.io/terra/reference/scale.html)),
`"robust"` (median/MAD), `"quantile"` (rank-based
`(rank - 1) / (n - 1)`); an all-`NA` input is returned unchanged; an
unknown method is an error. No callers.

#### Unused helpers

`assess_missing_data()`, `validate_numeric_data()`, `assess_outliers()`,
`perform_consistency_checks()` and `calculate_overall_quality_score()`
in `utils.R` are not called anywhere;
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
implements these checks inline.

### Configuration

#### `default_config(config_type = "full")` (exported)

Returns the package-wide baseline configuration. `"full"` (default) has
the sections `workflow`, `data_processing` (`max_depth = 250` from
`DEFAULT_MAX_DEPTH_CM`, `exclude_unsuitable_horizons = TRUE`,
`depth_units = "cm"`, `missing_value_strategy = "interpolate"`),
`monte_carlo` (`n_simulations = 100`,
`distribution_type = "triangular"`, `confidence_level = 0.95`,
`random_seed = 12345`), `correlation` (`method = "pearson"`,
`minimum_samples = 30`, `handle_missing = "pairwise.complete.obs"`),
`gp_models` (`grouping_strategy = "auto"`, `min_profiles_per_group = 3`,
`min_observations_per_group = 15`, `optimize_hyperparameters = TRUE`),
`validation` (`run_validation = TRUE`, `quality_threshold = 0.7`,
`generate_plots = TRUE`, `max_outlier_percentage = 5`) and `logging`
(`log_level = "INFO"`, `log_file = NULL`, `include_timestamp = TRUE`).
`"minimal"` returns only `data_processing`, `monte_carlo$n_simulations`
and `validation$run_validation`. `"validation"` returns the contents of
the `validation` section, not wrapped in a list. **Any other string
returns the full configuration**: `diagnostics.R` passes
`"monte_carlo"`, `"correlation"`, `"gp_models"` and `"soil_science"` and
receives the full list. Callers: `io.R`, `adapter-ssurgo-acquire.R` (2),
`core-gp.R`, `core-montecarlo.R`, `statistics.R`, `diagnostics.R`.

#### `merge_configurations(default_config, user_config, deep_merge = TRUE)` (internal)

Returns `default_config` when `user_config` is `NULL`. With
`deep_merge = FALSE` each top-level user entry replaces the default
entry. With `deep_merge = TRUE` nested lists present on both sides are
merged recursively; any other user value replaces the default whole.
Callers: `io.R`, `adapter-ssurgo-process.R`, `core-montecarlo.R` (2),
`statistics.R` (2).

#### `load_configuration(config_path, config_type = "auto", validate_config = TRUE, verbose = ...)` (internal, `R/io.R`)

A missing file logs a WARN and returns
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md).
`config_type = "auto"` maps the extension `json` or `r` (anything else:
json). JSON is read with `jsonlite::fromJSON(simplifyVector = FALSE)`;
an R file is evaluated with `source(config_path)$value` (its last
top-level value is the configuration). The result is deep-merged over
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md)
and, if `validate_config`, checked by
[`validate_configuration()`](https://jjmaynard.github.io/soilSIM/reference/validate_configuration.md)
(internal; requires the sections `data_processing` and `validation`, a
positive `max_depth`, a known `missing_value_strategy`,
`n_simulations >= 1`, `confidence_level` in (0, 1), a known
`log_level`); problems are logged as WARN and never block the load.
Caller: `adapter-ssurgo-acquire.R` (the validation-workflow config
file).

#### `export_workflow_metadata(workflow_results, output_path, include_data_summary = TRUE, verbose = ...)` (internal)

Writes a JSON snapshot with `workflow_info` (timestamp, R version,
platform, versions of dplyr/tidyr/terra/soilDB/readr/jsonlite),
`execution_summary`, `configuration`, `quality_assessment` and
optionally `data_summary`. The sections come from internal `extract_*()`
helpers that look for `processing_metadata`, `validation_results`,
`quality_report` and `processed_data` in `workflow_results` and fall
back to `"Not available"`. Returns `TRUE` or `FALSE` (an error is
logged, not raised). No callers.

### Logging & error handling

The logging state is the process-global option
`soil_workflow_log_config`: a list with `log_file`, `log_level`,
`include_timestamp`, `max_log_size`, `start_time`.

#### `log_message(level, message, category = NULL, details = NULL)` (internal)

The package’s single logging call (used in every file). Levels are
ordered `DEBUG < INFO < WARN < ERROR`; messages below the configured
level, or with an unrecognized level, are dropped. When the option is
unset the fallback is
`list(log_file = NULL, log_level = "WARN", include_timestamp = TRUE)`,
so the package is **quiet by default**; `INFO`/`DEBUG` narration is
opt-in through a function’s `verbose` argument or an explicit
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md).
The line is `[timestamp] [LEVEL] message [category] - details`;
`WARN`/`ERROR` go to
[`stderr()`](https://rdrr.io/r/base/showConnections.html), the others to
standard output. With a log file configured, the file is rotated
(`rotate_log_file()` renames it with a timestamp) when it exceeds
`max_log_size` MB, then the line is appended.

#### `set_verbose_logging(verbose, raised_level = "INFO")` (internal)

The per-call verbosity idiom. 73 function signatures take
`verbose = getOption("ssurgo.verbose", FALSE)` (so
`options(ssurgo.verbose = TRUE)` switches them all on) and begin with:

``` r

.old_log_cfg <- set_verbose_logging(verbose)
on.exit(options(soil_workflow_log_config = .old_log_cfg), add = TRUE)
```

When `verbose` is `TRUE` the option’s `log_level` is set to
`raised_level` (default `"INFO"`) for the rest of the call, so
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md)
calls anywhere below (including helpers with no `verbose` parameter)
become visible; when `FALSE` nothing changes. Nested calls compose (an
outer `TRUE` stays in effect through an inner `FALSE`). The function
returns (invisibly) the previous configuration, or the ambient default
when the option was unset, which
[`on.exit()`](https://rdrr.io/r/base/on.exit.html) restores. `DEBUG`
lines need `setup_logging(log_level = "DEBUG")`.

#### `setup_logging(log_file = NULL, log_level = "INFO", include_timestamp = TRUE, max_log_size = 10)` (internal)

Creates the log directory (if `log_file` is given), stores the
configuration in `options(soil_workflow_log_config = ...)` (persistent
until overwritten; not restored automatically), logs its own
initialization and returns the configuration list (visibly). Callers:
`core-montecarlo.R` (with `"INFO"`, only if the option is unset) and
`adapter-ssurgo-acquire.R` (with `"DEBUG"`).

#### `handle_workflow_error(error, context = "Unknown", recovery_action = "stop", max_retries = 3)` (internal)

Logs `"Error in <context> : <message>"` at `ERROR` (plus the deparsed
call at `DEBUG`), then acts on `recovery_action`: `"stop"` re-raises
with `stop(msg, call. = FALSE)` (the original condition class is lost);
`"warn"` raises a [`warning()`](https://rdrr.io/r/base/warning.html) AND
returns `list(status = "warning", message)`; `"continue"` returns
`list(status = "error_ignored", message)`; `"retry"` returns
`list(status = "retry", message, max_retries)` (it reports a retry
request and never loops); any other value logs and stops like `"stop"`.
Used as the error handler throughout `core-gp.R`, `core-montecarlo.R`,
`diagnostics.R`, `diagnostics-checks.R`, `statistics.R`,
`adapter-ssurgo-acquire.R`, `core-simulation.R` and `parallel.R`.

#### `track_progress(current, total, message = "Processing", update_frequency = 10, verbose = ...)` (internal)

Emits an `INFO` line `"<message>: i/n (pct%) - X min|sec remaining"`
only when `current` is a multiple of `update_frequency` or equals
`total`. The estimate uses the option `progress_start_time`, which is
set (to [`Sys.time()`](https://rdrr.io/r/base/Sys.time.html)) when a
call with `current == 1` passes that throttle; if it was never set,
elapsed time is zero and the estimate is meaningless. Because `INFO` is
below the ambient `WARN`, it is silent unless
`verbose`/[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)
raise the level. Callers: `core-gp.R`, `core-montecarlo.R` (2),
`diagnostics.R` (4), `diagnostics-checks.R` (5).

### Parallel dispatch

#### `run_parallel_lapply(X, FUN, ..., n_cores = NULL, future_seed = FALSE, op_name = "Parallel operation", sequential_fallback = NULL, catch_errors = TRUE)` (internal, `R/parallel.R`)

The single parallel dispatcher, on `future`/`future.apply`. `n_cores`
defaults to `max(1, parallel::detectCores() - 1)` and is clamped to
`length(X)`; a resolved value `<= 1` is a plain `lapply(X, FUN, ...)`.
Otherwise it logs, snapshots the caller’s
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
sets `future::plan(future::multisession, workers = n_cores)` and
restores the caller’s plan with
[`on.exit()`](https://rdrr.io/r/base/on.exit.html). `FUN` is wrapped so
every worker re-sets
`options(soil_workflow_log_config = <the caller's config>)`. Dispatch is
`future.apply::future_lapply(X, wrapped_FUN, ..., future.seed = future_seed)`.
With `catch_errors = TRUE` an error is passed to
`handle_workflow_error(e, op_name, "warn")` and then
`sequential_fallback()` (or `lapply(X, FUN, ...)`) supplies the result;
with `catch_errors = FALSE` the error propagates. Returns a list in the
order of `X`. Set `future_seed = TRUE` (or an integer seed) for any
`FUN` that uses the RNG, including
[`GPfit::GP_fit()`](https://rdrr.io/pkg/GPfit/man/GP_fit.html). Workers
need `soilSIM` installed and attached (not merely `load_all()`ed).

Callers:
[`maybe_adjust_soil_data_depth_trend()`](https://jjmaynard.github.io/soilSIM/reference/maybe_adjust_soil_data_depth_trend.md)
(`adapter-ssurgo-simulate.R`; `future_seed = TRUE`, or the integer
`seed`),
[`simulate_profile_depths()`](https://jjmaynard.github.io/soilSIM/reference/simulate_profile_depths.md)
for a `SoilProfileCollection` (`core-simulation.R`;
`catch_errors = FALSE`), `process_cokeys_parallel()` (`core-gp.R`) and
[`run_parallel_simulation()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_simulation.md)
(`core-montecarlo.R`).

### File I/O (all internal; no callers inside the package)

#### `read_soil_data(file_path, file_type = "auto", validate_on_load = TRUE, sheet_name = NULL, verbose = ...)`

Errors if the file is missing. `"auto"` maps the extensions csv,
xlsx/xls, rds and txt (tab-separated) and treats anything else as csv.
Readers: `read_csv_robust()`
([`readr::read_csv()`](https://readr.tidyverse.org/reference/read_delim.html),
base [`read.csv()`](https://rdrr.io/r/utils/read.table.html) on error),
`read_excel_robust()` (needs `readxl`),
[`readRDS()`](https://rspatial.github.io/terra/reference/serialize.html),
`read_tsv_robust()`. With `validate_on_load`,
`validate_data_quality(data)` runs and a WARN is logged when the score
is below 0.7; the data is returned regardless.

#### `write_soil_data(data, file_path, file_type = "csv", include_metadata = TRUE, create_backup = TRUE, verbose = ...)`

If `create_backup` and the target exists, copies it to
`create_backup_filename(file_path)`; creates the directory; writes with
[`readr::write_csv()`](https://readr.tidyverse.org/reference/write_delim.html),
`write_excel_with_metadata()` (needs `openxlsx`; a `Data` sheet and,
with `include_metadata`, a `Metadata` sheet) or
[`saveRDS()`](https://rspatial.github.io/terra/reference/serialize.html).
Returns `TRUE`, or `FALSE` after logging an error.

#### `backup_data(source_path, backup_dir = NULL, max_backups = 5)`

Errors if the source is missing. Copies it to
`create_backup_filename(source_path, backup_dir)`
(`<base>_backup_<YYYYmmdd_HHMMSS>.<ext>`), prunes older backups with
`cleanup_old_backups()` (keeps the newest `max_backups` by modification
time) and returns the new path.

### Constants (`R/constants.R`, internal, `@noRd`)

| Constant | Value | Role |
|----|----|----|
| `DEFAULT_MAX_DEPTH_CM` | 250 | default `max_depth` in [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md) and the acquisition/processing/infill/GP/Monte Carlo functions |
| `RANGE_FALLBACK_HALFWIDTH` | 2 | missing `_l`/`_h` bound = `_r -/+ 2` for horizon depths and `comppct` (`core-simulation.R`, `core-montecarlo.R`) |
| `SAXTON_RAWLS_RANGE_FRAC` | 0.15 | nominal +/- band around Saxton-Rawls water-retention estimates |
| `ORGANIC_MATERIAL_OM_THRESHOLD` | 20 (% OM) | organic-material cut-off used by [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md) and the infill adapter |
| `ORGANIC_BULK_DENSITY_FLOOR` | 0.05 g/cm^3 | lower range limit for `dbovendry`/`dbthirdbar` on organic material (mineral floor is 0.3) |
| `ORGANIC_MATTER_PARTICLE_BD`, `MINERAL_SOIL_PARTICLE_BD` | 0.11, 1.45 g/cm^3 | Adams-style mixing model `Db = 100 / (om / 0.11 + (100 - om) / 1.45)` in [`estimate_organic_bulk_density()`](https://jjmaynard.github.io/soilSIM/reference/estimate_organic_bulk_density.md) |
| `ORGANIC_BD_RANGE_FRAC` | 0.2 | +/- band around the organic bulk-density point estimate |
| `ORGANIC_LAYER_STRIP_MAX_THICKNESS_CM` | 20 | [`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md) returns a cokey group unchanged when its combined O thickness is at least this |
| `ORGANIC_WTHIRDBAR_CEILING`, `ORGANIC_WFIFTEENBAR_CEILING`, `ORGANIC_AWC_CEILING`, `ORGANIC_CEC_CEILING` | 90, 70, 0.7, 400 | range-limit ceilings on organic material for water retention, AWC and CEC (`cec7`, `cec82`, `ecec`) in [`apply_basic_range_limits()`](https://jjmaynard.github.io/soilSIM/reference/apply_basic_range_limits.md) |

Related constants defined elsewhere: `OM_TO_SOC_FACTOR` (1 / 1.724,
`core-simulation.R`), `SOLUS_RESTRICTION_CENSOR_CM` (201,
`adapter-solus.R`), `CACHE_TTL_SECONDS` (30 days, exported, `cache.R`),
`SSURGO_SIM_PROPERTY_COLUMNS` (exported, `adapter-ssurgo-simulate.R`).

### S3 result classes (`R/classes.R`)

Each engine returns a plain list wrapped by a thin constructor:
`class(x) <- unique(c(subclass, "soilSIM_result", "list"))` (internal
`.new_soilSIM()`, which errors for non-lists). `$`, `[[` and
[`names()`](https://rspatial.github.io/terra/reference/names.html) are
unchanged; the class only adds methods. `ggplot2` stays in Suggests: the
ggplot-based
[`plot()`](https://rspatial.github.io/terra/reference/plot.html) methods
print a message and return `invisible(NULL)` when it is not installed.
All constructors are exported.

| Class | Constructor | Produced by | Methods |
|----|----|----|----|
| `soilSIM_simulation` | [`new_soilSIM_simulation()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_simulation.md) | [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md) | `print`, `summary`, `as.data.frame`, `plot` |
| `soilSIM_statistics` | [`new_soilSIM_statistics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_statistics.md) | [`analyze_soil_statistics()`](https://jjmaynard.github.io/soilSIM/reference/analyze_soil_statistics.md) | `print` |
| `soilSIM_gp_models` | [`new_soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_gp_models.md) | [`fit_depth_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/fit_depth_gp_models.md) | `print`, `predict`, `plot` |
| `soilSIM_fusion` | [`new_soilSIM_fusion()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_fusion.md) | [`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md) (internal) | `plot` |
| `soilSIM_diagnostics` | [`new_soilSIM_diagnostics()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_diagnostics.md) | [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md) | `print`, `summary` |
| `soilSIM_property_config` | [`new_soilSIM_property_config()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_property_config.md) | [`default_property_config()`](https://jjmaynard.github.io/soilSIM/reference/default_property_config.md), [`create_custom_property_config()`](https://jjmaynard.github.io/soilSIM/reference/create_custom_property_config.md) | `print` |
| `soilSIM_result` (base of all) | added by `.new_soilSIM()` | \- | `print` (class name and component names), `summary` (= `print`) |

Method details: - `print.soilSIM_simulation`: properties, realizations,
horizons, success rate (as a percent), quality score
(`quality_assessment$overall_quality_score`), processing time in
seconds; `summary` adds `dim(simulation_data)`. `as.data.frame` returns
`simulation_data` when it already is a data frame, else
`as.data.frame(simulation_data)` (a 3-D array is flattened to long
form). `plot(x, property = NULL, ...)` draws a 30-bin histogram of every
realization of one property (default: the first) from the
`[horizon, property, realization]` array and returns `invisible(x)`. -
`print.soilSIM_statistics`: properties analyzed, quality score and
number of correlation groups. Its `summary` is the generic
`soilSIM_result` one. - `print.soilSIM_gp_models`: property names
(everything except `model_summary`) with each `n_groups`.
`predict(object, new_depths, property, group = NULL, ...)` looks up
`object[[property]]$models[[group]]` (default the first group, with a
message if several were fitted) and calls
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md);
it returns the fitted mean vector only, no interval.
`plot(x, property = NULL, group = NULL, new_depths = NULL, ...)` draws
that mean over `seq(0, 150, by = 5)` cm by default. -
`plot.soilSIM_fusion`: draws Prior, Likelihood and Posterior panels with
[`terra::plot()`](https://rspatial.github.io/terra/reference/plot.html)
(base graphics; `par(mfrow)` is restored). The prior/likelihood panel is
the layer whose probability is closest to 0.5; the posterior panel is
the first `SpatRaster` among `mu`, `value`, `alpha`, `shape`, else any
`SpatRaster` in `x$posterior`. Only
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
returns this class;
[`run_fusion_group()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion_group.md)
returns a plain per-member list. - `print.soilSIM_diagnostics`: status
(`overall_status`, `status` or `overall_assessment$workflow_status`),
quality score (`overall_quality_score` or
`overall_assessment$quality_score`) and section names; `summary` adds
component scores, the number of critical issues and up to ten
recommendations. - `print.soilSIM_property_config`: number and first 20
names of the properties.

The `percentile_rasters` class
([`new_percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/new_percentile_rasters.md),
[`fuse_property.percentile_rasters()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md))
belongs to the raster-fusion core in `R/core-fusion.R`; see
[Multi-Source Raster Fusion
Pipeline](https://jjmaynard.github.io/soilSIM/articles/architecture-multi-source-raster-fusion-pipeline.md).

### Package file (`R/soilSIM-package.R`)

- The `"_PACKAGE"` block is the
  [`?soilSIM`](https://jjmaynard.github.io/soilSIM/reference/soilSIM-package.md)
  help page (an `@section` per subsystem; it marks which named functions
  are internal).
- `@importFrom` block: `stats`,
  [`Hmisc::rcorr`](https://rdrr.io/pkg/Hmisc/man/rcorr.html),
  [`Matrix::nearPD`](https://rdrr.io/pkg/Matrix/man/nearPD.html),
  `fitdistrplus`, `dplyr` verbs, `rlang` (`.data`, `:=`), `tidyr`,
  `jsonlite`, `readr`, `tools`, `utils`.
- `` `%||%`(x, y) `` (internal): `x` unless it is `NULL`, else `y`.
- `.onLoad()`: if the environment variable `PROJ_LIB` is set and
  non-empty it is unset. A stray system `PROJ_LIB` pointing at an
  incompatible GDAL/PROJ install segfaults
  [`terra::resample()`](https://rspatial.github.io/terra/reference/resample.html),
  which the raster-fusion pipeline uses to align SSURGO and SOLUS grids.
  It is idempotent and a no-op otherwise.
- [`utils::globalVariables()`](https://rdrr.io/r/utils/globalVariables.html)
  lists the column names used bare inside `dplyr` verbs so `R CMD check`
  does not flag them.

### Bundled data (`R/sysdata.rda`)

Two objects built by `data-raw/build_kssl_reference_correlations.R` from
`data-raw/global_cor_matrices.rds` and
`data-raw/global_cor_texture_matrices.rds`: `kssl_property_matrices`
(genhz-keyed property correlation matrices) and `kssl_texture_matrices`
(genhz-keyed sand/silt/clay matrices). They are read only through
[`.kssl_property_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_property_matrices.md)
and
[`.kssl_texture_matrices()`](https://jjmaynard.github.io/soilSIM/reference/dot-kssl_texture_matrices.md)
in `R/core-correlations.R`, and feed
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
and
[`simulate_ssurgo_mapunit_draws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_ssurgo_mapunit_draws.md),
which pass per-genhz correlation matrices to
[`simulate_cokey_generalized()`](https://jjmaynard.github.io/soilSIM/reference/simulate_cokey_generalized.md).
Properties added after the matrices were built get an identity
(independent) extension.

## Internal Connections

    verbose arg ── set_verbose_logging() ──► options(soil_workflow_log_config) ◄── setup_logging()
                                                        │
                                              log_message()  (called from every file)
                                                        └── rotate_log_file()   (only when the log file exceeds max_log_size)
    handle_workflow_error()   → log_message()
    track_progress()          → set_verbose_logging(), log_message()
    run_parallel_lapply()     → log_message(), handle_workflow_error()  (future.apply, sequential fallback)

    default_config()
    load_configuration()  ── default_config(), merge_configurations(), validate_configuration()
    validate_parameters()                 (no internal calls)
    export_workflow_metadata() ── get_package_versions(), extract_execution_summary(), extract_configuration_info(),
                                  extract_quality_summary(), extract_data_summary()

    is_unsuitable() ── .is_restrictive_horizon_vec(), .is_organic_designated_vec()
    classify_horizon_material() ── .is_restrictive_horizon_vec(), .is_organic_designated_vec()
    is_organic_material() ── classify_horizon_material()
    validate_data_quality()               (inlines its own IQR check; does not call detect_outliers())
    check_required_columns(), validate_numeric_ranges()   (no internal calls)

    standardize_property_names() ── get_default_property_mapping() ── .ssurgo_property_synonyms()
    handle_missing_values() ── handle_missing_values_vector()
    detect_outliers() ── detect_outliers_iqr() / detect_outliers_zscore() / detect_outliers_modified_zscore()

    read_soil_data()  ── read_csv_robust() / read_excel_robust() / read_tsv_robust(), validate_data_quality()
    write_soil_data() ── create_backup_filename(), write_excel_with_metadata()
    backup_data()     ── create_backup_filename(), cleanup_old_backups()

    new_soilSIM_*() ── .new_soilSIM()     predict.soilSIM_gp_models() ── predict_gp_depth_trends()

    validate_wkt_geometry() ── validate_wkt_string(), validate_geometry_validity(), validate_geometry_complexity()
                               (── compute_complexity_score()), validate_geographic_context() | validate_projected_context()
    validate_properties() ── available_properties() ── predefined_properties() ── build_ssurgo_property_lookup() [adapter-ssurgo-acquire.R]
                                                    └─ extract_properties_from_dataframe()
    validate_properties_with_synonyms() ── .ssurgo_property_synonyms()
    create_property_lookup() ── validate_properties() | validate_properties_with_synonyms()

## Dependencies

### External packages

- `dplyr` (grouped
  [`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md);
  `summarise_all` in an unused helper), `tidyr` (`pivot_longer` in an
  unused helper), `rlang` (`.data`, `:=`).
- `readr`, `jsonlite`, `tools`, and base R file functions for I/O and
  configuration; `readxl` and `openxlsx` (Suggests, guarded with
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)).
- `future`, `future.apply`, `parallel` (`detectCores()`) for
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md).
- `ggplot2` (Suggests; the
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods for `soilSIM_simulation` and `soilSIM_gp_models`) and `terra`
  (`plot.soilSIM_fusion`, and the geometry validators, guarded by
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)).
- Base `stats` (`cor`, `quantile`, `qnorm`, `qt`, `sd`, `var`, `mad`,
  `approx`, …).

### soilSIM-internal dependencies

The support layer does not call the core, simulation or fusion code,
with two exceptions:
[`predict.soilSIM_gp_models()`](https://jjmaynard.github.io/soilSIM/reference/predict.soilSIM_gp_models.md)
calls
[`predict_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/predict_gp_depth_trends.md)
(`core-gp.R`), and `predefined_properties("ssurgo")` in
`property-names.R` calls
[`build_ssurgo_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/build_ssurgo_property_lookup.md)
(`adapter-ssurgo-acquire.R`).

### Consumers

- [`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md):
  `adapter-ssurgo-acquire.R` (2), `adapter-ssurgo-process.R` (2),
  `adapter-ssurgo-infill.R` (5, all `exclude_organic = TRUE`),
  `core-gp.R`, `core-montecarlo.R`.
- [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
  [`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
  [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
  [`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md):
  the SSURGO adapters, `core-gp.R`, `core-montecarlo.R`, `statistics.R`,
  `diagnostics.R` (see the lists above).
- [`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md),
  [`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md),
  [`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md):
  essentially every file.
- [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md):
  `adapter-ssurgo-acquire.R` (2).
  [`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md):
  SSURGO, Monte Carlo and statistics code;
  [`validate_properties()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties.md):
  `core-gp.R`, `diagnostics.R`.
- [`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md):
  `adapter-ssurgo-process.R`, `core-gp.R`.
  [`safe_coalesce()`](https://jjmaynard.github.io/soilSIM/reference/safe_coalesce.md):
  `core-gp.R`.
  [`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md),
  [`compute_confidence_intervals()`](https://jjmaynard.github.io/soilSIM/reference/compute_confidence_intervals.md):
  `statistics.R`.
  [`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md),
  [`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md):
  `statistics.R`, `diagnostics.R`, `diagnostics-checks.R` (and others as
  listed above).
- [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md):
  four call sites (listed above). `new_soilSIM_*()`:
  `core-montecarlo.R`, `statistics.R`, `core-gp.R`, `core-fusion.R`,
  `diagnostics.R`, `adapter-ssurgo-infill.R`.
- [`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md),
  [`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md):
  `adapter-ssurgo-acquire.R` (and `core-montecarlo.R` for
  [`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)).

Functions with no call sites in the package: the geometry helpers
[`parse_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/parse_wkt_geometry.md),
[`validate_geometry_area()`](https://jjmaynard.github.io/soilSIM/reference/validate_geometry_area.md),
[`validate_coordinate_bounds()`](https://jjmaynard.github.io/soilSIM/reference/validate_coordinate_bounds.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`create_property_lookup()`](https://jjmaynard.github.io/soilSIM/reference/create_property_lookup.md),
plus
[`check_required_columns()`](https://jjmaynard.github.io/soilSIM/reference/check_required_columns.md),
[`convert_depth_units()`](https://jjmaynard.github.io/soilSIM/reference/convert_depth_units.md),
[`normalize_values()`](https://jjmaynard.github.io/soilSIM/reference/normalize_values.md),
[`export_workflow_metadata()`](https://jjmaynard.github.io/soilSIM/reference/export_workflow_metadata.md),
[`backup_data()`](https://jjmaynard.github.io/soilSIM/reference/backup_data.md),
[`read_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/read_soil_data.md),
[`write_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/write_soil_data.md),
and the five unused assessment helpers.
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md)
is not called directly inside the package
([`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md)
wraps it) but is exported for users.

## Data Flow In/Out

The functions take generic inputs - data frames, character vectors,
numeric vectors, configuration lists - and return one of a few shapes: -
**Logical vectors**:
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
(or [`which()`](https://rdrr.io/r/base/which.html) indices),
[`is_organic_material()`](https://jjmaynard.github.io/soilSIM/reference/is_organic_material.md);
a **character vector**:
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md). -
**Validation lists**:
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
[`validate_numeric_ranges()`](https://jjmaynard.github.io/soilSIM/reference/validate_numeric_ranges.md),
[`check_required_columns()`](https://jjmaynard.github.io/soilSIM/reference/check_required_columns.md),
[`validate_configuration()`](https://jjmaynard.github.io/soilSIM/reference/validate_configuration.md). -
**Data frames**:
[`standardize_property_names()`](https://jjmaynard.github.io/soilSIM/reference/standardize_property_names.md),
[`handle_missing_values()`](https://jjmaynard.github.io/soilSIM/reference/handle_missing_values.md),
the file readers. - **Numbers/matrices**:
[`safe_correlation()`](https://jjmaynard.github.io/soilSIM/reference/safe_correlation.md),
[`normalize_values()`](https://jjmaynard.github.io/soilSIM/reference/normalize_values.md),
[`convert_depth_units()`](https://jjmaynard.github.io/soilSIM/reference/convert_depth_units.md),
[`safe_coalesce()`](https://jjmaynard.github.io/soilSIM/reference/safe_coalesce.md),
[`compute_confidence_intervals()`](https://jjmaynard.github.io/soilSIM/reference/compute_confidence_intervals.md)
(a small list). - **Configuration lists**:
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md),
[`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md). -
**Side effects**:
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md),
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
[`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md)
(console, log file, options);
[`write_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/write_soil_data.md),
[`backup_data()`](https://jjmaynard.github.io/soilSIM/reference/backup_data.md),
[`export_workflow_metadata()`](https://jjmaynard.github.io/soilSIM/reference/export_workflow_metadata.md)
(disk). - **Classed results**: `new_soilSIM_*()` add S3 classes to the
engines’ lists.

Options read or written: `soil_workflow_log_config`, `ssurgo.verbose`
(default of the `verbose` arguments), `progress_start_time`; the
environment variable `PROJ_LIB` (unset by `.onLoad()`). No function here
sets a seed; `compute_confidence_intervals(method = "bootstrap")` uses
the ambient RNG and
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
forwards `future_seed`.

## Known Limitations

- **Quality thresholds have two unit systems**:
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
  takes fractions (0.2),
  [`get_default_quality_thresholds()`](https://jjmaynard.github.io/soilSIM/reference/get_default_quality_thresholds.md)
  percents (20). `max_outlier_percentage` and `min_numeric_columns` in
  [`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
  are not read, and outliers do not affect the score.
- **[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
  error fallbacks**: if the numeric-summary or outlier step throws, the
  handler’s replacement summary is assigned to a local copy and lost, so
  the returned list keeps the empty initial summary.
- **[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md)
  returns the full configuration for any unknown `config_type`**
  (callers pass `"monte_carlo"`, `"correlation"`, …), and `"validation"`
  returns the un-nested section.
- **[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md)
  assigns rather than raises**: `verbose = TRUE` sets the level to
  `raised_level`, lowering an explicit `"DEBUG"` configuration to
  `"INFO"` for that call.
- **[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)
  is persistent**: it overwrites `soil_workflow_log_config` until the
  next call; only the `verbose` idiom restores the previous value.
- **[`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md)**
  needs a `current == 1` call that passes the throttle to set its clock;
  otherwise the time estimate is meaningless.
- **`handle_missing_values(strategy = "remove")`** cannot be assigned
  back into a data-frame column; `"forward_fill"` on a one-element
  vector misbehaves. Only the default `"interpolate"` is used inside the
  package.
- **`handle_workflow_error("warn")` warns and returns a value**; it
  never retries for `"retry"`.
- **[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)**
  relies on `soilSIM` being installed and attached for worker globals,
  and needs `future_seed = TRUE` (or an integer) for any RNG-using
  `FUN`.
- **Unused code**: see the lists above. It is implemented but nothing in
  the package calls it.
- **`predefined_properties("ssurgo")`** couples the support layer to an
  adapter function (guarded by
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html)).
- **WKT area is approximate**:
  [`validate_wkt_geometry()`](https://jjmaynard.github.io/soilSIM/reference/validate_wkt_geometry.md)
  converts
  [`terra::expanse()`](https://rspatial.github.io/terra/reference/expanse.html)
  square metres to square degrees with a fixed 111,000 m/degree factor,
  and labels `area_units` `"degrees^2"` even though `area_value` is in
  m^2. A parse error yields `valid = FALSE` together with fictitious
  default `geometry_stats`.
- **[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
  ignores `property_lookup` and `strict_mode`** and only validates; a
  synonym such as `"clay"` passes validation but is not translated for
  the SSURGO query.
- **[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md)**
  returns geometry-validation defaults (its `crs` argument is unused).

## Usage Example

``` r

library(soilSIM)

# ssurgo_data is a horizon-level data frame with `hzname` (and optionally `desgnmaster`, `om_r`)

# Exported: flag horizons unsuitable for modeling; keep organic horizons the way the
# SSURGO infill pipeline does.
ssurgo_data$unsuitable_horizon <- is_unsuitable(ssurgo_data, hzname_col = "hzname",
                                                exclude_organic = TRUE)

# Exported: organic / mineral / restrictive classification (structural OR om_r >= 20 %)
ssurgo_data$material <- classify_horizon_material(ssurgo_data)

# Exported: composite quality check (thresholds are fractions)
quality <- validate_data_quality(
  data = ssurgo_data[!ssurgo_data$unsuitable_horizon, ],
  required_columns = c("cokey", "hzdept_r", "hzdepb_r"),
  numeric_columns = c("claytotal_r", "sandtotal_r", "silttotal_r"),
  quality_thresholds = list(max_missing_percentage = 0.3)
)
quality$overall_quality$grade

# Exported: default configuration section
cfg <- default_config("validation")

# Logging is quiet (WARN) by default; pass verbose = TRUE to see the INFO-level summary for
# one call, or set options(ssurgo.verbose = TRUE) to change the default of every verbose argument.
invisible(is_unsuitable(ssurgo_data, verbose = TRUE))

# Internal helpers are reached with `:::`.
soilSIM:::detect_outliers(ssurgo_data$claytotal_r, method = "iqr")
```
