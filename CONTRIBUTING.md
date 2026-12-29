# Contributing to soilSIM

## Naming conventions

soilSIM is a **generic simulation/fusion core** plus **data-source
adapters**. Names must make that split legible and must use one verb per
action. The verb prefixes of **exported** names are enforced by
`tests/testthat/test-naming-conventions.R` (the authoritative list is
`approved_prefix_regex` in that file); the other rules below are review
conventions.

### Verb lexicon

| Verb | Meaning | Returns |
|----|----|----|
| `fetch_` | acquire data from a network service or disk cache | data frame / raster |
| `read_` / `write_` | local file I/O | data / invisible path |
| `fit_` | estimate distribution/model parameters | parameter list or model object |
| `quantile_` | evaluate a quantile function | numeric |
| `simulate_` | draw random realizations (never `sim_`) | array / data frame / result object |
| `fuse_` | Bayesian combination of prior + likelihood (never `bayes_`/`bayesian_`) | fused params / raster / result object |
| `estimate_` | infer a summary quantity from data (correlations, moments) | matrix / numeric |
| `compute_` | deterministic derivation from inputs (never `calculate_`) | numeric / data frame |
| `analyze_` | high-level, multi-step, user-facing wrapper | result object |
| `validate_` | check inputs or results (never `check_`): returns a validation-result list or throws, depending on the function - see its `@return` | list / error |
| `diagnose_` | produce a QA/diagnostic report (not a pass/fail); [`diagnose_workflow()`](https://jjmaynard.github.io/soilSIM/reference/diagnose_workflow.md) returns a `soilSIM_diagnostics` object | `soilSIM_diagnostics` / list |
| `default_` | return a package default config/data object (never `get_default_*`) | list |
| `convert_` | unit / representation transform | same type as input |
| `prepare_` | shape raw input into the form an engine expects | data frame |
| `process_` / `infill_` / `clean_` / `impute_` | steps of the SSURGO cleaning and infilling pipeline | data frame |
| `apply_` / `adjust_` | transform an existing simulation, raster, or table (depth trends, constraints) | same type as input |
| `build_` / `lookup_` / `resolve_` / `classify_` | construct a lookup, retrieve from one, resolve a name/config, or label rows | list / data frame / character |
| `run_` | multi-step orchestrator over an area of interest | result object |
| `new_` | S3 constructor for a result class | classed list |
| `is_` / `has_` / `*_exists` | predicate | logical scalar |

`assess_` is allowed **only** for non-exported single-metric sub-checks.

### Word order

`verb_object_qualifier`, verb first (for example `lookup_mukey_draws`,
`fetch_ssurgo_mukey_raster`); not noun-first.

### Initialisms

Always lower-case: `_gp`, `_aws`, `_vg`, `_ilr`, `_wkt`, `_osd`,
`_nrcs`, `_kssl`, `_rfv`. Domain keys stay literal: `mukey`, `cokey`,
`ssurgo`, `solus`.

### Adapter functions

`<verb>_<source>_<object>`, e.g. `fetch_ssurgo_mukey_raster`,
`process_ssurgo_horizons`. Generic-core functions never name a data
source.

### Forbidden suffixes

No `_working`, `_compatible`, `_safe`, `_v2`, `_new`, `_old` on exported
names or in new code. The only allowed capability suffixes are `_raster`
(raster-native counterpart of a scalar function) and `_multiproperty`
(vectorized over a set of properties). A few existing internal helpers
still carry one of these suffixes (for example
[`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md));
they are renamed opportunistically.

### Tiered exports

- **Tier 1** — pipeline entry points. Full `@examples`, covered by a
  vignette.
- **Tier 2** — supported building blocks. Exported, `@family`-tagged.
- **Tier 3** — everything else. `@keywords internal`; drop `@export`
  unless a vignette/test needs it.

## Renaming or removing exports

soilSIM has no deprecation shims (version 0.4.0 removed them). Renaming
or removing an exported function is a breaking change: record the old
-\> new mapping under a BREAKING heading in `NEWS.md`, update `docs/`,
`vignettes/` and `_pkgdown.yml`, and bump the minor version.

## Result objects

User-facing engines return classed lists (see `R/classes.R`):
`soilSIM_simulation`, `soilSIM_gp_models`, `soilSIM_fusion`,
`soilSIM_statistics`, `soilSIM_diagnostics`, `soilSIM_property_config`,
all sharing the `soilSIM_result` base class, plus the separate
`percentile_rasters` class used by raster fusion. Each has an exported
`new_*()` constructor. Add a `print`/`summary`/`plot`/`predict` method
in `R/classes.R` rather than expecting users to walk nested lists.

## Logging

Logging is quiet (WARN level) unless a function is called with
`verbose = TRUE`. Any new exported function that calls
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md)
adds `verbose = getOption("ssurgo.verbose", FALSE)` plus the standard
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md)
/ [`on.exit()`](https://rdrr.io/r/base/on.exit.html) two-liner as its
first body lines. Internal helpers should not call
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md)
themselves.

## Before opening a PR

``` r

devtools::document()
devtools::test()
devtools::check(vignettes = TRUE)   # 0 errors / 0 warnings
```
