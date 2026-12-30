# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

`soilSIM` is an R package (GitHub `jjmaynard/soilSIM`).

## Commands

```r
devtools::load_all()
devtools::document()                  # roxygen -> man/ and NAMESPACE (never hand-edit these)
devtools::test()
devtools::test(filter = "core-fusion")                                  # one file
testthat::test_file("tests/testthat/test-core-fusion.R", desc = "...")  # one test_that() block; load_all() first
devtools::check(vignettes = TRUE)     # required before a PR: 0 errors / 0 warnings
pkgdown::build_site()                 # output in pkgdown_site/ (gitignored)
Rscript data-raw/generate_architecture_articles.R   # after editing docs/NN_*.md
```

- In the Bash tool, `Rscript -e "..."` segfaults unpredictably. Write a temporary `.R` file and run `Rscript file.R`. Run `check()` and the full test suite in the background.
- The full test suite takes about half an hour, mostly `core-fusion`. While making a change, run only the test files for the code touched (e.g. `devtools::test(filter = "utils|adapter-ssurgo")`). Run the full suite once before pushing a batch of changes, since CI runs no tests.
- Some tests hit live SSURGO/SOLUS services (`skip_if_offline()`); a failure there may be the service.
- `data-raw/build_vignette_data.R` makes live network calls to refresh the cached data in `inst/extdata/` that lets vignettes build offline. Run it only to refresh that data.
- CI (`.github/workflows/pkgdown.yaml`) only builds and deploys the pkgdown site; it does not run tests or `check`.

## Architecture

`soilSIM` simulates soil properties and fuses estimates from multiple soil data products under uncertainty. `R/` is organized in layers, each calling only the layers below it:

1. **Orchestrators**: `run_fusion*()` (`orchestrate-fusion.R`), `simulate_ssurgo_mapunit_draws()`, `diagnose_workflow()`.
2. **Adapters**: `adapter-ssurgo-{acquire,process,infill,simulate}.R`, `adapter-solus.R`, `model-aws.R`.
3. **Core** (meant to be data-source agnostic): `core-*.R`, `statistics.R`, `diagnostics*.R`.
4. **Support**: `utils.R`, `config.R`, `logging.R`, `io.R`, `cache.R`, `parallel.R`, `classes.R`, etc.

The core works on any low/representative/high triplet or prior/likelihood pair. Raster fusion takes a prior source and a likelihood source (by default SSURGO and SOLUS100); a new data source is another constructor of the same shape as `build_solus_likelihood_source()`. The tabular core (`core-gp.R`, `core-simulation.R`, `core-montecarlo.R`) still uses SSURGO identifiers.

Two pipelines share the core: a **tabular** one (SSURGO acquire -> process/infill -> distribution fit -> correlated Monte Carlo -> GP depth trends) and a **raster fusion** one (SSURGO mukey draws + SOLUS percentiles -> posterior `SpatRaster`).

Things that are not obvious from the code:

- Many orchestrators, including `run_fusion()` and `fetch_ssurgo_data()`, are internal by design: call `soilSIM:::name()`.
- Engines return classed lists (`R/classes.R`); add `print`/`summary`/`plot` methods there.
- Organic (O) horizons keep their true depths through infill and simulation; `classify_horizon_material()` is the single organic-material signal.
- Logging is WARN-only unless `verbose = TRUE` or `options(ssurgo.verbose = TRUE)`.
- All parallel work goes through `run_parallel_lapply()` (`future`-based).

## Documentation

- `docs/00_overview.md` maps every `R/` file to its group document; `docs/SOILSIM_MASTER_REFERENCE.md` describes every function and how they connect.
- `docs/NN_*.md` is the source for `vignettes/articles/architecture-*.Rmd`, which the generator script overwrites. Edit `docs/`, not the articles.
- `planning-docs/` is gitignored: never commit it. Log real issues found but not fixed in `planning-docs/KNOWN_ISSUES_TRACKER.md`.

## Conventions

`CONTRIBUTING.md` is the rulebook. The points that most often matter:

- Exported names are `verb_object_qualifier` from a fixed verb lexicon (`fetch_`, `fit_`, `simulate_`, `fuse_`, `compute_`, `validate_`, `diagnose_`, ...), enforced by `tests/testthat/test-naming-conventions.R`. No `_safe`, `_working`, `_v2`, `_new` suffixes in new code.
- There are no deprecation shims. Renaming or removing an export is breaking: record it under a BREAKING heading in `NEWS.md`, update `docs/`, `vignettes/`, `_pkgdown.yml`, and bump the minor version.
- A new export needs an `@family` tag and a place in `_pkgdown.yml`.
- An exported function that logs takes `verbose = getOption("ssurgo.verbose", FALSE)` and starts with the `set_verbose_logging()` / `on.exit()` pair.
- `R/`, `man/`, `docs/` and `vignettes/` use CRLF line endings; check that edits keep them.
- Placeholder functions that return constants get a `@section Known limitation:` roxygen block saying they are stubs.

## Agent skills

### Issue tracker

GitHub Issues on `jjmaynard/soilSIM`, using `gh` from WSL. See `docs/agents/issue-tracker.md`.

### Triage labels

The seven default labels, named after their roles. See `docs/agents/triage-labels.md`.

### Domain docs

Single-context: one `GLOSSARY.md` at the root. See `docs/agents/domain.md`.

### External peers

Host only: no outside AI tool is called. See `docs/agents/cross-model.json`.
