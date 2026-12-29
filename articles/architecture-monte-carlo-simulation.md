# Monte Carlo Simulation

## Overview

`R/core-montecarlo.R` is the core correlated Monte Carlo simulation
engine of `soilSIM`. It takes SSURGO (or other) soil property data
expressed as low/representative/high (`_l`/`_r`/`_h`) percentile
triplets and produces many correlated realizations of soil properties
per horizon. For each horizon and property it fits a distribution family
with the Distribution Fitting core group
([`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
in `core-distributions.R`), joins the properties with a Gaussian
(Cholesky) copula, and evaluates each property’s quantile function
([`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md))
at the correlated uniforms. It handles both ordinary
independent/correlated numeric properties (e.g. `dbovendry`,
`ph1to1h2o`) and the compositional texture group
(`sandtotal`/`silttotal`/`claytotal`), which is simulated jointly
through an isometric-log-ratio (ILR) reparameterization so the
sum-to-100% constraint holds exactly by construction rather than by
post-hoc rescaling. The engine also optionally fuses caller-supplied
observed field/lab data into each property’s SSURGO-derived prior via
Bayesian updating before simulating, applies range/sum/relationship
constraints after simulating, and returns validation, diagnostics, and
quality-assessment metadata alongside the simulated values.

**Export status.** Only two functions of this file are exported:
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
(the master pipeline) and
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md).
Everything else described below is internal (`@keywords internal` or
undocumented helper; call with `soilSIM:::` from outside the package).
Horizons are simulated independently of one another - the copula
correlates properties within a horizon; depth-to-depth structure is
added later by the GP layer (`core-gp.R`, which reads
`config$monte_carlo$vertical_correlation_method`).

## Core Functions

Functions are grouped in the pipeline order that
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
(the master orchestrator) calls them. Every internal function that logs
also accepts a trailing `verbose = getOption("ssurgo.verbose", FALSE)`
argument (omitted from the signatures below) that temporarily raises the
log level to INFO for the duration of the call.

### 1. `validate_monte_carlo_config()` - Configuration Validation

**Purpose**: Validates a merged Monte Carlo configuration against a
parameter spec before any data processing begins. **Signature**:

``` r

validate_monte_carlo_config(config, n_realizations)
```

**Parameters**: - `config` - Configuration list to validate (nested
under `$monte_carlo` or flat; both are handled). - `n_realizations` -
Number of realizations requested (used for an additional large-N
warning).

**Returns**: The list from
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md)
(`config.R`): `valid`, `errors`, `warnings`, `corrected_parameters`.
**Behavior**: Extracts `config$monte_carlo` if nested, then runs
`validate_parameters(strict_mode = FALSE)` over `distribution_type` (one
of
`triangular`/`normal`/`uniform`/`beta`/`lognormal`/`metalog`/`linear_cdf`/`auto`),
`max_depth` (10-1000),
`min_quality_score`/`min_success_rate`/`max_outlier_rate` (0-1),
`outlier_threshold` (1-5), `error_recovery_action`
(`stop`/`warn`/`continue`/`retry`), `normalization_method`
(`proportional`/`additive`/`multiplicative`), and `correlation_fallback`
(`identity`/`kssl_global`); the optional keys
`vertical_correlation_method` (`gp_quantile_retrofit`/`joint_copula`)
and `vertical_correlation_gating` (logical) are checked only when
present. Because `strict_mode = FALSE`, an out-of-range number is a
warning while a wrong type, an invalid choice, or a missing required key
is an error (which stops
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)).
A “large `n_realizations` without parallel” warning is added only when
the config carries an explicit `parallel = FALSE` entry, which no
default config does, so it is effectively dormant.

### 2. `default_monte_carlo_config()` - Default Configuration (exported)

**Purpose**: Returns the full default Monte Carlo configuration, merged
(safely, via
[`merge_configurations_safe()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations_safe.md))
on top of the package’s general default configuration
`default_config("full")`. **Signature**:

``` r

default_monte_carlo_config(verbose = getOption("ssurgo.verbose", FALSE))
```

**Returns**: The whole `default_config("full")` structure (`workflow`,
`data_processing`, `monte_carlo`, `correlation`, `gp_models`,
`validation`, `logging`) with its `monte_carlo` section extended by the
engine defaults below. `config$monte_carlo` therefore also inherits
`n_simulations = 100`, `confidence_level = 0.95`, and
`random_seed = 12345` from
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md);
the engine reads none of the three (the `seed` argument of
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
is the only seed control). Keys the engine uses: -
`distribution_type = "triangular"` - global fallback family when a
property has no `property_distributions` entry. -
`lh_percentile = c(0.05, 0.95)` - the assumed percentile meaning of
SSURGO `_l`/`_h`. - `property_distributions = list()` - per-property
overrides,
e.g. `list(claytotal = list(family = "beta", bounds = c(0, 100)))`
(`family`, `bounds`, `lh_percentile`). -
`composition_groups = list(texture = list(members = c("sandtotal", "silttotal", "claytotal"), pseudo = c("ilr1", "ilr2")))` -
`members` declares which real property occupies ILR positions 1/2/3; the
sand/silt/clay role order matches the sequential binary partition used
for the KSSL reference correlation matrices, so the `kssl_global`
fallback’s ilr1/ilr2 correlations are directly reusable (simulated
clay/sand/silt output is invariant to role order). Disable a group by
passing `composition_groups = list(texture = NULL)` (an empty
[`list()`](https://rdrr.io/r/base/list.html) merges to the defaults). -
`max_depth = 250` (`DEFAULT_MAX_DEPTH_CM`), `auto_correlation = FALSE`,
`correlation_fallback = "identity"` (opt-in `"kssl_global"`),
`parallel_threshold = 1000`. -
`vertical_correlation_method = "joint_copula"` (alternative
`"gp_quantile_retrofit"`) and `vertical_correlation_gating = FALSE` -
validated here but consumed by the GP depth-trend layer
([`apply_gp_depth_trends()`](https://jjmaynard.github.io/soilSIM/reference/apply_gp_depth_trends.md)
in `core-gp.R`), not by this engine. - Quality-control knobs:
`min_quality_score = 0.6`, `min_success_rate = 0.8`,
`outlier_threshold = 2.5`, `max_outlier_rate = 0.1`,
`min_data_points = 5`, and the `quality_thresholds` list
(`completeness_threshold`, `missing_data_threshold`,
`outlier_threshold`, `correlation_threshold`). - Error handling:
`error_recovery_action = "warn"`, `strict_property_validation = FALSE`,
`strict_unsuitability = FALSE`. - `apply_physical_constraints = FALSE`
(the only constraint toggle the engine reads),
`normalization_method = "proportional"` and
`composition_constraints = NULL` (component pipeline only).

Present in the defaults but **not read anywhere**:
`apply_range_constraints`, `apply_sum_constraints`,
`apply_relationship_constraints` (all `TRUE`; range, sum, and
relationship constraints are always applied), `use_robust_methods`,
`preserve_correlations`, `minimum_observations`. Optional keys absent
from the defaults: `n_cores` (worker count of the parallel path, default
`parallel::detectCores() - 1`) and `bayesian_fusion_n_samples` (sample
size of the general fusion route, default 1000).

### 3. `normalize_monte_carlo_config()` - Flat/Nested Config Normalization

**Purpose**: Accepts either a flat `simulation_config`
(e.g. `list(distribution_type = "normal")`, the shape shown in
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)’s
`@examples`) or an already-nested one (`list(monte_carlo = list(...))`),
and normalizes to the nested shape
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
expects. **Signature**:

``` r

normalize_monte_carlo_config(simulation_config, default_config)
```

**Parameters**: - `simulation_config` - User-supplied config, flat or
nested. - `default_config` - Result of
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md),
used only to recognize which flat key names belong under `monte_carlo`.

**Returns**: `simulation_config`, wrapped whole under `$monte_carlo` if
it was flat and at least one name matched a known `monte_carlo` key;
passed through unchanged otherwise (also for `NULL`/empty).
**Behavior/rationale**:
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
(`config.R`, deep merge) merges strictly by key path, so a flat key such
as `distribution_type = "normal"` would not reach
`config$monte_carlo$distribution_type`. This function runs immediately
before
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
in
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md).
Unknown keys inside a wrapped config are ignored silently.

### 4. `validate_monte_carlo_inputs()` - Input Validation

**Purpose**: Validation of `soil_data`, `properties`, an optional
`correlation_matrix`, and `n_realizations` before any simulation work
happens. **Signature**:

``` r

validate_monte_carlo_inputs(soil_data, properties, correlation_matrix, n_realizations, config)
```

**Parameters**: - `soil_data` - Input soil data frame (must carry
`_l`/`_r`/`_h` columns per property, plus `cokey`). - `properties` -
Character vector of properties to simulate (the caller-facing names,
before composition resolution). - `correlation_matrix` - Optional
user-supplied correlation matrix. - `n_realizations` - Requested
realization count. - `config` - Merged simulation configuration.

**Returns**:
`list(valid=, errors=, warnings=, data_validation=, property_validation=, parameter_validation=)`.
**Behavior**: Runs
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md)
on `n_realizations` (range 1-100000, strict: out of range is an error);
runs
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
against required column `cokey` and the expected `_l/_r/_h` numeric
columns, using `tryCatch`-guarded access to `quality_thresholds` with
hardcoded fallbacks, and warns when the score is below
`min_quality_score`; runs
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
against the SSURGO property lookup (warnings only unless
`strict_property_validation`); validates any user `correlation_matrix`
via
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
(warning only, not fatal); and calls
[`check_data_sufficiency()`](https://jjmaynard.github.io/soilSIM/reference/check_data_sufficiency.md)
to warn if too few properties have at least `min_data_points` finite
`_r` values (a property is sufficient with \>= 5; the data overall with
\>= half of the properties).

### 5. `resolve_real_properties()` - Composition-Group Column Resolution

**Purpose**: Internal helper resolving composition-group
pseudo-properties (e.g. `"ilr1"`/`"ilr2"`) back to their real backing
SSURGO column names (e.g. `sandtotal`/`silttotal`/`claytotal`) for
data-availability checks, since a literal `"ilr1_r"` column never
exists. **Signature**:

``` r

resolve_real_properties(properties, composition_plan = NULL)
```

**Parameters**: `properties` - possibly including pseudo-properties;
`composition_plan` - result of `core-distributions.R`’s
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md),
or `NULL` (pass-through). **Returns**: Character vector of real property
names, deduplicated.

### 6. `prepare_simulation_data()` - Data Preparation

**Purpose**: Filters the input `soil_data` down to horizons suitable for
simulation. **Signature**:

``` r

prepare_simulation_data(soil_data, properties, config, composition_plan = NULL)
```

**Parameters**: - `soil_data` - Input soil data. - `properties` -
Properties to prepare, possibly including composition-group
pseudo-properties. - `config` - Simulation configuration. -
`composition_plan` - Optional result of
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md);
used via
[`resolve_real_properties()`](https://jjmaynard.github.io/soilSIM/reference/resolve_real_properties.md)
so data-availability filtering checks the real underlying columns.

**Returns**: The filtered `soil_data` (only rows passing all masks).
**Behavior**: Keeps a horizon when it is not flagged
`unsuitable_horizon`, satisfies
`hzdepb_r <= config$monte_carlo$max_depth` (when `hzdepb_r` exists), and
passes `check_property_data_availability()` (at least one non-missing
`_r` value among the requested real properties). If `soil_data` already
has an `unsuitable_horizon` column it is used as-is - the SSURGO
acquisition/infill pipeline sets it, and the infill pipeline computes it
with `is_unsuitable(exclude_organic = TRUE)` so organic (O) horizons
stay in the simulation. When the column is absent it is computed here
with
`is_unsuitable(strict_mode = config$monte_carlo$strict_unsuitability)`,
whose default `exclude_organic = FALSE` flags organic horizons as
unsuitable. Logs the row count before/after filtering.

### 7. `prepare_simulation_parameters()` - Parameter Extraction

**Purpose**: Builds the per-horizon, per-property fitted-distribution
parameter list that drives simulation, special-casing active composition
groups. **Signature**:

``` r

prepare_simulation_parameters(simulation_data, properties, config, composition_plan = NULL)
```

**Parameters**: - `simulation_data` - Filtered simulation data (post
[`prepare_simulation_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_simulation_data.md)). -
`properties` - Properties to extract parameters for (may include
pseudo-properties). - `config` - Simulation configuration. -
`composition_plan` - Optional result of
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md).

**Returns**: A list of length `nrow(simulation_data)`, each element a
named list keyed by property, each value `list(family=, fit=, source=)`.
`source` is `"complete"` or `"estimated"` for ordinary properties and
`"ilr_mc"` for texture pseudo-properties (later `"ilr_mc_posterior"` /
`"bayesian_fusion_*"` after fusion). A property (or a whole texture
group) without a usable triplet is simply absent from that horizon’s
list. **Behavior**: For “ordinary” (non-composition-group) properties,
calls
[`extract_property_parameters()`](https://jjmaynard.github.io/soilSIM/reference/extract_property_parameters.md)
per horizon per property (errors are swallowed at DEBUG level, leaving
the property absent). For each *active* composition group’s
pseudo-properties (e.g. `ilr1`/`ilr2`), both are fit together, once per
horizon, via `core-distributions.R`‘s
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)
from the group’s real `_l/_r/_h` triplets at
`z = qnorm(lh_percentile[2])` - but only when all three members’ l/r/h
are finite for that horizon (otherwise the horizon gets no ilr entries
and its sand/silt/clay come out `NA`, e.g. an organic horizon with no
mineral texture). Only the marginal means/SDs from that MC estimate are
kept (`family = "normal"`, `source = "ilr_mc"`); the ilr1\<-\>ilr2
*off-diagonal* is deliberately discarded because the later cross-horizon
empirical correlation step
([`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md))
owns that correlation instead - avoiding double-counting per-observation
uncertainty propagation against cross-sample empirical correlation.
Finishes by logging a per-property coverage summary via
`summarize_parameter_extraction()` (complete/estimated/missing counts).
Uses the global RNG
([`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md)).

### 8. `extract_property_parameters()` - Single Horizon/Property Parameter Fit

**Purpose**: Resolves one property’s distribution family and fits
family-appropriate parameters from its SSURGO `_l/_r/_h` triplet for one
horizon. **Signature**:

``` r

extract_property_parameters(horizon_data, property_name, config)
```

**Parameters**: - `horizon_data` - One-row data frame/list for a single
horizon. - `property_name` - Property name without the `_l`/`_r`/`_h`
suffix. - `config` - Simulation configuration (consults
`config$monte_carlo$property_distributions[[property_name]]` - `family`,
`lh_percentile`, `bounds` - first, falling back to
`config$monte_carlo$distribution_type`, default `"triangular"`, and
`config$monte_carlo$lh_percentile`).

**Returns**: `list(valid=, parameters=list(family=, fit=, source=))`.
**Behavior**: If all three of `l`/`r`/`h` are finite, delegates to
`core-distributions.R`’s
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
with the resolved family, `lh_percentile`, and any registered `bounds`
(`source = "complete"`). A zero-width triplet (`l == h`, including an
exact `(0, 0, 0)` rock-fragment triplet) becomes a degenerate triangular
fit that always draws `r`, whatever the family. If only `r` is finite,
falls back to a simple +/-20%-around-`r` triangular estimate (lower end
floored at 0), explicitly tagged `family = "triangular"` regardless of
the requested family (`source = "estimated"`), so
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
still dispatches correctly. If `r` itself is missing, returns
`valid = FALSE`. A `beta` family needs `bounds` in the property’s
`property_distributions` entry (otherwise
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)
errors, which
[`prepare_simulation_parameters()`](https://jjmaynard.github.io/soilSIM/reference/prepare_simulation_parameters.md)
swallows, leaving the property absent).

### 9. `fuse_observed_data_into_priors()` - Bayesian Fusion of Observed Data (optional)

**Purpose**: Orchestrates Bayesian updating of each property’s
per-horizon prior (from
[`prepare_simulation_parameters()`](https://jjmaynard.github.io/soilSIM/reference/prepare_simulation_parameters.md))
against a caller-supplied observed-data likelihood, using
`core-fusion.R`’s pure fusion primitives. **Signature**:

``` r

fuse_observed_data_into_priors(simulation_params, simulation_data, sim_properties,
                                properties, observed_data = NULL, composition_plan, config,
                                observed_data_by_mukey = NULL)
```

**Parameters**: - `simulation_params` - Per-horizon parameter list from
[`prepare_simulation_parameters()`](https://jjmaynard.github.io/soilSIM/reference/prepare_simulation_parameters.md). -
`simulation_data` - The filtered per-horizon data frame (same row order
as `simulation_params`). - `sim_properties` - Property vector
`simulation_params` is keyed over (may include ILR pseudo-properties). -
`properties` - Caller-facing original property vector (kept for
interface symmetry; not used directly). - `observed_data` - Named list
keyed by property name; texture entries are supplied jointly as
`claytotal`/`sandtotal`/`silttotal`. One shared likelihood applied to
every horizon. - `observed_data_by_mukey` - Optional named list keyed by
`mukey` code, each element an `observed_data`-shaped list. Each horizon
is fused against its own map unit’s likelihood (looked up through
`simulation_data$mukey`, which must exist); horizons whose `mukey` has
no entry keep their unfused prior (DEBUG log). Mutually exclusive with
`observed_data` (both supplied is an error). - `composition_plan` -
Result of
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md). -
`config` - Simulation configuration (reads `lh_percentile` and
`bayesian_fusion_n_samples`, default 1000).

**Returns**: `simulation_params` with fused entries replaced in place
(unfused entries pass through unchanged). **Behavior**: Two parts. (1)
**Texture (composition group) fusion**: if all three texture members are
present in `observed_data`, each is reduced to a `c(low, rep, high)`
triplet (via the internal
[`as_lrh_triplet()`](https://jjmaynard.github.io/soilSIM/reference/as_lrh_triplet.md) -
accepting named `low/rep/high` or `l/r/h` triplets, an unnamed length-3
vector, or a raw sample vector reduced via its own empirical quantiles
at `lh_percentile`), and
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md)
is called once per horizon with finite texture triplets (that horizon’s
own sand/silt/clay `_l/_r/_h` as the prior side, the shared observed
triplet as the likelihood side), replacing
`simulation_params[[i]][["ilr1"]]`/`[["ilr2"]]` with
`family = "normal"`, `source = "ilr_mc_posterior"`. Partial texture
entries (1-2 of 3) skip texture fusion with a logged WARN. (2)
**Ordinary property fusion**: for every non-texture property present in
both `observed_data` and `sim_properties`, each horizon’s prior is fused
via the internal
[`fuse_one_property_prior()`](https://jjmaynard.github.io/soilSIM/reference/fuse_one_property_prior.md)
helper against the *same* shared observed likelihood (every horizon
keeps its own prior but shares one likelihood, since field/lab
measurements aren’t usually tied to individual simulated horizons); a
failure logs a WARN and keeps the prior. Two supported likelihood
shapes: a raw numeric sample vector (unnamed) routes through the fully
general
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md)
grid-KDE path (prior is first sampled via
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md),
posterior stored as an exact empirical quantile function with
`family = "linear_cdf"`); a family-native parameter list
(`list(mean=, sd=)` or `list(shape1=, shape2=)`/`list(mean=, var=)`)
routes through the closed-form path, supported only for prior families
`normal`/`lognormal`/`beta` (the only families with a conjugate route) -
any other prior family (the default `triangular` included) skips fusion
for that (horizon, property) with a logged WARN, so set
`property_distributions = list(<prop> = list(family = "normal"))` (or
`"lognormal"`/`"beta"`) to use it. Fusion changes only the per-horizon
marginal fits; it runs *before*
[`configure_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/configure_correlation_structure.md),
so with `auto_correlation = TRUE` the empirical correlation is computed
from the fused parameters’ representative values, and no cross-property
dependence is added by fusion itself.

Minor related internal helpers (not exported, `@keywords internal`): -
`as_lrh_triplet(x, lh_probs = c(0.05, 0.95))` - reduces an
`observed_data` entry to an unnamed `c(low, rep, high)` triplet. Any
length-3 object is read as a triplet, so a raw sample of exactly three
values is misread as one. -
`fuse_one_property_prior(prior, likelihood, is_vector_likelihood, n_samples, supported_closed_form, prop, horizon_index)` -
implements the per-property closed-form/general dispatch described
above, handling `normal`
([`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)),
`lognormal` (converts the raw-space likelihood to log-space via
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md)
before fusing, since the lognormal prior fit is already stored in
log-space), and `beta` (rescales a raw-scale likelihood mean/var onto
the prior’s own `[lower, upper]` support before fitting moments, since
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md)’s
alpha/beta addition requires shared support; falls back to a
Normal-moments round-trip via
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md)
if the direct beta fusion is infeasible). Returns a new
`list(family=, fit=, source=)` or `NULL` to skip.

### 10. `configure_correlation_structure()` - Correlation Matrix Setup

**Purpose**: Determines the correlation matrix to use for the
Cholesky-copula simulation step, from a user-supplied matrix,
auto-estimation, or independence. **Signature**:

``` r

configure_correlation_structure(simulation_params, properties, correlation_matrix = NULL,
                                 config, simulation_data = NULL)
```

**Parameters**: - `simulation_params` - Simulation parameters (post
fusion, if any). - `properties` - Property names (drives matrix
dimension/order; the possibly ILR-substituted `sim_properties` when
called from the pipeline). - `correlation_matrix` - Optional
user-supplied correlation matrix (not reordered: it must already be in
`properties` order). - `config` - Simulation configuration
(`config$monte_carlo$auto_correlation`, `correlation_fallback`). -
`simulation_data` - Optional raw per-horizon data frame, passed through
to
[`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md)
so genhz-stratified estimation can be used when a `genhz` column is
present.

**Returns**:
`list(matrix=, method=, properties=, validation=, statistics=)`, plus
`estimation_info = list(method=, n_obs=)` when the matrix was estimated.
`method` is one of `"user_provided"`, `"identity_fallback"` (invalid
user matrix), `"estimated_from_data"`, `"identity_estimation_failed"`
(currently unreachable: the estimator always reports `valid = TRUE`), or
`"identity_default"`. **Behavior**: If `correlation_matrix` is supplied,
validates it via
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
and uses it if valid (falls back to identity with a WARN otherwise).
Else if `auto_correlation` is `TRUE`, calls
[`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md).
Else uses the identity matrix (independent simulation). In all cases,
sets row/column names to `properties`, repairs positive-definiteness via
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
computes matrix statistics (`calculate_matrix_statistics()`:
eigenvalues, condition number over eigenvalues \> 1e-12, determinant),
and does a final
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
pass.

### 11. `estimate_property_correlations()` - Empirical Correlation Estimation

**Purpose**: Builds a real empirical correlation matrix from the
per-horizon fitted representative values (mean/mode per property,
including composition pseudo-properties), optionally stratified by
genetic horizon (`genhz`), with an opt-in KSSL reference-matrix
fallback. **Signature**:

``` r

estimate_property_correlations(simulation_params, properties, config, simulation_data = NULL)
```

**Parameters**: - `simulation_params` - Per-horizon parameter list. -
`properties` - Character vector of property names. - `config` -
Simulation configuration. - `simulation_data` - Optional raw per-horizon
data frame (same row order); its `genhz` column, if present, enables
genhz-stratified estimation (explicit `genhz` always takes precedence
over auto-derivation from `hzname`).

**Returns**:
`list(valid=, correlation_matrix=, info=list(method=, n_obs=))`; `valid`
is always `TRUE`. `info$method` is one of `"empirical_grouped"`,
`"kssl_fallback_grouped"`, `"empirical_grouped_kssl_blended"`,
`"empirical_pooled"`, `"global_fallback"` (identity), or
`"kssl_global_fallback"` (KSSL-pooled matrix). **Behavior**: Extracts
one representative value per horizon per property via an internal
`representative_value()` switch over distribution family (mode for
triangular, midpoint for uniform, mean for normal, `exp(mean)` for
lognormal, the Beta mean rescaled to `[lower, upper]`, and for
metalog/`linear_cdf` the fitted value at probability exactly 0.5, `NA`
when no knot sits at 0.5 - which is the case for a fused `linear_cdf`
posterior, so a raw-vector `observed_data` entry combined with
`auto_correlation = TRUE` leaves that property with no complete rows).
Assembles these into a data frame and delegates to
`core-distributions.R`‘s
[`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md)
with `min_group_n = 5`
([`Hmisc::rcorr()`](https://rdrr.io/pkg/Hmisc/man/rcorr.html) plus
positive-definiteness repair, needing more than 5 complete horizons per
group or pooled), grouped by `genhz` when available. When
`config$monte_carlo$correlation_fallback == "kssl_global"` (default
`"identity"`), a group that fails empirical estimation falls back to
`core-correlations.R`’s
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md)
for that group instead of being dropped, the global fallback becomes a
KSSL-pooled matrix, and `genhz` is auto-derived from `hzname` via
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
if not already present. Reorders the final matrix to guarantee it
exactly matches `properties`’ order for the downstream Cholesky step.

### 12. `setup_distributions()` - Distribution Configuration Assembly

**Purpose**: Validates and packages each horizon/property’s fitted
parameters into a distribution-config object, with fallback handling for
invalid fits. The result is reported as `$distribution_setup`; the draws
themselves are generated from `simulation_params`, not from this object.
**Signature**:

``` r

setup_distributions(simulation_params, properties, config)
```

**Parameters**: `simulation_params` - per-horizon parameter list;
`properties` - property names; `config` - simulation configuration
(`config$monte_carlo$distribution_type` as the label fallback).
**Returns**:
`list(distributions=, summary_stats=, validation_results=, configuration=)`,
where `distributions` is a per-horizon list of per-property configs from
`create_distribution_config()`/`create_fallback_distribution()`.
**Behavior**: For each horizon and property with existing parameters,
calls
[`validate_distribution_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_parameters.md)
(a thin wrapper over `core-distributions.R`’s
[`validate_fit_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_fit_parameters.md));
on success wraps it via `create_distribution_config()`
(`list(parameters, family, property_name, valid)`), on failure
substitutes a `create_fallback_distribution()` (+/-20% triangular,
`valid = FALSE`, `source = "fallback"`). Then computes
[`summarize_distributions()`](https://jjmaynard.github.io/soilSIM/reference/summarize_distributions.md)
(`total_distributions`, `valid_distributions`, `distribution_type`,
`family_counts`) and
[`validate_distribution_setup()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_setup.md)
(`valid_distributions`, `total_distributions`, `validity_rate`) over the
whole set.

### 13. `simulate_correlated_properties()` - Core Simulation Kernel

**Purpose**: The actual correlated-random-number-generation engine: for
every horizon, generates `n_realizations` correlated draws across
`properties` using a Gaussian (Cholesky) copula and each property’s
fitted quantile function. **Signature**:

``` r

simulate_correlated_properties(simulation_params, correlation_matrix, n_realizations, properties, config)
```

**Parameters**: - `simulation_params` - List containing simulation
parameters for each horizon. - `correlation_matrix` - Correlation matrix
for the properties (identity used if `NULL`). - `n_realizations` -
Number of realizations to generate. - `properties` - Character vector of
property names. - `config` - Configuration settings (used only for the
final finite-value check; each property’s `family` travels with its own
fitted `params`).

**Returns**: A `[horizon, property, realization]` numeric array
(dimnames `horizon` = 1..H, `property`, `realization` = 1..N).
**Behavior**: Initializes the result array; defaults/repairs the
correlation matrix
([`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
with a
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md)
check that falls back to identity on failure); Cholesky-decomposes it
once ([`chol()`](https://rdrr.io/r/base/chol.html)). Per horizon: draws
a fresh independent uniform matrix (`n_properties x n_realizations`),
transforms to standard normal (`qnorm`), applies the correlation
structure (`chol_matrix %*% normal_matrix`), transforms back to
correlated uniforms (`pnorm`), then for each property calls
`core-distributions.R`’s
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md)
with that property’s own resolved `family`/`fit`
(`config$monte_carlo$distribution_type` is only ever consulted upstream
as *their* fallback, never here) to get the final simulated values.
Missing per-property parameters yield `NA` for that property/horizon.
Reports progress via
[`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md)
and finishes with a `validate_simulated_array()` finite-rate check
(logged at DEBUG). Uses the global RNG.

### 14. `apply_simulation_constraints()` - Post-Simulation Constraints

**Purpose**: Applies range, sum-to-100 (composition), relationship
(ordering), and optional physical-plausibility constraints to the raw
simulated array. **Signature**:

``` r

apply_simulation_constraints(simulation_results, properties, config, composition_plan = NULL)
```

**Parameters**: - `simulation_results` - Array of simulation results
(already composition-restored, i.e. no ILR pseudo-properties). -
`properties` - Property names. - `config` - Configuration settings (only
`apply_physical_constraints` is consulted). - `composition_plan` -
Optional result of
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md);
when the texture group is active, its sum-to-100 constraint is already
exact by construction (via the ILR inverse in
[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)),
so
[`get_sum_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_sum_constraints.md)
skips re-rescaling it (which would distort the correlation structure ILR
exists to preserve).

**Returns**: The constrained array, with a `"constraint_summary"`
attribute (a list with any of `range_applied`, `sum_applied`,
`relationship_applied`, `physical_applied`, each
`list(adjustments = n)`). **Behavior**: Builds constraint rules via
`get_constraint_rules()`, then sequentially applies range, sum,
relationship, and (if enabled) physical constraints: -
`get_range_constraints()` / `apply_range_constraints_batch()`:
`sandtotal`/`claytotal`/`silttotal` in `[0, 100]`, `dbovendry` in
`[0.3, 3.0]`, `ph1to1h2o`/`phh2o` in `[2.5, 11.0]` (`pmax`/`pmin`
clamps). -
[`get_sum_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_sum_constraints.md)
/ `apply_sum_constraints()`: when the texture group is inactive and at
least two of sand/clay/silt are present, each (horizon, realization)
cell of those properties is rescaled proportionally to sum to 100
whenever its sum is positive and differs from 100 by more than 0.01 (the
recorded `tolerance = 5` is not used). -
`get_relationship_constraints()` / `apply_relationship_constraints()`:
`wfifteenbar <= wthirdbar` when both are present; violations clip
`wfifteenbar` down to `wthirdbar`. - `get_physical_constraints()` /
`apply_physical_constraints()` (only when
`apply_physical_constraints = TRUE`): clamps for properties not already
covered above: `partdensity` \[2, 3.2\], `cec7`/`cec82`/`ecec` \[0,
200\], `om` \[0, 100\], `oc` \[0, 60\], `rfv`/`fragvol` \[0, 95\],
`wthirdbar` \[0, 70\], `wfifteenbar` \[0, 60\], `awc` \[0, 0.5\].

### 15. `validate_simulation_output()` - Output Validation

**Purpose**: Validates the final constrained simulation array’s
dimensions and per-property statistical quality. **Signature**:

``` r

validate_simulation_output(simulation_results, properties, config)
```

**Parameters**: `simulation_results` - the constrained array;
`properties` - property names; `config` - configuration
(`min_success_rate`, `outlier_threshold`, `max_outlier_rate`).
**Returns**:
`list(valid=, success_rate=, property_validation=, quality_metrics=, issues=)`.
**Behavior**: First checks the array has 3 dimensions and the expected
property count (fails fast otherwise). For each property, calls
`analyze_property_simulation_quality()` (`finite_values`,
`total_values`, `success_rate`, `mean_value`, `sd_value`, `range`) and
flags a low success rate; runs
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md)
(IQR method) and flags a high outlier rate (guarding against `NaN`
outlier rates - e.g. a property missing from every horizon - with an
[`is.finite()`](https://rdrr.io/r/base/is.finite.html) check). Computes
[`calculate_simulation_quality_metrics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_simulation_quality_metrics.md)
(per-property `finite_rate`/`outlier_rate`, `overall_finite_rate`,
`overall_outlier_rate`,
`overall_quality = clamp(finite - outlier, 0, 1)`), an overall
`success_rate` across all properties/horizons/realizations, and sets
`valid = FALSE` if that overall rate falls below `min_success_rate`.

### 16. `simulate_monte_carlo()` - Master Pipeline (exported)

**Purpose**: The top-level, end-to-end orchestrator: validates inputs
and config, prepares data and parameters, optionally fuses observed
data, configures correlation and distributions, runs the simulation
(sequential or parallel), restores compositional properties, applies
constraints, validates output, and compiles diagnostics/quality
assessment. **Signature**:

``` r

simulate_monte_carlo(soil_data,
                     properties,
                     correlation_matrix = NULL,
                     n_realizations = 1000,
                     simulation_config = list(),
                     validate_inputs = TRUE,
                     parallel = FALSE,
                     seed = NULL,
                     observed_data = NULL,
                     observed_data_by_mukey = NULL,
                     verbose = getOption("ssurgo.verbose", FALSE))
```

**Parameters**: - `soil_data` - Data frame with soil property data (must
have `_l`/`_r`/`_h` columns per property, plus `cokey`; optional
`hzdepb_r`, `hzname`, `genhz`, `unsuitable_horizon`, `mukey`). -
`properties` - Character vector of properties to simulate. -
`correlation_matrix` - Optional correlation matrix for the properties,
in `properties` order; if an explicit user-supplied matrix collides with
an active composition group (a 3-variable raw sub-block has no
principled remap onto a 2-variable ILR pair), the affected group falls
back to independent per-property simulation with a logged WARN
(auto-estimation has no such problem, since it computes its matrix from
`sim_properties` directly). - `n_realizations` - Integer, number of
Monte Carlo realizations (default `1000`). - `simulation_config` - List
of overrides for
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md),
flat or nested under `monte_carlo` (see
[`normalize_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/normalize_monte_carlo_config.md)). -
`validate_inputs` - Logical, whether to run
[`validate_monte_carlo_inputs()`](https://jjmaynard.github.io/soilSIM/reference/validate_monte_carlo_inputs.md)
(default `TRUE`). - `parallel` - Logical, whether to use parallel
processing; only takes effect when `n_realizations` exceeds
`config$monte_carlo$parallel_threshold` (default `FALSE`, threshold
1000). - `seed` - Integer or `NULL`; when supplied, `set.seed(seed)`
seeds the global RNG (not restored afterwards). The parallel path uses
`future`’s parallel-safe RNG streams, so its output is not numerically
identical to the sequential path for the same seed. - `observed_data` -
Optional named list keyed by property name (plus, for the texture group,
`claytotal`/`sandtotal`/`silttotal` supplied together) providing a
Bayesian-updating likelihood to fuse against each property’s
SSURGO-derived prior before simulating - see
[`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md).
`NULL` (default) skips fusion entirely. - `observed_data_by_mukey` -
Optional named list keyed by `mukey`, each element an
`observed_data`-shaped list, fusing each horizon against its own map
unit’s likelihood; requires a `mukey` column in `soil_data`; supplying
both `observed_data` and `observed_data_by_mukey` is an immediate
error. - `verbose` - Temporarily raises the log level to INFO for this
call.

**Returns**: An object of class `soilSIM_simulation` (a list with
`print`/`summary`/`as.data.frame` methods, built by
[`new_soilSIM_simulation()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_simulation.md))
with elements `simulation_data` (final constrained
`[horizon, property, realization]` array dimnamed over the caller-facing
`properties`, with a `constraint_summary` attribute), `original_data`
(the filtered pre-simulation data frame), `parameters` (per-horizon
fitted parameters), `correlation_structure`, `distribution_setup`,
`validation` (`input_validation` - `NULL` when
`validate_inputs = FALSE`, `property_validation`, `output_validation`),
`diagnostics`, `quality_assessment`, and `metadata` (properties,
n_realizations, n_horizons, max_depth, processing_time, parallel (as
requested), seed, timestamp, config_used, success_rate). **Behavior**:
See the numbered pipeline steps in “Internal Connections” below - this
function is a straight-line orchestration of essentially every other
function in this file, in a fixed step order (numbered 1 through 11 in
the source’s own logging), with two special orderings worth noting: (a)
an explicit user `correlation_matrix` colliding with an active
composition group causes
`composition_plan`/`sim_properties`/`simulation_params` to be recomputed
with that group forced inactive; (b)
[`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)
runs deliberately *after* that recompute (not immediately after
parameter extraction), since the recompute replaces `simulation_params`
wholesale and would otherwise silently discard fused posteriors.
Property validation
([`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md))
errors are handled with `config$monte_carlo$error_recovery_action`
(default `"warn"`), while an invalid configuration always stops.

### Other internal helpers

- `simulate_component_compositions_batch(component_data, n_realizations = 1000, config = NULL)` -
  A separate, self-contained pipeline (not called by
  [`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
  or anything else in the package) for simulating SSURGO *component*
  percent composition (`comppct_l/_r/_h`), independent of the
  horizon-property engine above. Validates via
  [`validate_component_data()`](https://jjmaynard.github.io/soilSIM/reference/validate_component_data.md)
  (non-empty data frame with a non-all-`NA` `comppct_r`), extracts
  per-component min/mode/max via
  [`extract_component_parameters()`](https://jjmaynard.github.io/soilSIM/reference/extract_component_parameters.md)
  (filling missing `comppct_l`/`comppct_h` from
  `comppct_r -/+ RANGE_FALLBACK_HALFWIDTH`, i.e. 2; a row without
  `comppct_r` gets `0/10/20`), draws values via
  `generate_component_values()` (currently a uniform `runif(min, max)`
  placeholder, not family-aware), normalizes each realization to sum to
  100 via `normalize_component_realizations()` (`method` ignored, always
  proportional), optionally clamps via
  [`apply_composition_constraints()`](https://jjmaynard.github.io/soilSIM/reference/apply_composition_constraints.md)
  (`config$monte_carlo$composition_constraints$min/max`), and scores
  fidelity via
  [`assess_component_quality()`](https://jjmaynard.github.io/soilSIM/reference/assess_component_quality.md)
  (`overall_quality = max(0, 1 - mean relative error)` of simulated mean
  vs. original `comppct_r`). Returns
  `list(realizations=, component_data=, n_realizations=, n_components=, quality_metrics=, validation=, constraints_applied=, metadata=)`
  (`realizations` is `n_realizations x n_components`).
- `run_sequential_simulation(simulation_params, distribution_setup, correlation_config, n_realizations, properties, config)` -
  direct passthrough to
  `simulate_correlated_properties(simulation_params, correlation_config$matrix, ...)`;
  `distribution_setup` is unused.
- `run_parallel_simulation(...)` (same signature) - splits
  `n_realizations` into near-equal contiguous chunks (worker count
  `config$monte_carlo$n_cores`, default `parallel::detectCores() - 1`,
  capped at `n_realizations`), runs
  [`simulate_correlated_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_properties.md)
  once per chunk through
  [`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
  (`parallel.R`; `future::plan(multisession)` +
  [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
  with `future.seed = TRUE`; workers need an installed and attached
  soilSIM), and concatenates the per-chunk arrays along the realization
  dimension. One worker, or any dispatch failure (logged as a warning),
  runs the sequential path instead. `distribution_setup` is unused.
- `calculate_matrix_statistics(matrix)` -
  `list(eigenvalues, condition_number, determinant)`.
- `get_constraint_rules(properties, config, composition_plan)` and the
  `get_range_constraints()`/[`get_sum_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_sum_constraints.md)/`get_relationship_constraints()`/`get_physical_constraints()`
  builders plus the
  `apply_range_constraints_batch()`/`apply_sum_constraints()`/`apply_relationship_constraints()`/`apply_physical_constraints()`
  appliers (each `(results, constraints, properties)` -\>
  `list(data=, summary=list(adjustments=))`) - internal building blocks
  of
  [`apply_simulation_constraints()`](https://jjmaynard.github.io/soilSIM/reference/apply_simulation_constraints.md),
  described inline above.
- `check_data_sufficiency(soil_data, properties, config)` -\>
  `list(sufficient, message, details)` and
  `check_property_data_availability(soil_data, properties, config)` -\>
  logical row mask - internal data-sufficiency checks feeding
  [`validate_monte_carlo_inputs()`](https://jjmaynard.github.io/soilSIM/reference/validate_monte_carlo_inputs.md)
  and
  [`prepare_simulation_data()`](https://jjmaynard.github.io/soilSIM/reference/prepare_simulation_data.md).
- `summarize_parameter_extraction(simulation_params, properties, n_horizons)`
  -\> per property `list(complete, estimated, missing, coverage_rate)`;
  `estimated` counts sources `"estimated"` and `"ilr_mc"`.
- `analyze_property_simulation_quality()`,
  [`calculate_simulation_quality_metrics()`](https://jjmaynard.github.io/soilSIM/reference/calculate_simulation_quality_metrics.md),
  `generate_simulation_diagnostics(original_data, simulation_results, properties, correlation_config, config)`,
  `assess_simulation_quality(simulation_results, diagnostics, output_validation, config)` -
  internal post-simulation reporting helpers building
  `output_validation$property_validation`, `diagnostics` (`per_property`
  sim/orig mean and SD, `correlation_method`, `n_properties`,
  `timestamp`), and the final `quality_assessment`
  (`overall_quality_score` = mean of the finite component scores
  `data_quality` = success rate, `constraint_satisfaction` = 1 -
  relative mean error, `statistical_consistency` = 1 - relative SD
  error; plus `recommendations`). The original-side statistics are read
  from a column named exactly like the property, so for SSURGO-shaped
  data that carries only `<prop>_l/_r/_h` they are `NA` and the overall
  score reduces to the success rate.
- [`validate_distribution_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_parameters.md),
  `create_distribution_config()`, `create_fallback_distribution()`,
  [`summarize_distributions()`](https://jjmaynard.github.io/soilSIM/reference/summarize_distributions.md),
  [`validate_distribution_setup()`](https://jjmaynard.github.io/soilSIM/reference/validate_distribution_setup.md),
  `validate_simulated_array(simulated_values, properties, config)` -
  internal building blocks for
  [`setup_distributions()`](https://jjmaynard.github.io/soilSIM/reference/setup_distributions.md)
  /
  [`simulate_correlated_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_correlated_properties.md).
- `merge_configurations_safe(base_config, new_config)` - a
  `tryCatch`-guarded wrapper around `config.R`’s
  [`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
  (returns `new_config` on error); used by
  [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md).

## Internal Connections

    simulate_monte_carlo()  [MASTER PIPELINE]
    ├── set_verbose_logging() / setup_logging()           [logging.R]      (if not already configured)
    ├── set.seed(seed)                                    (if seed supplied)
    ├── default_monte_carlo_config()
    │   ├── default_config("full")                        [config.R]
    │   └── merge_configurations_safe() -> merge_configurations()   [config.R]
    ├── normalize_monte_carlo_config()
    ├── merge_configurations()                            [config.R]
    ├── validate_monte_carlo_config()
    │   └── validate_parameters()                         [config.R]
    ├── Step 1: validate_monte_carlo_inputs()             (if validate_inputs)
    │   ├── validate_parameters()                         [config.R]
    │   ├── validate_data_quality()                       [utils.R]
    │   ├── validate_properties_with_synonyms()           [property-names.R]
    │   ├── validate_correlation_matrix()                 [core-distributions.R]
    │   └── check_data_sufficiency()
    ├── Step 2: validate_properties_with_synonyms()       [property-names.R]
    ├── Step 2.5: resolve_composition_groups()            [core-distributions.R]
    ├── Step 3: prepare_simulation_data()
    │   ├── is_unsuitable()                               [utils.R]
    │   ├── resolve_real_properties()
    │   └── check_property_data_availability()
    ├── Step 4: prepare_simulation_parameters()
    │   ├── extract_property_parameters()                 (ordinary properties)
    │   │   └── fit_percentile_triplet()                  [core-distributions.R]
    │   ├── estimate_ilr_moments_mc()                      [core-distributions.R]  (active composition groups)
    │   └── summarize_parameter_extraction()
    ├── [conditional] recompute composition_plan/sim_properties/simulation_params
    │   if an active group collides with a user-supplied correlation_matrix
    ├── Step 4.5: fuse_observed_data_into_priors()         (if observed_data / observed_data_by_mukey supplied)
    │   ├── as_lrh_triplet()
    │   ├── fuse_texture_group_from_triplets()             [core-fusion.R]  (texture group)
    │   └── fuse_one_property_prior()                      (ordinary properties)
    │       ├── quantile_from_fit()                        [core-distributions.R]
    │       ├── fuse_property()                            [core-fusion.R]
    │       ├── fuse_normal_normal()                       [core-fusion.R]
    │       ├── convert_normal_to_lognormal()              [core-fusion.R]
    │       └── fuse_beta() / convert_moments_to_beta() / convert_beta_to_moments()  [core-fusion.R]
    ├── Step 5: configure_correlation_structure()
    │   ├── validate_correlation_matrix()                  [core-distributions.R]  (user-provided path)
    │   ├── estimate_property_correlations()                (auto_correlation path)
    │   │   ├── estimate_correlation_matrix_robust()         [core-distributions.R]
    │   │   ├── build_kssl_fallback_matrix()                 [core-correlations.R]  (kssl_global fallback)
    │   │   └── classify_genhz()                             [core-correlations.R]  (kssl_global fallback)
    │   ├── ensure_positive_definite_matrix()               [core-distributions.R]
    │   └── calculate_matrix_statistics()
    ├── Step 6: setup_distributions()
    │   ├── validate_distribution_parameters()
    │   │   └── validate_fit_parameters()                   [core-distributions.R]
    │   ├── create_distribution_config() / create_fallback_distribution()
    │   ├── summarize_distributions()
    │   └── validate_distribution_setup()
    ├── Step 7: run_sequential_simulation() or run_parallel_simulation()
    │   ├── (parallel) run_parallel_lapply()                [parallel.R]  (future multisession, sequential fallback)
    │   └── simulate_correlated_properties()                [CORE KERNEL]
    │       ├── ensure_positive_definite_matrix()           [core-distributions.R]
    │       ├── validate_correlation_matrix()               [core-distributions.R]
    │       ├── quantile_from_fit()                         [core-distributions.R]
    │       ├── track_progress()                            [logging.R]
    │       └── validate_simulated_array()
    ├── Step 7.5: restore_composition_properties()          [core-distributions.R]  (ILR -> raw texture columns)
    ├── Step 8: apply_simulation_constraints()
    │   ├── get_constraint_rules() -> get_range/_sum/_relationship/_physical_constraints()
    │   └── apply_range_constraints_batch() / apply_sum_constraints() / apply_relationship_constraints() / apply_physical_constraints()
    ├── Step 9: validate_simulation_output()
    │   ├── analyze_property_simulation_quality()
    │   ├── detect_outliers()                               [utils.R]
    │   └── calculate_simulation_quality_metrics()
    ├── Step 10: generate_simulation_diagnostics()
    ├── Step 11: assess_simulation_quality()
    └── new_soilSIM_simulation()                            [classes.R]

Errors from validation and simulation are routed through
[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md)
(`logging.R`) with `config$monte_carlo$error_recovery_action` (an
invalid configuration or the mutually exclusive `observed_data`
arguments always stop).

## Dependencies

**From `core-distributions.R`** (percentile-triplet fitting, ILR
compositional machinery, correlation-matrix utilities):
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md),
[`quantile_from_fit()`](https://jjmaynard.github.io/soilSIM/reference/quantile_from_fit.md),
[`validate_fit_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_fit_parameters.md),
[`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md),
[`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md),
[`estimate_ilr_moments_mc()`](https://jjmaynard.github.io/soilSIM/reference/estimate_ilr_moments_mc.md),
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md),
[`validate_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/validate_correlation_matrix.md),
[`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md).

**From `core-fusion.R`** (only exercised when
`observed_data`/`observed_data_by_mukey` is supplied to
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)):
[`fuse_property()`](https://jjmaynard.github.io/soilSIM/reference/fuse_property.md),
[`fuse_texture_group_from_triplets()`](https://jjmaynard.github.io/soilSIM/reference/fuse_texture_group_from_triplets.md),
[`fuse_normal_normal()`](https://jjmaynard.github.io/soilSIM/reference/fuse_normal_normal.md),
[`convert_normal_to_lognormal()`](https://jjmaynard.github.io/soilSIM/reference/convert_normal_to_lognormal.md),
[`fuse_beta()`](https://jjmaynard.github.io/soilSIM/reference/fuse_beta.md),
[`convert_moments_to_beta()`](https://jjmaynard.github.io/soilSIM/reference/convert_moments_to_beta.md),
[`convert_beta_to_moments()`](https://jjmaynard.github.io/soilSIM/reference/convert_beta_to_moments.md).

**From `core-correlations.R`** (only exercised when
`config$monte_carlo$correlation_fallback == "kssl_global"`):
[`build_kssl_fallback_matrix()`](https://jjmaynard.github.io/soilSIM/reference/build_kssl_fallback_matrix.md),
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md).

**From `logging.R`**:
[`log_message()`](https://jjmaynard.github.io/soilSIM/reference/log_message.md),
[`handle_workflow_error()`](https://jjmaynard.github.io/soilSIM/reference/handle_workflow_error.md),
[`setup_logging()`](https://jjmaynard.github.io/soilSIM/reference/setup_logging.md),
[`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md),
[`track_progress()`](https://jjmaynard.github.io/soilSIM/reference/track_progress.md).
**From `config.R`**:
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`validate_parameters()`](https://jjmaynard.github.io/soilSIM/reference/validate_parameters.md),
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md).
**From `utils.R`**:
[`is_unsuitable()`](https://jjmaynard.github.io/soilSIM/reference/is_unsuitable.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md),
[`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md).
**From `property-names.R`**:
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md).
**From `parallel.R`**:
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md).
**From `classes.R`**:
[`new_soilSIM_simulation()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_simulation.md).
**From `constants.R`**: `DEFAULT_MAX_DEPTH_CM`,
`RANGE_FALLBACK_HALFWIDTH`.

**External packages**: base `stats` (`qnorm`, `pnorm`, `runif`, `chol`,
`sd`, `setNames`, etc.); `parallel` (`detectCores`) plus
`future`/`future.apply` (through
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md))
for the parallel path. `core-distributions.R`’s
[`estimate_correlation_matrix_robust()`](https://jjmaynard.github.io/soilSIM/reference/estimate_correlation_matrix_robust.md)
in turn depends on
[`Hmisc::rcorr()`](https://rdrr.io/pkg/Hmisc/man/rcorr.html) and
[`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html).

**Downstream consumers of this file’s output**: - **GP depth modeling &
multivariate adjustment** (`core-gp.R`) -
[`simulate_soil_properties()`](https://jjmaynard.github.io/soilSIM/reference/simulate_soil_properties.md)
calls
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
directly per cokey (choosing a single flat correlation matrix via
[`select_simulation_correlation_matrix()`](https://jjmaynard.github.io/soilSIM/reference/select_simulation_correlation_matrix.md)
from a genhz-keyed set), then flattens the resulting
`[horizon, property, realization]` array to long format
(`result$simulation_data`) for depth-trend and NRCS/local GP adjustment;
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md)
is also read there for the `vertical_correlation_*` keys. - **Statistics
& Diagnostics** (`diagnostics.R`) - consumes the simulation results for
quality-assessment reporting, depth-binned summaries, and
cross-property/cross-depth diagnostics.

## Data Flow In/Out

**In**: - `soil_data` - a data frame of SSURGO (or SSURGO-shaped)
horizon data with `cokey` and, per requested property, `_l`/`_r`/`_h`
percentile-triplet columns; optionally `hzdepb_r` (depth filtering),
`hzname` (unsuitability/genhz classification), `genhz` (explicit
genetic-horizon grouping for correlation estimation),
`unsuitable_horizon`, and `mukey` (for `observed_data_by_mukey`). -
`properties` - the property name vector to simulate (raw SSURGO names;
texture triplets are auto-detected as a composition group when all three
are requested). - Optional `correlation_matrix` (user-supplied,
dimensioned over `properties`) or auto-estimation via
`auto_correlation`/`correlation_fallback` config. - Optional
`observed_data` / `observed_data_by_mukey` - field/lab observations (raw
samples or parametric summaries) to Bayesian-fuse into the
SSURGO-derived priors. - `simulation_config` - flat or nested tuning
overrides (distribution families, depth cutoff, constraint toggles,
quality thresholds, parallelism, etc.).

**Out**: - `simulation_data` - the primary output: a
`[horizon, property, realization]` numeric array of constrained,
correlated Monte Carlo realizations, dimnamed over the caller-facing
`properties` (texture columns restored from ILR space and summing to
100, except horizons without a fully finite texture triplet, which are
`NA`). - Supporting metadata: `original_data` (filtered input),
`parameters` (fitted per-horizon distributions),
`correlation_structure`, `distribution_setup`, `validation`
(input/property/output), `diagnostics` (sim-vs-original mean/SD per
property), `quality_assessment` (overall + component quality scores),
and `metadata` (timing, counts, config, success rate).

## Known Limitations

- `generate_component_values()` (used by
  [`simulate_component_compositions_batch()`](https://jjmaynard.github.io/soilSIM/reference/simulate_component_compositions_batch.md))
  is a placeholder: it always draws from a `runif(min, max)`
  distribution regardless of the requested `distribution_type` - the
  component-composition pipeline is not yet family-aware in the way the
  main horizon-property pipeline is, and nothing in the package calls
  it.
- The `apply_range_constraints`, `apply_sum_constraints`,
  `apply_relationship_constraints`, `use_robust_methods`,
  `preserve_correlations`, and `minimum_observations` config entries are
  not read; only `apply_physical_constraints` gates a constraint set.
- [`setup_distributions()`](https://jjmaynard.github.io/soilSIM/reference/setup_distributions.md)
  output is report-only, and its invalid-fit fallback reads
  `params$mode`, a field the fit lists do not have, so a fallback entry
  carries no usable center value.
- Fused `linear_cdf` posteriors (raw-vector `observed_data`) have no
  knot at probability 0.5, so their representative value is `NA` in
  [`estimate_property_correlations()`](https://jjmaynard.github.io/soilSIM/reference/estimate_property_correlations.md);
  with `auto_correlation = TRUE` that leaves no complete rows and the
  estimator falls back to the identity/global matrix.
- The empirical correlation estimator uses one representative value per
  horizon, needs more than 5 complete horizons per group/pooled fit, and
  its `min_group_n` is not configurable.
- The large-`n_realizations` warning in
  [`validate_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/validate_monte_carlo_config.md)
  is dormant (no default `parallel` config key).
- Texture for a horizon is `NA` when any of its sand/silt/clay triplets
  is not fully finite (e.g. organic horizons), while the horizon’s other
  properties still simulate.

## Usage Example

``` r

mc_results <- simulate_monte_carlo(
  soil_data = soil_data,                 # data frame with cokey + _l/_r/_h columns
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry"),
  n_realizations = 5000,
  simulation_config = list(               # flat shape is auto-normalized
    max_depth = 200,
    auto_correlation = TRUE,
    correlation_fallback = "kssl_global",
    # closed-form fusion needs a normal/lognormal/beta prior family
    property_distributions = list(dbovendry = list(family = "normal"))
  ),
  parallel = TRUE,                        # used because 5000 > parallel_threshold (1000)
  seed = 12345,
  observed_data = list(
    dbovendry = list(mean = 1.35, sd = 0.08)   # lab-measured bulk density prior update
  )
)

# [horizon, property, realization] array of correlated realizations
str(mc_results$simulation_data)
mc_results$metadata$success_rate
mc_results$quality_assessment$overall_quality_score
```
