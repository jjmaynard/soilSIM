# Generate Monte Carlo Realizations of Soil Properties

Master pipeline: validates inputs and configuration, fits a distribution
to each horizon's `_l/_r/_h` triplet per property, optionally fuses
observed data into those priors, builds the property correlation
structure, draws correlated realizations (Gaussian copula), restores the
texture composition, applies range/sum/relationship constraints, and
returns the simulated array with validation, diagnostics, and quality
assessment. Horizons are simulated independently of one another
(correlation is between properties within a horizon).

## Usage

``` r
simulate_monte_carlo(
  soil_data,
  properties,
  correlation_matrix = NULL,
  n_realizations = 1000,
  simulation_config = list(),
  validate_inputs = TRUE,
  parallel = FALSE,
  seed = NULL,
  observed_data = NULL,
  observed_data_by_mukey = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- soil_data:

  Data frame with soil property data: a `cokey` column and, per
  requested property `p`, `p_l`, `p_r`, `p_h` columns (optionally
  `hzdepb_r`, `hzname`, `genhz`, `unsuitable_horizon`, `mukey`). Rows
  are filtered to suitable horizons (not `unsuitable_horizon`,
  `hzdepb_r <= max_depth`, at least one non-missing `_r` value).

- properties:

  Character vector of properties to simulate

- correlation_matrix:

  Optional correlation matrix for `properties` (dimensions and order
  must match `properties`); `NULL` (default) uses the identity matrix
  unless `simulation_config` sets `auto_correlation = TRUE`.

- n_realizations:

  Integer, number of Monte Carlo realizations (default = 1000)

- simulation_config:

  List of overrides for
  [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md),
  either flat (`list(distribution_type = "normal", max_depth = 200)`) or
  nested under `monte_carlo`. Recognized `monte_carlo` keys are listed
  in
  [`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md).

- validate_inputs:

  Logical, whether to validate inputs (default = TRUE)

- parallel:

  Logical, whether to use parallel processing (default = FALSE). Used
  only when `n_realizations` exceeds
  `config$monte_carlo$parallel_threshold` (default 1000); the
  realizations are then split across `future` multisession workers,
  which requires soilSIM to be installed and attached.

- seed:

  Integer or `NULL`. If supplied, `set.seed(seed)` is called on the
  global RNG (not restored afterwards). The parallel path uses
  `future`'s parallel-safe RNG streams, so its results are not
  numerically identical to the sequential path for the same seed.

- observed_data:

  Optional named list keyed by property name (plus, for the texture
  group, `claytotal`/`sandtotal`/`silttotal` supplied together)
  providing a Bayesian-updating likelihood to fuse against each
  property's SSURGO-derived prior before simulating - see
  [`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md)
  for the accepted shapes and behavior. `NULL` (default) skips fusion
  entirely (prior-only simulation). Closed-form fusion requires the
  property's prior family to be `normal`, `lognormal`, or `beta` (set
  via `property_distributions`); other families skip fusion with a
  logged WARN.

- observed_data_by_mukey:

  Optional named list keyed by `mukey` code, each element an
  `observed_data`-shaped list, fusing each horizon against its own map
  unit's likelihood instead of one shared value - see
  [`fuse_observed_data_into_priors()`](https://jjmaynard.github.io/soilSIM/reference/fuse_observed_data_into_priors.md).
  Requires `soil_data` to carry a `mukey` column. Mutually exclusive
  with `observed_data`. Horizons whose `mukey` has no entry keep their
  unfused priors. `NULL` (default) applies no per-mukey fusion.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

An object of class `soilSIM_simulation` (a list; see
[`new_soilSIM_simulation()`](https://jjmaynard.github.io/soilSIM/reference/new_soilSIM_simulation.md))
with elements `simulation_data` (constrained
`[horizon, property, realization]` array dimnamed over `properties`,
with a `constraint_summary` attribute), `original_data` (the filtered
input rows), `parameters` (per-horizon, per-property
`list(family, fit, source)`), `correlation_structure`,
`distribution_setup`, `validation` (`input_validation`,
`property_validation`, `output_validation`), `diagnostics`,
`quality_assessment`, and `metadata` (`properties`, `n_realizations`,
`n_horizons`, `max_depth`, `processing_time`, `parallel`, `seed`,
`timestamp`, `config_used`, `success_rate`).

## Details

Texture (`sandtotal`/`silttotal`/`claytotal`, all three requested) is
simulated in ILR space so every realization sums to 100 exactly; a
horizon without a fully finite texture triplet gets `NA` texture but its
other properties still simulate. If a `correlation_matrix` is supplied
together with all three texture properties, texture is instead simulated
as independent raw properties (logged WARN).

## See also

Other monte-carlo:
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic simulation (texture is simulated jointly in ILR space)
mc_results <- simulate_monte_carlo(
  soil_data = soil_data,
  properties = c("sandtotal", "claytotal", "silttotal"),
  n_realizations = 1000
)

# Simulation with configuration overrides, estimated correlations, and a seed
mc_results <- simulate_monte_carlo(
  soil_data = soil_data,
  properties = c("sandtotal", "claytotal", "silttotal", "dbovendry"),
  n_realizations = 5000,
  simulation_config = list(
    max_depth = 200,
    distribution_type = "triangular",
    auto_correlation = TRUE
  ),
  parallel = TRUE,
  seed = 12345
)
} # }
```
