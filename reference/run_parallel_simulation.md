# Run Monte Carlo simulation across multiple worker processes

simulate_correlated_properties() generates all n_realizations for every
horizon in one call, with no state carried across horizons or
realizations, so it can safely be called once per worker with a smaller
n_realizations chunk and the resulting arrays concatenated along the
realization dimension. Dispatch goes through
[`run_parallel_lapply()`](https://jjmaynard.github.io/soilSIM/reference/run_parallel_lapply.md)
(`future` multisession workers, `future_seed = TRUE`); the worker count
is `config$monte_carlo$n_cores` (default `parallel::detectCores() - 1`),
capped at `n_realizations`, and one worker or a dispatch failure runs
sequentially instead.

## Usage

``` r
run_parallel_simulation(
  simulation_params,
  distribution_setup,
  correlation_config,
  n_realizations,
  properties,
  config
)
```

## Arguments

- simulation_params:

  List of per-horizon parameter lists.

- distribution_setup:

  Unused; kept for interface compatibility with
  `run_sequential_simulation()`.

- correlation_config:

  Result of
  [`configure_correlation_structure()`](https://jjmaynard.github.io/soilSIM/reference/configure_correlation_structure.md).

- n_realizations:

  Number of realizations to generate.

- properties:

  Character vector of property names.

- config:

  Simulation configuration.

## Value

Same shape as simulate_correlated_properties(): an array dimensioned
horizon by property by realization.
