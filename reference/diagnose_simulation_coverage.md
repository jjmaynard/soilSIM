# Diagnose Simulation Coverage

Checks, per numeric property, how well the simulated values cover the
original data's range and whether their own spread and outlier share are
adequate, plus how many rows each `cokey` group has.

## Usage

``` r
diagnose_simulation_coverage(
  simulation_data,
  original_data,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_data:

  Simulation results (long data frame).

- original_data:

  Original data for comparison (may be `NULL`).

- criteria:

  Coverage criteria; default `min_coverage_percentile = 0.95` (unused),
  `max_extrapolation_factor = 1.2`, `min_samples_per_group = 10`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `parameter_space_coverage`, `distributional_coverage`,
`group_representation`.
