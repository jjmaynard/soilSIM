# Diagnose Soil Science Realism

Runs four guarded checks on the final simulated data: property
range/cross-property constraints, surface vs. subsurface horizon
characteristics, pedological relationships and depth trends versus the
original data.

## Usage

``` r
diagnose_soil_science_realism(
  simulation_data,
  original_data = NULL,
  config = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_data:

  Final simulation data.

- original_data:

  Original SSURGO data for comparison (depth-trend check).

- config:

  Soil science configuration; `NULL` uses
  `default_config("soil_science")` (the full default configuration).
  Optional keys: `data_quality_thresholds`, `constraint_criteria`,
  `horizon_criteria`, `relationship_criteria`, `depth_trend_criteria`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `property_constraints`, `horizon_characteristics`,
`pedological_relationships`, `depth_trend_realism`, `data_quality`.
