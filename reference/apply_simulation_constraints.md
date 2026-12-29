# Apply Simulation Constraints

Applies, in order, range clamps (sand/silt/clay 0-100, `dbovendry`
0.3-3.0, pH 2.5-11), proportional sum-to-100 rescaling for a texture
subset (skipped when the texture composition group is active), the
`wfifteenbar <= wthirdbar` ordering, and (only when
`config$monte_carlo$apply_physical_constraints` is `TRUE`) the wider
physical-limits clamps. Range, sum, and relationship constraints are
always applied; the
`apply_range_constraints`/`apply_sum_constraints`/`apply_relationship_constraints`
config entries are not consulted.

## Usage

``` r
apply_simulation_constraints(
  simulation_results,
  properties,
  config,
  composition_plan = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_results:

  Array of simulation results

- properties:

  Property names

- config:

  Configuration settings

- composition_plan:

  Optional result of
  [`resolve_composition_groups()`](https://jjmaynard.github.io/soilSIM/reference/resolve_composition_groups.md);
  when a group is active, its sum-to-100 constraint is already exact by
  construction (via
  [`restore_composition_properties()`](https://jjmaynard.github.io/soilSIM/reference/restore_composition_properties.md)'s
  ILR inverse), so
  [`get_sum_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_sum_constraints.md)
  skips it rather than re-rescaling.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

The constrained array, with a `constraint_summary` attribute (a list
with any of `range_applied`, `sum_applied`, `relationship_applied`,
`physical_applied`, each `list(adjustments = n)`).
