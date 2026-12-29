# Diagnose Property Constraints

Range violations for the properties named in `criteria$property_ranges`
(matched by exact column name), texture sum-to-100 and rule-based
cross-property checks, and IQR-outlier anomalies.

## Usage

``` r
diagnose_property_constraints(
  simulation_data,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_data:

  Simulation data.

- criteria:

  Property constraint criteria; `NULL` uses
  [`get_default_property_constraints()`](https://jjmaynard.github.io/soilSIM/reference/get_default_property_constraints.md).
  The default range table uses non-SSURGO names (`clay_total`, `ph`,
  `bulk_density`, ...), so on `_r`-named data no range check matches.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `range_violations` (per property: `n_violations`,
`pct_violations`, `min_value`, `max_value`, `expected_range`,
`module8_validation`), `cross_property_violations`,
`distribution_anomalies`.
