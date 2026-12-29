# Diagnose Within-Depth Correlations

Bins `hzdept_r`, computes a Pearson correlation matrix per bin with
enough rows, and measures how stable the pairwise correlations are
across bins.

## Usage

``` r
diagnose_within_depth_correlations(
  simulation_data,
  criteria = NULL,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- simulation_data:

  Simulation data with `hzdept_r`.

- criteria:

  Depth criteria; default `depth_bins = c(0, 15, 30, 60, 100, 200)`,
  `min_samples_per_bin = 20`.

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level progress messages print for the duration of this call
  (default `FALSE` - quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

List with `depth_bin_correlations` (per bin: matrix, `n_observations`,
`mean_absolute_correlation`, `correlation_quality`),
`correlation_stability` and `depth_trend_correlations` (never
populated).
