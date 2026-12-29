# Detect Distribution Anomalies

Runs IQR-based outlier detection
([`detect_outliers()`](https://jjmaynard.github.io/soilSIM/reference/detect_outliers.md))
across `simulation_data`'s numeric property columns (excluding
`simulation_number`, `hzdept_r`, `hzdepb_r`).

## Usage

``` r
detect_distribution_anomalies(simulation_data, distribution_checks)
```

## Arguments

- simulation_data:

  Simulation data.

- distribution_checks:

  Unused (reserved for per-property checks).

## Value

List with `anomalies_detected` (count), `anomaly_types`,
`anomaly_severity` ("none", "minor" below 5% of rows, "major").
