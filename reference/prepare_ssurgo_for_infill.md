# Create Infill-Compatible Dataset

Builds the combined processed data set consumed by the infilling
functions. Starts from `raw_data` (not from the separately processed
horizon/component views): flags unsuitable horizons, cleans each known
property column with `outlier_policy = "soil_aware"`, guarantees
essential columns, keeps rows with `hzdepb_r <= max_depth` (or `NA`;
`options$max_depth`, which defaults to `DEFAULT_MAX_DEPTH_CM`) and sorts
by `cokey`, `hzdept_r`.

## Usage

``` r
prepare_ssurgo_for_infill(
  raw_data,
  horizon_processing,
  component_processing,
  options,
  verbose = FALSE
)
```

## Arguments

- raw_data:

  Original raw data

- horizon_processing:

  Horizon processing results (currently unused; kept for the caller's
  statistics)

- component_processing:

  Component processing results (currently unused)

- options:

  Processing options

- verbose:

  Logical; provide progress messages

## Value

Data frame ready for
[`process_soil_properties_comprehensive()`](https://jjmaynard.github.io/soilSIM/reference/process_soil_properties_comprehensive.md)
