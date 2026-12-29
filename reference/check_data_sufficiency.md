# Check Data Sufficiency

A property counts as sufficient when at least
`config$monte_carlo$min_data_points` (default 5) finite `_r` values
exist; the data are sufficient overall when at least
`max(1, floor(0.5 * length(properties)))` properties are.

## Usage

``` r
check_data_sufficiency(soil_data, properties, config)
```

## Arguments

- soil_data:

  Input soil data

- properties:

  Properties to check

- config:

  Configuration object

## Value

`list(sufficient, message, details)`
