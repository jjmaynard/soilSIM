# Detect Property Columns in Simulation Data

Intersects the data's column names with
`predefined_properties("laboratory")` plus a hard-coded list of
simulation column names (`sandtotal`, `claytotal`, `silttotal`,
`dbovendry`, `wthirdbar`, `wfifteenbar`, `ph`, `cec`, `om`, `soc`,
`rfv`, ...).

## Usage

``` r
detect_simulation_properties(simulation_data)
```

## Arguments

- simulation_data:

  Long-format simulation data.

## Value

Character vector of detected property columns.
