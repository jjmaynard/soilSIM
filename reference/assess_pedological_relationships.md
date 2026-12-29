# Assess Pedological Relationships

Checks the direction of two well-established relationships when the
columns are present: clay content positively associated with CEC
(`claytotal`, `cec7`) and organic matter negatively associated with
depth (`om`, `hzdept_r`), plus the texture sum (`sandtotal`,
`claytotal`, `silttotal`). Column names have no `_r` suffix (except
`hzdept_r`), so SSURGO `_r`-named data yields `NA`.

## Usage

``` r
assess_pedological_relationships(simulation_data, criteria)
```

## Arguments

- simulation_data:

  Simulation data.

- criteria:

  Unused.

## Value

List with `texture_relationship_quality` (fraction of rows with
sand+clay+silt within 5 of 100), `chemical_relationship_quality`
(rescaled clay-CEC correlation), `physical_relationship_quality`
(rescaled OM-depth correlation) - each `NA` when the needed properties
are absent.
