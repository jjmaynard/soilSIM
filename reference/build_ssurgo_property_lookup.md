# Create SSURGO Property Lookup Table

Builds the property lookup that
[`execute_ssurgo_query_working()`](https://jjmaynard.github.io/soilSIM/reference/execute_ssurgo_query_working.md)
pastes into its SQL `SELECT`: one row per supported property, giving the
SDA column expression for the low, representative and high value.
Rock-fragment volume (`rfv`) is backed by the `chfrags` child table
(`chf.fragvol_l/r/h AS rfv_l/r/h`); every other property is a plain
`chorizon` column.

## Usage

``` r
build_ssurgo_property_lookup()
```

## Value

Data frame with 15 rows and columns `Property`, `SSURGO_Label_Low`,
`SSURGO_Label_Rep`, `SSURGO_Label_High` (rows: `sandtotal`, `claytotal`,
`silttotal`, `dbovendry`, `ph1to1h2o`, `cec7`, `om`, `wthirdbar`,
`wfifteenbar`, `caco3`, `ec`, `ecec`, `gypsum`, `sar`, `rfv`).
