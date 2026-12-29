# Canonical SSURGO Property Synonym Table

Single source of truth for SSURGO property names: a list keyed by the 18
canonical `_r`-suffixed column names (`claytotal_r`, `sandtotal_r`,
`silttotal_r`, `dbovendry_r`, `dbthirdbar_r`, `ph1to1h2o_r`, `cec7_r`,
`om_r`, `wthirdbar_r`, `wfifteenbar_r`, `awc_r`, `rfv_r`, `ksat_r`,
`ec_r`, `caco3_r`, `ecec_r`, `gypsum_r`, `sar_r`), each holding a
character vector of known aliases (short forms and the non-suffixed base
name). `get_default_property_mapping("ssurgo")`,
`default_property_synonyms("ssurgo")` and
[`validate_properties_with_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/validate_properties_with_synonyms.md)
all derive from this table.

## Usage

``` r
.ssurgo_property_synonyms()
```

## Value

Named list of character vectors.
