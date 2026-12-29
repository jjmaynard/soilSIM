# Simulation-Column to NRCS-Model Property Mapping

Hard-coded lookup from simulation property names to the property whose
regional GP model supplies the depth trend:
`sandtotal`/`sand_total`/`silttotal`/`silt_total` -\> `sand_pct`,
`claytotal`/`clay_total`/`bulk_density_third_bar`/`db` -\> `clay_pct`,
`ph` -\> `pH`,
`cec`/`soc`/`om`/`water_retention_third_bar`/`water_retention_15_bar`
-\> `organic_matter`. Properties not listed (e.g. `dbovendry`,
`wthirdbar`, `rfv`) receive no NRCS adjustment.

## Usage

``` r
get_nrcs_property_mapping()
```

## Value

Named list of NRCS property names.
