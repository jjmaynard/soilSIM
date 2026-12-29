# Infill Missing Distinctness Values for Horizons

Fills in missing `distinctness` values for common horizon names (O, A,
E, B, C, Cr, R) based on typical boundary characteristics observed in
the field. The default is looked up by the row's generalized horizon
(`genhz`, derived with
[`classify_genhz()`](https://jjmaynard.github.io/soilSIM/reference/classify_genhz.md)
when absent) first, then by its `hzname`; anything matching neither
stays `NA`.

## Usage

``` r
infill_missing_distinctness(horizon_data)
```

## Arguments

- horizon_data:

  A data frame containing horizon data. It must include `hzname` and
  `distinctness` columns.

## Value

`horizon_data` (with a `genhz` column added if it was absent) and
missing `distinctness` values infilled based on the generalized horizon
group or horizon name.

## Details

### Default Boundary Distinctness Assignments:

- **O Horizons (Organic Layers):** diffuse

- **A Horizons (Topsoil):** clear

- **E Horizons (Eluvial):** clear

- **B Horizons (Subsoil):** gradual

- **C Horizons (Parent Material):** gradual

- **Cr Horizons (Weathered Bedrock):** gradual

- **R Horizons (Bedrock):** abrupt
