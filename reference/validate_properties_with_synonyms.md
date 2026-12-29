# Validate Properties with Synonyms

Validates requested property names against the SSURGO property synonym
table
([`.ssurgo_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/dot-ssurgo_property_synonyms.md)
in `R/utils.R`): a name is valid if it equals a known base name, its
`_r` form or a listed alias (e.g. `"clay"`, `"bulk_density"`, `"ph"`),
or matches after stripping an `_r`/`_l`/`_h` suffix. It only validates;
it does not translate a synonym into the canonical property name, so
callers that need canonical names (for example the SSURGO SQL query)
must still pass them.

## Usage

``` r
validate_properties_with_synonyms(
  properties,
  property_lookup = "ssurgo",
  strict_mode = TRUE,
  max_invalid_pct = 50,
  performance_threshold = 10
)
```

## Arguments

- properties:

  Vector of property names to validate

- property_lookup:

  Property lookup source (currently ignored)

- strict_mode:

  Accepted for interface compatibility (currently unused)

- max_invalid_pct:

  Maximum percentage of invalid properties allowed

- performance_threshold:

  Performance warning threshold

## Value

validation results with synonym matching

## Details

`property_lookup` is currently ignored (the SSURGO synonym table is
always used) and `strict_mode` is accepted but unused: the result is
invalid whenever the share of invalid names exceeds `max_invalid_pct`.
