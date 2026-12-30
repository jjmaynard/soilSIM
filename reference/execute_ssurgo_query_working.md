# Execute SSURGO Query

Builds and submits the SDA SQL query: `mapunit` INNER JOIN `component`
INNER JOIN `chorizon`, LEFT JOIN `chfrags` (only when `rfv` is
requested: `chf.chfragskey` and the `fragvol_*` values) and, when
`include_restrictions = TRUE`, LEFT JOIN `corestrictions` and, through
the representative `chtexturegrp` record, `chtexture`. The
`texcl`/`lieutex` values of a layered horizon are joined with `"; "`.
Where a component has several restriction records, each horizon keeps
one: a restrictive kind first, then the shallowest. Components without
any `chorizon` row are dropped by the INNER JOIN (see
[`fetch_ssurgo_all_components_working()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_all_components_working.md)).
`properties` are matched exactly against `ssurgo_lookup$Property`.

## Usage

``` r
execute_ssurgo_query_working(
  mukey_list,
  properties,
  ssurgo_lookup,
  include_restrictions = TRUE,
  verbose = FALSE
)
```

## Arguments

- mukey_list:

  Vector of map unit keys

- properties:

  Vector of properties to retrieve

- ssurgo_lookup:

  Property lookup table

- include_restrictions:

  Logical; include restriction data

- verbose:

  Logical; provide progress messages

## Value

Data frame of raw query rows (one per horizon x fragment record), or an
empty data frame when nothing is returned.
