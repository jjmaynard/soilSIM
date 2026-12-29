# Structural Test: Is the Horizon Designated Organic (O)?

Vectorized test of the horizon designation only (no composition). A
horizon is organic when `desgnmaster` (if the column exists) equals
`"O"`, or when the upper-cased, trimmed horizon name matches
`(^|[0-9]+)O` (a name that starts with `O`, or has `O` directly after a
leading numeric prefix: `Oi`, `Oa`, `2Oe`, `Om`).

## Usage

``` r
.is_organic_designated_vec(data, hzname_col = "hzname")
```

## Arguments

- data:

  Data frame of horizons.

- hzname_col:

  Column holding horizon designations (default `"hzname"`). If absent,
  every element of the result is `FALSE`.

## Value

Logical vector, length `nrow(data)`.
