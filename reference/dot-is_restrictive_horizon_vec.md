# Structural Test: Is the Horizon a Restrictive Layer?

Vectorized test of the horizon designation only. A horizon is
restrictive when `desgnmaster` (if the column exists) equals `"R"`; or
the trimmed name is bedrock (`(^|[0-9]+)R$`, any case) or matches
`(^|[0-9]+)(Cr|Cd)` or a fragipan suffix (a lower-case `x` after `A`,
`B`, `C` or `E`, e.g. `Bx`, `Btx`, `E/Bx`, `Cx`) in its original case;
or the name contains one of the whole words `fragipan`, `duripan`,
`petrocalcic`, `petrogypsic`, `cemented`, `indurated`
(case-insensitive); or the name has more than one character and ends in
a lower-case `m` (cemented; the upper-case `M` master layer, e.g. `2M`,
is not matched).

## Usage

``` r
.is_restrictive_horizon_vec(data, hzname_col = "hzname")
```

## Arguments

- data:

  Data frame of horizons.

- hzname_col:

  Column holding horizon designations (default `"hzname"`). If absent,
  every element of the result is `FALSE`.

## Value

Logical vector, length `nrow(data)`.
