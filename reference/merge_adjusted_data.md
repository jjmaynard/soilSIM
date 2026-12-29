# Merge Adjusted Values Back into a Cokey's Simulation Rows

Writes the adjusted property values from a long-format `adjusted_data`
(as produced by
[`convert_to_long_format()`](https://jjmaynard.github.io/soilSIM/reference/convert_to_long_format.md))
into a copy of `cokey_data`.

## Usage

``` r
merge_adjusted_data(cokey_data, adjusted_data, available_properties)
```

## Arguments

- cokey_data:

  Original long-format simulation data for one cokey.

- adjusted_data:

  Long-format adjusted values with `hzdept_r`, `simulation_number` and
  property columns.

- available_properties:

  Property columns to copy over.

## Value

`cokey_data` with the matched property values replaced.

## Behavior

A row of `adjusted_data` updates `result_data` only when its
(`hzdept_r`, `simulation_number`) key matches **exactly one**
`result_data` row (zero or multiple matches are skipped, not an error)
and its own value for that property is non-`NA`. When multiple
`adjusted_data` rows share a key, the assignment applies them in order
and the last one wins. This is done with a single vectorized key match
rather than a per-row table scan.
