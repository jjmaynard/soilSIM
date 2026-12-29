# Write an Organic Estimate Without Replacing Reported Low/High Values

Fills `_l`/`_h` only where they are missing, keeps the estimated `_r`
inside any reported bound, and keeps a filled bound on the correct side
of `_r`.

## Usage

``` r
.fill_organic_triplet(df, idx, property_name, r, l, h)
```

## Arguments

- df:

  Data frame.

- idx:

  Row indices to fill.

- property_name:

  Property name.

- r, l, h:

  Estimates, each of length 1 or `length(idx)`.

## Value

`df` with the triplet filled.
