# Thickness-Weighted Mean of Simulated Properties over a Depth Window

For each replicate (a unique combination of `replicate_cols`), averages
every property column across that replicate's horizons, weighted by how
much of each horizon's thickness overlaps `[top_depth, bottom_depth]`.
Horizons with zero overlap contribute nothing.

## Usage

``` r
aggregate_depth_window_by_replicate(
  sim_long,
  top_depth,
  bottom_depth,
  property_cols,
  replicate_cols = c("mukey", "cokey", "simulation_number")
)
```

## Arguments

- sim_long:

  Long-format simulated data with `hzdept_r`/`hzdepb_r` and
  `replicate_cols`.

- top_depth, bottom_depth:

  Numeric depth window bounds in cm, measured from the true ground
  surface (depth 0) - including any organic (O) horizon material present
  there, not from the top of the mineral soil. A profile with e.g. a 30
  cm-thick O horizon over mineral soil has that O horizon at `[0, 30]`
  and its mineral horizon starting at `hzdept_r = 30`; a `[0, 5]` query
  returns the organic horizon's own properties, not the underlying
  mineral horizon's.

- property_cols:

  Character vector of property columns to aggregate.

- replicate_cols:

  Columns identifying one replicate (default
  `c("mukey", "cokey", "simulation_number")`).

## Value

One row per replicate that has any horizon overlapping the window, with
`top`/`bottom` set to the requested window and each property column
replaced by its overlap-weighted mean
(`stats::weighted.mean(na.rm = TRUE)` over that replicate's overlapping
horizons). Replicates with no overlap produce no row; if nothing
overlaps, a zero-row slice of `sim_long`.
