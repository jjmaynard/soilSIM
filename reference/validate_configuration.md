# Validate a Configuration List

Structural check used by
[`load_configuration()`](https://jjmaynard.github.io/soilSIM/reference/load_configuration.md).
Requires the sections `data_processing` and `validation`;
`data_processing$max_depth` must be a positive number,
`data_processing$missing_value_strategy` one of `"remove"`,
`"interpolate"`, `"mean"`, `"median"`, `"forward_fill"`;
`monte_carlo$n_simulations` at least 1; `monte_carlo$confidence_level`
strictly between 0 and 1; `logging$log_level` one of `"DEBUG"`,
`"INFO"`, `"WARN"`, `"ERROR"`.

## Usage

``` r
validate_configuration(config)
```

## Arguments

- config:

  Configuration list (for example from
  [`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md)).

## Value

List with `valid` (logical) and `errors` (character vector).
