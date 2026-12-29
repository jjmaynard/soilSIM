# Safe Configuration Merging

Wraps
[`merge_configurations()`](https://jjmaynard.github.io/soilSIM/reference/merge_configurations.md)
(`config.R`) in a `tryCatch`; on error the override configuration is
returned unchanged. Used by
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md).

## Usage

``` r
merge_configurations_safe(base_config, new_config)
```

## Arguments

- base_config:

  Default/base configuration list.

- new_config:

  User-supplied override configuration list.

## Value

The merged configuration list.
