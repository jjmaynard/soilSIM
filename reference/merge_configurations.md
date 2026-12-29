# Merge Configurations

Merges user configuration with default configuration.

## Usage

``` r
merge_configurations(default_config, user_config, deep_merge = TRUE)
```

## Arguments

- default_config:

  Default configuration list

- user_config:

  User-provided configuration list (`NULL` returns `default_config`)

- deep_merge:

  If `TRUE` (default), nested lists present on both sides are merged
  recursively and any other user value replaces the default; if `FALSE`,
  each top-level user entry replaces the default entry wholesale.

## Value

Merged configuration list
