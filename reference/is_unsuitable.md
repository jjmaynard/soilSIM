# Identify Unsuitable Horizons

Flags horizons that should be excluded from soil property modeling,
based on the horizon designation and, when present, restriction columns.
This is the single centralized flag used by every SSURGO stage
(acquisition, processing, infilling) and by the GP/Monte Carlo engines.

## Usage

``` r
is_unsuitable(
  data,
  hzname_col = "hzname",
  strict_mode = TRUE,
  custom_exclusions = NULL,
  exclude_organic = FALSE,
  verbose = getOption("ssurgo.verbose", FALSE)
)
```

## Arguments

- data:

  Soil horizon data frame (one row per horizon).

- hzname_col:

  Column name containing horizon designations (default `"hzname"`).

- strict_mode:

  Whether to also apply the strict depth and transitional-horizon rules
  (default `TRUE`).

- custom_exclusions:

  Optional character vector of additional regular expressions; a horizon
  whose name matches any of them is flagged.

- exclude_organic:

  When `FALSE` (default), organic (O) horizons are flagged unsuitable by
  the same rule as restrictive layers. When `TRUE`, organic horizons are
  NOT flagged (restrictive layers still are): organic material is real
  soil material, and the SSURGO infill pipeline passes `TRUE` so it can
  estimate organic-appropriate properties for these horizons instead of
  excluding them. See
  [`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md).

- verbose:

  Logical; if `TRUE`, temporarily raises the package's log level so
  `INFO`-level messages print for the duration of this call (default
  `getOption("ssurgo.verbose", FALSE)`, i.e. quiet). See
  [`set_verbose_logging()`](https://jjmaynard.github.io/soilSIM/reference/set_verbose_logging.md).

## Value

Logical vector, `length == nrow(data)`; `TRUE` marks an unsuitable
horizon.

## Details

Rules, OR-combined (a horizon is unsuitable if any applies):

1.  Restrictive layers: `desgnmaster == "R"`, bedrock names (`R`, `2R`),
    and the descriptor words `fragipan`, `duripan`, `petrocalcic`,
    `petrogypsic`, `cemented`, `indurated`; `Cr`, `Cd`, fragipan `x`
    suffixes (`Bx`, `Btx`, `Cx`, ...) and cemented (trailing lower-case
    `m`) names.

2.  Organic (O) horizons: `desgnmaster == "O"` or a name starting with
    `O` (optionally after a numeric prefix, e.g. `Oi`, `2Oe`), unless
    `exclude_organic = TRUE`.

3.  If the columns `is_potentially_restrictive`,
    `missing_required_properties`, `hzdept_r` and `restriction_top` all
    exist: horizons at or below `restriction_top` that are both
    potentially restrictive and missing required properties.

4.  If an `organic_horizon` column exists (and
    `exclude_organic = FALSE`): its `TRUE` rows.

5.  `strict_mode = TRUE`: horizons with `hzdept_r > 250` and horizon
    names matching `^C$`, `^C[0-9]`, `BC`, `CB`, `2C`, `3C`, `4C`
    (case-sensitive, on the name as given).

6.  `custom_exclusions`: each regular expression, matched
    case-sensitively against the name as given.

If `hzname_col` is not a column of `data`, a warning is logged and all
`FALSE` is returned.

## See also

Other utilities:
[`available_properties()`](https://jjmaynard.github.io/soilSIM/reference/available_properties.md),
[`classify_horizon_material()`](https://jjmaynard.github.io/soilSIM/reference/classify_horizon_material.md),
[`default_config()`](https://jjmaynard.github.io/soilSIM/reference/default_config.md),
[`default_diagnostics_config()`](https://jjmaynard.github.io/soilSIM/reference/default_diagnostics_config.md),
[`default_property_synonyms()`](https://jjmaynard.github.io/soilSIM/reference/default_property_synonyms.md),
[`predefined_properties()`](https://jjmaynard.github.io/soilSIM/reference/predefined_properties.md),
[`remove_organic_layer()`](https://jjmaynard.github.io/soilSIM/reference/remove_organic_layer.md),
[`validate_data_quality()`](https://jjmaynard.github.io/soilSIM/reference/validate_data_quality.md)
