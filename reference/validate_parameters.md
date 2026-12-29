# Validate Parameters

Validates a named parameter list against a specification list. Each spec
may contain `required`, `type` (`"character"`, `"numeric"`, `"integer"`,
`"logical"`, `"list"`; other values are accepted as valid), `range`
(`c(min, max)`, numeric only), `choices`, `min_length` and `max_length`.
Absent (`NULL` or zero-length) parameters are skipped unless `required`.

## Usage

``` r
validate_parameters(parameters, parameter_specs, strict_mode = TRUE)
```

## Arguments

- parameters:

  Parameter list to validate

- parameter_specs:

  Named list of specifications, keyed by parameter name

- strict_mode:

  If `TRUE`, out-of-range values and too-long parameters are errors;
  otherwise they are warnings. Type, choices, required and `min_length`
  violations are always errors.

## Value

List with `valid` (logical), `errors`, `warnings` (character vectors)
and `corrected_parameters` (currently identical to `parameters`).
