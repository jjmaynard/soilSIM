# Handle Workflow Error

Logs the error (level `"ERROR"`, plus the deparsed call at `"DEBUG"`)
and then acts on `recovery_action`: `"stop"` raises a fresh error (the
original condition class is not kept), `"warn"` raises a warning AND
returns a status list, `"continue"` returns a status list, `"retry"`
returns a status list asking the caller to retry (this function never
retries itself), and any other value logs and stops like `"stop"`.

## Usage

``` r
handle_workflow_error(
  error,
  context = "Unknown",
  recovery_action = "stop",
  max_retries = 3
)
```

## Arguments

- error:

  Error (condition) object

- context:

  Context label used in the message

- recovery_action:

  Recovery action ("stop", "warn", "continue", "retry")

- max_retries:

  Maximum number of retries, echoed back for `"retry"`

## Value

For `"warn"`, `"continue"` and `"retry"`: a list with `status`
(`"warning"`, `"error_ignored"`, `"retry"`), `message` and, for
`"retry"`, `max_retries`. `"stop"` does not return.
