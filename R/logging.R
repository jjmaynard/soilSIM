# Logging and error handling: setup_logging(), log_message(), set_verbose_logging(),
# handle_workflow_error(), track_progress(). All state lives in the option
# `soil_workflow_log_config`.


#' Setup Logging
#'
#' Initializes the package-wide logging configuration. The configuration is stored in the
#' process-global option `soil_workflow_log_config` (a list with `log_file`, `log_level`,
#' `include_timestamp`, `max_log_size`, `start_time`) and stays in effect until it is
#' overwritten; it is not restored automatically. Without a call to this function the package
#' logs at the `"WARN"` level to the console only (see [log_message()]).
#'
#' @param log_file Log file path (`NULL` for console only). The directory is created if needed.
#' @param log_level Log level: `"DEBUG"`, `"INFO"`, `"WARN"` or `"ERROR"`.
#' @param include_timestamp Whether to include timestamps.
#' @param max_log_size Maximum log file size in MB before the file is rotated.
#' @return The logging configuration list (visibly).
#' @keywords internal
setup_logging <- function(log_file = NULL,
                          log_level = "INFO",
                          include_timestamp = TRUE,
                          max_log_size = 10) {

  # Create log directory if needed
  if (!is.null(log_file)) {
    dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  }

  # Initialize logging configuration
  log_config <- list(
    log_file = log_file,
    log_level = log_level,
    include_timestamp = include_timestamp,
    max_log_size = max_log_size,
    start_time = Sys.time()
  )

  # Set global logging configuration
  options(soil_workflow_log_config = log_config)

  # Log initialization
  log_message("INFO", "Logging system initialized", category = "System")
  log_message("INFO", paste("Log level:", log_level), category = "System")
  if (!is.null(log_file)) {
    log_message("INFO", paste("Log file:", log_file), category = "System")
  }

  return(log_config)
}

#' Log Message
#'
#' Level-filtered logging to the console and, optionally, a rotating log file. Messages below the
#' configured level are dropped, as are messages with an unrecognized level. `"WARN"` and
#' `"ERROR"` lines go to `stderr()`, the others to standard output. The line format is
#' `[timestamp] [LEVEL] message [category] - details`.
#'
#' The configuration is read from the option `soil_workflow_log_config` (see [setup_logging()]).
#' When it is unset, the ambient level is `"WARN"`, so the package is quiet by default; `INFO`
#' and `DEBUG` narration is opt-in through a function's own `verbose` argument (see
#' [set_verbose_logging()]) or an explicit [setup_logging()] call.
#'
#' @param level Log level ("DEBUG", "INFO", "WARN", "ERROR")
#' @param message Log message
#' @param category Message category (optional)
#' @param details Additional details (optional)
#' @return `NULL`, invisibly.
#' @keywords internal
log_message <- function(level, message, category = NULL, details = NULL) {

  # Get logging configuration. Ambient fallback (used whenever setup_logging()
  # was never called) is deliberately "WARN", not "INFO" - the package is quiet
  # by default; INFO/DEBUG narration is opt-in via a function's own `verbose`
  # argument (see set_verbose_logging()) or an explicit setup_logging() call.
  log_config <- getOption("soil_workflow_log_config", list(
    log_file = NULL,
    log_level = "WARN",
    include_timestamp = TRUE
  ))

  # Check if message should be logged based on level
  level_hierarchy <- c("DEBUG" = 1, "INFO" = 2, "WARN" = 3, "ERROR" = 4)
  current_level <- level_hierarchy[log_config$log_level]
  message_level <- level_hierarchy[level]

  if (is.na(message_level) || message_level < current_level) {
    return(invisible())
  }

  # Format message
  if (log_config$include_timestamp) {
    timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    formatted_message <- paste0("[", timestamp, "] [", level, "] ", message)
  } else {
    formatted_message <- paste0("[", level, "] ", message)
  }

  # Add category if provided
  if (!is.null(category)) {
    formatted_message <- paste0(formatted_message, " [", category, "]")
  }

  # Add details if provided
  if (!is.null(details)) {
    formatted_message <- paste0(formatted_message, " - ", details)
  }

  # Output to console
  if (level %in% c("WARN", "ERROR")) {
    cat(formatted_message, "\n", file = stderr())
  } else {
    cat(formatted_message, "\n")
  }

  # Output to file if configured
  if (!is.null(log_config$log_file)) {
    # Check file size and rotate if needed
    if (file.exists(log_config$log_file)) {
      file_size_mb <- file.size(log_config$log_file) / (1024^2)
      if (file_size_mb > log_config$max_log_size) {
        rotate_log_file(log_config$log_file)
      }
    }

    # Write to log file
    cat(formatted_message, "\n", file = log_config$log_file, append = TRUE)
  }

  invisible()
}

#' Temporarily raise the package's log verbosity for the duration of a call
#'
#' Call at the top of a function with its own `verbose` argument, immediately followed by
#' `on.exit(options(soil_workflow_log_config = <the returned value>), add = TRUE)`. When
#' `verbose = TRUE`, sets the shared `soil_workflow_log_config` option's `log_level` to
#' `raised_level` for the remainder of the calling function's execution (restored via the
#' caller's own `on.exit()`), so every [log_message()] call made during that call - including
#' inside shared helpers that have no `verbose` parameter of their own, and across file
#' boundaries - becomes visible. Nested calls compose: an outer `verbose = TRUE` keeps
#' everything below it visible even when an inner call's own `verbose` is `FALSE`, because
#' `verbose = FALSE` leaves the option unchanged. When `verbose = FALSE` (the default everywhere)
#' nothing changes and the ambient default (see [log_message()]) applies.
#'
#' The level is assigned, not compared: `verbose = TRUE` while the level is already `"DEBUG"`
#' (from an explicit [setup_logging()]) sets it to `raised_level`, i.e. lowers it to `"INFO"` for
#' the duration of the call.
#'
#' @param verbose Logical.
#' @param raised_level Log level to switch to when `verbose = TRUE` (default `"INFO"`).
#'   `"DEBUG"`-level detail is available through an explicit
#'   `setup_logging(log_level = "DEBUG")` call, not through the per-call `verbose` mechanism.
#' @return Invisibly, the log config in effect *before* this call (pass to `on.exit()` to
#'   restore it). When the option is unset this is the ambient default
#'   `list(log_file = NULL, log_level = "WARN", include_timestamp = TRUE)`.
#' @keywords internal
set_verbose_logging <- function(verbose, raised_level = "INFO") {
  # Fallback must match log_message()'s own fallback shape exactly (all 3 fields) -
  # on.exit() unconditionally writes this list back into the option even when
  # verbose = FALSE (restoring whatever was ambient before), so an incomplete list
  # here would silently replace a valid/unset option with a broken one, crashing
  # the next log_message() call on a missing field.
  old_config <- getOption("soil_workflow_log_config", list(
    log_file = NULL,
    log_level = "WARN",
    include_timestamp = TRUE
  ))
  if (isTRUE(verbose)) {
    options(soil_workflow_log_config = utils::modifyList(old_config, list(log_level = raised_level)))
  }
  invisible(old_config)
}

#' Handle Workflow Error
#'
#' Logs the error (level `"ERROR"`, plus the deparsed call at `"DEBUG"`) and then acts on
#' `recovery_action`: `"stop"` raises a fresh error (the original condition class is not kept),
#' `"warn"` raises a warning AND returns a status list, `"continue"` returns a status list,
#' `"retry"` returns a status list asking the caller to retry (this function never retries
#' itself), and any other value logs and stops like `"stop"`.
#'
#' @param error Error (condition) object
#' @param context Context label used in the message
#' @param recovery_action Recovery action ("stop", "warn", "continue", "retry")
#' @param max_retries Maximum number of retries, echoed back for `"retry"`
#' @return For `"warn"`, `"continue"` and `"retry"`: a list with `status` (`"warning"`,
#'   `"error_ignored"`, `"retry"`), `message` and, for `"retry"`, `max_retries`. `"stop"` does not
#'   return.
#' @keywords internal
handle_workflow_error <- function(error,
                                  context = "Unknown",
                                  recovery_action = "stop",
                                  max_retries = 3) {

  error_message <- paste("Error in", context, ":", error$message)
  log_message("ERROR", error_message, category = "ErrorHandler")

  # Log stack trace if available
  if (!is.null(error$call)) {
    log_message("DEBUG", paste("Call:", deparse(error$call)), category = "ErrorHandler")
  }

  # Handle based on recovery action
  switch(recovery_action,
         "stop" = {
           log_message("ERROR", "Stopping workflow due to error", category = "ErrorHandler")
           stop(error_message, call. = FALSE)
         },

         "warn" = {
           log_message("WARN", "Continuing with warning", category = "ErrorHandler")
           warning(error_message, call. = FALSE)
           return(list(status = "warning", message = error_message))
         },

         "continue" = {
           log_message("INFO", "Continuing despite error", category = "ErrorHandler")
           return(list(status = "error_ignored", message = error_message))
         },

         "retry" = {
           log_message("INFO", paste("Retrying operation, max retries:", max_retries), category = "ErrorHandler")
           return(list(status = "retry", message = error_message, max_retries = max_retries))
         },

         {
           log_message("ERROR", paste("Unknown recovery action:", recovery_action), category = "ErrorHandler")
           stop(error_message, call. = FALSE)
         }
  )
}

#' Track Progress
#'
#' Throttled `INFO`-level progress line with a rough time-remaining estimate (based on the
#' option `progress_start_time`, which is set when a call with `current == 1` passes the
#' throttle). Silent unless the log level allows `INFO` (see [set_verbose_logging()]).
#'
#' @param current Current progress value
#' @param total Total expected value
#' @param message Progress message
#' @param update_frequency Update frequency (every nth call)
#' @param verbose Logical; if `TRUE`, temporarily raises the package's log level so `INFO`-level
#'   messages print for the duration of this call (default `getOption("ssurgo.verbose", FALSE)`,
#'   i.e. quiet). See `set_verbose_logging()`.
#' @return `NULL`, invisibly.
#' @keywords internal
track_progress <- function(current, total, message = "Processing", update_frequency = 10,
                           verbose = getOption("ssurgo.verbose", FALSE)) {
  .old_log_cfg <- set_verbose_logging(verbose)
  on.exit(options(soil_workflow_log_config = .old_log_cfg), add = TRUE)

  # Only update at specified frequency
  if (current %% update_frequency != 0 && current != total) {
    return(invisible())
  }

  percentage <- round((current / total) * 100, 1)
  progress_message <- paste0(message, ": ", current, "/", total, " (", percentage, "%)")

  # Estimate time remaining
  if (current > 0) {
    start_time <- getOption("progress_start_time", Sys.time())
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    rate <- current / elapsed
    remaining <- (total - current) / rate

    if (remaining > 60) {
      time_str <- paste(round(remaining / 60, 1), "min remaining")
    } else {
      time_str <- paste(round(remaining, 1), "sec remaining")
    }

    progress_message <- paste(progress_message, "-", time_str)
  }

  log_message("INFO", progress_message, category = "Progress")

  # Set start time on first call
  if (current == 1) {
    options(progress_start_time = Sys.time())
  }

  invisible()
}

