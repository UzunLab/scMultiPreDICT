# Lightweight per-process resource monitoring for model scripts.
#
# The R models run inside one R process per worker, so this records the observed
# peak resident set size (RSS) for that worker while a model/gene is running.
# It is not SLURM requested memory.

# Current resident memory of a process in MB, read from /proc; NA if unavailable
scmp_current_rss_mb <- function(pid = Sys.getpid()) {
  status_file <- file.path("/proc", as.character(pid), "status")
  if (!file.exists(status_file)) {
    return(NA_real_)
  }

  # VmRSS line of the status file
  status <- tryCatch(readLines(status_file, warn = FALSE), error = function(e) character(0))
  rss_line <- grep("^VmRSS:", status, value = TRUE)
  if (length(rss_line) == 0) {
    return(NA_real_)
  }

  # Value in kB, converted to MB
  rss_kb <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", rss_line[[1]])))
  if (!is.finite(rss_kb)) {
    return(NA_real_)
  }

  rss_kb / 1024
}

# Start a forked child that samples the parent's memory and writes the peak to a temp file
scmp_start_resource_monitor <- function(interval_sec = NULL) {
  # Sampling interval: argument, else SCMULTIPREDICT_RESOURCE_MONITOR_INTERVAL, else 0.2 s
  if (is.null(interval_sec)) {
    interval_sec <- suppressWarnings(as.numeric(Sys.getenv(
      "SCMULTIPREDICT_RESOURCE_MONITOR_INTERVAL",
      unset = "0.2"
    )))
  }
  if (!is.finite(interval_sec) || interval_sec <= 0) {
    interval_sec <- 0.2
  }

  # Memory at the start
  parent_pid <- Sys.getpid()
  start_rss_mb <- scmp_current_rss_mb(parent_pid)

  # Inactive monitor when /proc is not available
  if (.Platform$OS.type != "unix" || !file.exists(file.path("/proc", as.character(parent_pid)))) {
    return(list(active = FALSE, start_rss_mb = start_rss_mb, peak_file = NA_character_, monitor_pid = NA_integer_))
  }

  # Temp file holding the peak, starting at the current memory
  peak_file <- tempfile(pattern = "scmultipredict_rss_", fileext = ".txt")
  writeLines(as.character(start_rss_mb), peak_file)

  # Child loop: update the peak until the parent exits
  monitor <- tryCatch(
    parallel::mcparallel({
      peak_rss_mb <- start_rss_mb
      parent_status <- file.path("/proc", as.character(parent_pid), "status")
      repeat {
        rss_mb <- scmp_current_rss_mb(parent_pid)
        if (is.finite(rss_mb)) {
          peak_rss_mb <- max(peak_rss_mb, rss_mb, na.rm = TRUE)
          try(writeLines(sprintf("%.6f", peak_rss_mb), peak_file), silent = TRUE)
        }
        if (!file.exists(parent_status)) {
          break
        }
        Sys.sleep(interval_sec)
      }
      invisible(peak_rss_mb)
    }, silent = TRUE),
    error = function(e) NULL
  )

  # Inactive monitor if the fork failed
  if (is.null(monitor) || is.null(monitor$pid)) {
    return(list(active = FALSE, start_rss_mb = start_rss_mb, peak_file = peak_file, monitor_pid = NA_integer_))
  }

  list(active = TRUE, start_rss_mb = start_rss_mb, peak_file = peak_file, monitor_pid = monitor$pid)
}

# Stop the monitor and return the peak memory in MB
scmp_stop_resource_monitor <- function(monitor) {
  current_rss_mb <- scmp_current_rss_mb(Sys.getpid())

  # Stop the child process
  if (is.list(monitor) && isTRUE(monitor$active) && is.finite(monitor$monitor_pid)) {
    try(tools::pskill(monitor$monitor_pid, tools::SIGTERM), silent = TRUE)
    try(parallel::mccollect(monitor$monitor_pid, wait = FALSE), silent = TRUE)
  }

  # Peak written by the child; delete the temp file
  sampled_peak <- NA_real_
  if (is.list(monitor) && length(monitor$peak_file) == 1 && file.exists(monitor$peak_file)) {
    sampled <- tryCatch(readLines(monitor$peak_file, warn = FALSE), error = function(e) character(0))
    sampled_peak <- suppressWarnings(max(as.numeric(sampled), na.rm = TRUE))
    if (!is.finite(sampled_peak)) {
      sampled_peak <- NA_real_
    }
    try(unlink(monitor$peak_file), silent = TRUE)
  }

  # Peak of the start, sampled and current memory
  start_rss_mb <- if (is.list(monitor) && !is.null(monitor$start_rss_mb)) monitor$start_rss_mb else NA_real_
  peak_rss_mb <- suppressWarnings(max(c(start_rss_mb, sampled_peak, current_rss_mb), na.rm = TRUE))
  if (!is.finite(peak_rss_mb)) {
    peak_rss_mb <- NA_real_
  }

  list(Max_RSS_MB = peak_rss_mb)
}

# Run an expression with the monitor; return its value and the peak memory, rethrowing any error
scmp_with_resource_monitor <- function(expr) {
  monitor <- scmp_start_resource_monitor()
  error_value <- NULL
  value <- tryCatch(
    force(expr),
    error = function(e) {
      error_value <<- e
      NULL
    }
  )
  stats <- scmp_stop_resource_monitor(monitor)
  if (!is.null(error_value)) {
    stop(error_value)
  }
  list(value = value, stats = stats)
}
