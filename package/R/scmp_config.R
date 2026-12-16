#' Read scMultiPreDICT settings
#'
#' Reads the default settings (the values used in the manuscript) and replaces
#' those given in a sample's own YAML file.
#'
#' @param path Path to a YAML file with the settings to change, or `NULL` for
#'   the defaults only.
#' @return A named list of settings, one element per pipeline step.
#' @export
#' @examples
#' cfg <- scmp_config()
#' cfg$metacells$k
scmp_config <- function(path = NULL) {
  # Defaults shipped with the package (inst/extdata/default_config.yaml)
  defaults <- yaml::read_yaml(system.file("extdata", "default_config.yaml", package = "scMultiPreDICT"))
  if (is.null(path)) {
    cfg <- defaults
  } else {
    if (!file.exists(path)) stop("Config file not found: ", path)
    user <- yaml::read_yaml(path)
    # Sections not in the defaults are most likely typos
    unknown <- setdiff(names(user), names(defaults))
    if (length(unknown) > 0) stop("Unknown section(s) in ", path, ": ", paste(unknown, collapse = ", "))
    # User values replace defaults; settings the user leaves out keep their default
    cfg <- utils::modifyList(defaults, user)
  }
  check_config(cfg)
  cfg
}

# Stops with a message if a setting has an impossible value
check_config <- function(cfg) {
  s <- cfg$split
  if (abs(s$train + s$validation + s$test - 1) > 1e-8) stop("split: train + validation + test must sum to 1")
  k <- cfg$metacells$k
  if (!is.numeric(k) || k < 1 || k %% 1 != 0) stop("metacells: k must be a positive whole number")
  invisible(TRUE)
}
