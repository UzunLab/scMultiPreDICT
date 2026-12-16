#!/usr/bin/env Rscript
# Step INSTALL: installs the scMultiPreDICT package from its source folder into a library folder used by all steps
# (its dependencies come from the environment)
# Arguments: --package folder --out library folder
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
lib <- arg(args, "out")
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
utils::install.packages(arg(args, "package"), lib = lib, repos = NULL, type = "source", INSTALL_opts = "--no-test-load")
.libPaths(c(lib, .libPaths()))
message("Installed scMultiPreDICT ", utils::packageVersion("scMultiPreDICT", lib.loc = lib))
