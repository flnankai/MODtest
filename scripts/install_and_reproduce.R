#!/usr/bin/env Rscript
# From the repository root. Keep this installation separate from user libraries.
if (!file.exists("DESCRIPTION") || !file.exists("scripts/reproduce.R"))
    stop("Run from the repository root.")
lib <- file.path(getwd(), ".local-lib")
if (!dir.exists(lib) && !dir.create(lib)) stop("Cannot create project library.")
.libPaths(c(lib, .libPaths()))
cmd <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
status <- system2(cmd, c("CMD", "INSTALL", shQuote(paste0("--library=", lib)), "."))
if (status != 0L) stop("Package installation failed.")
source("scripts/reproduce.R")
