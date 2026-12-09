#!/usr/bin/env Rscript
# Base-R launcher for the Python standard-library analysis.
argv <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", argv, value = TRUE)[1])
if (is.na(file_arg) || !nzchar(file_arg)) stop("Invoke as Rscript run_Pf22_Stage6.R")
script_dir <- normalizePath(dirname(file_arg), mustWork=TRUE)
root <- Sys.getenv("PF22_ROOT", unset="")
if (!nzchar(root)) root <- dirname(script_dir)
py <- Sys.which("python3")
if (!nzchar(py)) stop("python3 is not installed or not on PATH")
args <- c(shQuote(file.path(script_dir, "build_stage6.py")),
          "--root", shQuote(root),
          "--out", shQuote(file.path(script_dir, "results")))
cat("Stage 6 root:", root, "\n")
status <- system2(py, args=args, stdout="", stderr="")
if (status != 0L) stop(sprintf("Stage 6 Python engine failed (exit status %d)", status))
cat("Stage 6 completed: ", file.path(script_dir, "results"), "\n")
