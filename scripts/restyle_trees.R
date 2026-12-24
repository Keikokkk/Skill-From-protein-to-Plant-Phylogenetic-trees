#!/usr/bin/env Rscript
# Convenience standalone wrapper to re-render figures rapidly without rerunning BLAST/MAFFT/IQ-TREE.
# Accepts the same CLI flags as plot_trees.R (e.g. --run-dir, --palette, --bs-min, --layout-override).

args_all <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args_all, value = TRUE)
this_dir <- if (length(script_flag) > 0) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else "."
plot_script <- file.path(this_dir, "plot_trees.R")
user_args <- commandArgs(trailingOnly = TRUE)

status <- system2("Rscript", args = c(plot_script, user_args))
quit(status = status)
