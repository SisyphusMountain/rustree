#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  args <- commandArgs(trailingOnly = TRUE)
})

get_arg <- function(name, default = NULL) {
  key <- paste0("--", name, "=")
  hit <- args[startsWith(args, key)]
  if (length(hit) == 0) {
    return(default)
  }
  sub(key, "", hit[[1]], fixed = TRUE)
}

out_path <- get_arg("out")
output_dir <- get_arg("output-dir")
reps <- as.integer(get_arg("reps", "100"))
n_taxa <- as.integer(get_arg("n", "50"))
lambda <- as.numeric(get_arg("lambda", "1.0"))
mu <- as.numeric(get_arg("mu", "0.3"))
seed <- as.integer(get_arg("seed", "1"))
r_lib <- get_arg("r-lib", NULL)

if (is.null(out_path)) {
  stop("--out is required")
}
if (is.null(output_dir)) {
  stop("--output-dir is required")
}

if (!is.null(r_lib) && dir.exists(r_lib)) {
  .libPaths(c(normalizePath(r_lib), .libPaths()))
}

suppressPackageStartupMessages({
  library(ape)
  library(TreeSim)
  library(geiger)
})

reset_dir <- function(path) {
  if (dir.exists(path)) {
    unlink(path, recursive = TRUE, force = TRUE)
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

bytes_in_dir <- function(path) {
  files <- list.files(path, recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) {
    return(0)
  }
  sum(file.info(files)$size, na.rm = TRUE)
}

result_row <- function(tool, model, successful, elapsed, bytes, dir_path, status = "ok", message = "") {
  data.frame(
    benchmark = "species_newick_files",
    tool = tool,
    object = "species_tree",
    format = "newick",
    model = model,
    successful_replicates = successful,
    elapsed_s = elapsed,
    items_per_second = if (elapsed > 0) successful / elapsed else NA_real_,
    bytes_written = bytes,
    bytes_per_second = if (elapsed > 0) bytes / elapsed else NA_real_,
    output_dir = dir_path,
    status = status,
    message = message,
    stringsAsFactors = FALSE
  )
}

run_tool <- function(tool) {
  tool_dir <- file.path(output_dir, paste0(tool, "_newick"))
  reset_dir(tool_dir)

  successful <- 0L
  message <- ""
  failed <- FALSE
  start <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) {
    if (failed) {
      break
    }
    tryCatch({
      if (tool == "treesim") {
        tr <- TreeSim::sim.bd.taxa(
          n = n_taxa,
          numbsim = 1,
          lambda = lambda,
          mu = mu,
          complete = FALSE
        )[[1]]
      } else if (tool == "geiger") {
        tr <- geiger::sim.bdtree(
          b = lambda,
          d = mu,
          stop = "taxa",
          n = n_taxa,
          seed = seed + i,
          extinct = FALSE
        )
        tr <- geiger::drop.extinct(tr)
      } else {
        stop(paste("unknown tool", tool))
      }
      ape::write.tree(tr, file = file.path(tool_dir, sprintf("species_%05d.nwk", i)))
      successful <- successful + 1L
    }, error = function(e) {
      message <<- conditionMessage(e)
      failed <<- TRUE
    })
  }
  elapsed <- proc.time()[["elapsed"]] - start
  bytes <- bytes_in_dir(tool_dir)
  result_row(
    tool = tool,
    model = if (tool == "treesim") "fixed_taxa_bd_reconstructed" else "forward_bd_taxa_stop",
    successful = successful,
    elapsed = elapsed,
    bytes = bytes,
    dir_path = tool_dir,
    status = if (successful == reps) "ok" else "error",
    message = message
  )
}

set.seed(seed)
rows <- list(run_tool("treesim"), run_tool("geiger"))

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, rows), out_path, row.names = FALSE)
