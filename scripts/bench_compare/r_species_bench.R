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
reps <- as.integer(get_arg("reps", "100"))
n_taxa <- as.integer(get_arg("n", "50"))
lambda <- as.numeric(get_arg("lambda", "1.0"))
mu <- as.numeric(get_arg("mu", "0.3"))
seed <- as.integer(get_arg("seed", "1"))
r_lib <- get_arg("r-lib", NULL)

if (is.null(out_path)) {
  stop("--out is required")
}

if (!is.null(r_lib) && dir.exists(r_lib)) {
  .libPaths(c(normalizePath(r_lib), .libPaths()))
}

suppressPackageStartupMessages({
  library(ape)
  library(TreeSim)
  library(geiger)
})

tip_edge_depths <- function(tr) {
  n_tips <- length(tr$tip.label)
  root <- n_tips + 1L
  depths <- rep(NA_integer_, n_tips + tr$Nnode)
  depths[root] <- 0L
  pending <- list(root)
  while (length(pending) > 0) {
    parent <- pending[[1]]
    pending <- pending[-1]
    children <- tr$edge[tr$edge[, 1] == parent, 2]
    for (child in children) {
      depths[child] <- depths[parent] + 1L
      if (child > n_tips) {
        pending[[length(pending) + 1L]] <- child
      }
    }
  }
  depths[seq_len(n_tips)]
}

metric_row <- function(tool, replicate, elapsed, tr, status = "ok", message = "") {
  if (!inherits(tr, "phylo")) {
    return(data.frame(
      tool = tool,
      replicate = replicate,
      status = status,
      message = message,
      elapsed_s = elapsed,
      leaves = NA_integer_,
      nodes = NA_integer_,
      height = NA_real_,
      total_length = NA_real_,
      mean_pairwise_distance = NA_real_,
      cherry_count = NA_integer_,
      sackin_index = NA_real_
    ))
  }

  depths <- node.depth.edgelength(tr)
  root_edge <- if (is.null(tr$root.edge)) 0 else tr$root.edge
  tip_depths <- depths[seq_along(tr$tip.label)] + root_edge
  dmat <- cophenetic.phylo(tr)
  mean_pwd <- if (length(dmat) > 1) {
    mean(dmat[upper.tri(dmat)])
  } else {
    0
  }

  n_tips <- length(tr$tip.label)
  internal_ids <- (n_tips + 1):(n_tips + tr$Nnode)
  cherries <- 0L
  for (node in internal_ids) {
    children <- tr$edge[tr$edge[, 1] == node, 2]
    if (length(children) == 2 && all(children <= n_tips)) {
      cherries <- cherries + 1L
    }
  }

  data.frame(
    tool = tool,
    replicate = replicate,
    status = status,
    message = message,
    elapsed_s = elapsed,
    leaves = n_tips,
    nodes = n_tips + tr$Nnode,
    height = max(tip_depths),
    total_length = sum(tr$edge.length) + root_edge,
    mean_pairwise_distance = mean_pwd,
    cherry_count = cherries,
      sackin_index = sum(tip_edge_depths(tr), na.rm = TRUE)
  )
}

run_one <- function(tool, i) {
  start <- proc.time()[["elapsed"]]
  tr <- NULL
  status <- "ok"
  msg <- ""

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
  }, error = function(e) {
    status <<- "error"
    msg <<- conditionMessage(e)
  })

  elapsed <- proc.time()[["elapsed"]] - start
  metric_row(tool, i, elapsed, tr, status, msg)
}

set.seed(seed)
rows <- list()
idx <- 1L
for (tool in c("treesim", "geiger")) {
  for (i in seq_len(reps)) {
    rows[[idx]] <- run_one(tool, i)
    idx <- idx + 1L
  }
}

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, rows), out_path, row.names = FALSE)
