# Run from the repository root with a release library, for example
# Rscript benches/simulation.R target/release/librustree.so
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
dyn.load(args[[1]])
source("R/rustree.R")

repeats <- if (length(args) == 2) as.integer(args[[2]]) else 5L
stopifnot(repeats >= 1L)

# Each measurement includes the Rust simulation and construction of R objects.
# Use an identical sequence of batch seeds in each repeat.
measure <- function(fun, tree, batch) {
    invisible(fun(tree, batch, 0.2, 0.2, 0.1, seed = 0L))
    rates <- replicate(repeats, {
        gc()
        start <- proc.time()
        for (i in 1:4) invisible(fun(tree, batch, 0.2, 0.2, 0.1, seed = i))
        elapsed <- proc.time() - start
        4 * batch / sum(elapsed[c("user.self", "sys.self")])
    })
    c(median(rates), min(rates), max(rates))
}

cases <- c("simulate_dtl_batch", "simulate_dtl_per_species_batch",
           "simulate_dtl_batch_ape", "simulate_dtl_per_species_batch_ape")
cat("species,case,trees_per_call,median_trees_s,min_trees_s,max_trees_s\n")
for (n in c(100L, 1000L)) {
    sp <- simulate_species_tree(n, 1, 0.3, seed = 123L)
    batch <- 10000L %/% n
    for (case in cases) {
        rates <- measure(get(case), sp, batch)
        cat(paste(c(n, case, batch, round(rates, 2)), collapse = ","), "\n", sep = "")
    }
}
