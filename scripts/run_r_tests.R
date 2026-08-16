#!/usr/bin/env Rscript
#
# Runner for the R test suites in tests/r/.
#
# The files in tests/r/ are plain R scripts (no testthat): they print
# "PASS:"/"FAIL:" lines, keep a pass/fail counter, and some of them call
# quit(status = 1) at the end.  Two of them cannot simply be run with
# `Rscript tests/r/<file>.R`:
#
#   * test_gene_tree.R and test_species_tree.R locate the repo root with
#     `sys.frame(1)$ofile`, which only exists when the file is source()d,
#     not when it is executed directly by Rscript.
#   * test_gene_tree.R never calls quit(), so a plain Rscript run exits 0
#     even when assertions fail.
#
# This runner therefore source()s each file from the *top level* (so that
# sys.frame(1) is source()'s own frame and `ofile` resolves), shims
# commandArgs()/quit() inside the file's evaluation environment, and then
# inspects the test counters to decide the process exit status.
#
# Usage:
#   Rscript scripts/run_r_tests.R              # run every suite, one child process each
#   Rscript scripts/run_r_tests.R <file.R>     # run a single suite in this process
#
# Prerequisite: cargo build --release --no-default-features --features r

# ---------------------------------------------------------------------------
# Suites to run.  Keep this list explicit so that a new file in tests/r/ is a
# deliberate addition rather than something CI silently picks up (or skips).
# ---------------------------------------------------------------------------
TEST_FILES <- c(
  "test_ape_conversion.R",
  "test_dtl_batch_entrypoints.R",
  "test_gene_tree.R",
  "test_species_tree.R"
)

# Nothing is excluded at present.
#
# test_gene_tree.R used to be excluded because it did not terminate: two of its
# cases ("simulate_dtl with high duplication rate" and "save_csv with high
# duplication rate captures events") used duplication rates several times the
# loss rate on a 30-species tree.  In the per-gene-copy model that is a
# supercritical branching process -- copy count grows exponentially in tree
# depth -- so the runs consumed >5 min of CPU and >6 GB RSS with no result, and
# every case after them had never executed.  That is expected library behaviour
# for an unreasonable parameter choice, not a bug, so the fix was in the suite:
# both cases now use rates whose per-copy birth (lambda_d + lambda_t) sits below
# the loss rate.  See the comments at those two cases -- do not restore the old
# rates.  The whole file now runs in a few seconds.
#
# NOTE: test_gene_tree.R is currently RED BY DESIGN.  Its last case,
# "library errors reach R with their own message (KNOWN FAILURE)", documents a
# real defect: every Result-returning #[extendr] binding loses its error message
# and R sees "user function panicked: <fn>" instead.  The failure is expected
# until that is fixed (or the owner decides to accept it and deletes the case).
EXCLUDED_FILES <- character(0)

# Per-suite wall-clock budget (seconds).  A suite that blows through it is a
# failure, not a hung job.
SUITE_TIMEOUT <- as.integer(Sys.getenv("RUSTREE_R_TEST_TIMEOUT", "900"))

# Names used by the suites for their failure counters.
FAIL_COUNTERS <- c("test_failed", "tests_failed")
PASS_COUNTERS <- c("test_passed", "tests_passed")

self_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 0L) {
    return(normalizePath("scripts/run_r_tests.R"))
  }
  normalizePath(sub("^--file=", "", file_arg[[1L]]))
}

script_file <- self_path()
repo_root <- normalizePath(file.path(dirname(script_file), ".."))

# ---------------------------------------------------------------------------
# Shared library discovery.
# ---------------------------------------------------------------------------
lib_dir <- file.path(repo_root, "target", "release")

ensure_shared_library <- function() {
  so <- file.path(lib_dir, "librustree.so")
  if (file.exists(so)) {
    return(so)
  }
  # macOS: cargo emits librustree.dylib, but some suites hardcode
  # "librustree.so".  R itself loads .so-named Mach-O objects fine, so create
  # an alias next to the real artifact.  (target/ is gitignored.)
  dylib <- file.path(lib_dir, "librustree.dylib")
  if (file.exists(dylib)) {
    if (!file.symlink(dylib, so)) {
      file.copy(dylib, so)
    }
    cat("note: created", so, "alias for librustree.dylib\n")
    return(so)
  }
  stop(
    "No rustree shared library in ", lib_dir, ".\n",
    "Build it first: cargo build --release --no-default-features --features r"
  )
}

# ---------------------------------------------------------------------------
# Child mode: run exactly one suite in this process.
# ---------------------------------------------------------------------------
run_one <- function(test_file) {
  state <- new.env(parent = emptyenv())
  state$quit_status <- NULL

  env <- new.env(parent = globalenv())
  # Suites that read commandArgs() expect to find their own --file= entry.
  env$commandArgs <- function(trailingOnly = FALSE) {
    if (isTRUE(trailingOnly)) {
      character(0)
    } else {
      c("Rscript", paste0("--file=", test_file), "--args")
    }
  }
  # Suites call quit(status = ...) at the very end; record it instead of
  # tearing the process down, so we can still read their counters.
  env$quit <- function(save = "default", status = 0L, runLast = TRUE) {
    state$quit_status <- as.integer(status)
    invisible(NULL)
  }
  env$q <- env$quit

  # This helper only *prepares* the environment.  The source() call itself has
  # to happen at top level (see below), otherwise sys.frame(1) would resolve to
  # a helper frame instead of source()'s frame.
  list(env = env, state = state)
}

collect_counter <- function(env, names) {
  total <- 0L
  found <- FALSE
  for (nm in names) {
    if (exists(nm, envir = env, inherits = FALSE)) {
      value <- get(nm, envir = env, inherits = FALSE)
      if (is.numeric(value)) {
        total <- total + as.integer(value)
        found <- TRUE
      }
    }
  }
  list(value = total, found = found)
}

argv <- commandArgs(trailingOnly = TRUE)

if (length(argv) == 1L) {
  # --- child mode -----------------------------------------------------------
  test_file <- normalizePath(argv[[1L]])
  ensure_shared_library()
  prepared <- run_one(test_file)
  env <- prepared$env
  state <- prepared$state

  # Top-level source() call: sys.frame(1) resolves to source()'s frame, whose
  # `ofile` is `test_file`.  Do not wrap this in try()/tryCatch() -- extra
  # frames would break the suites that rely on sys.frame(1)$ofile.  An error
  # here aborts Rscript with a non-zero status, which is what we want anyway.
  source(test_file, local = env)

  failed <- collect_counter(env, FAIL_COUNTERS)
  passed <- collect_counter(env, PASS_COUNTERS)
  status <- 0L
  if (!failed$found) {
    cat("ERROR: no pass/fail counter found in", basename(test_file), "\n")
    status <- 1L
  }
  if (failed$value > 0L) {
    cat(sprintf(
      "RESULT %s: %d passed, %d FAILED\n",
      basename(test_file), passed$value, failed$value
    ))
    status <- 1L
  } else if (failed$found) {
    cat(sprintf(
      "RESULT %s: %d passed, 0 failed\n", basename(test_file), passed$value
    ))
  }
  if (!is.null(state$quit_status) && state$quit_status != 0L) {
    status <- 1L
  }
  quit(status = status)
}

if (length(argv) > 1L) {
  stop("usage: Rscript scripts/run_r_tests.R [<test-file.R>]")
}

# --- parent mode: one child process per suite ------------------------------
ensure_shared_library()
rscript <- file.path(R.home("bin"), "Rscript")
failures <- character(0)

if (length(EXCLUDED_FILES) > 0L) {
  cat(
    "NOTE: skipping", length(EXCLUDED_FILES), "R suite(s):",
    paste(EXCLUDED_FILES, collapse = ", "),
    "- see the comment in scripts/run_r_tests.R\n"
  )
}

for (name in TEST_FILES) {
  path <- file.path(repo_root, "tests", "r", name)
  if (!file.exists(path)) {
    cat("ERROR: missing test file", path, "\n")
    failures <- c(failures, name)
    next
  }
  cat("\n==============================================================\n")
  cat("Running", name, "\n")
  cat("==============================================================\n")
  status <- system2(
    rscript, c(shQuote(script_file), shQuote(path)),
    timeout = SUITE_TIMEOUT
  )
  if (!identical(as.integer(status), 0L)) {
    if (identical(as.integer(status), 124L)) {
      cat("TIMEOUT after", SUITE_TIMEOUT, "seconds:", name, "\n")
    }
    failures <- c(failures, name)
  }
}

cat("\n==============================================================\n")
if (length(failures) > 0L) {
  cat("R test suites FAILED:", paste(failures, collapse = ", "), "\n")
  quit(status = 1L)
}
cat("All R test suites passed (", length(TEST_FILES), "suites )\n")
quit(status = 0L)
