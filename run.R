# ============================================================
# DSC180A - Genomics Research
# Build script
# ============================================================

# Define available analysis targets
scripts <- c(
  diagnostics = "GRCh37-annotation-diagnostics.R",
  eqtl = "genome-wide-eQTL.R",
  prs = "Height-PRS-analysis.R"
)

# Read command-line arguments
targets <- commandArgs(trailingOnly = TRUE)

# Display usage instructions if no target is specified
if (length(targets) == 0) {
  cat("Usage: Rscript run.R [target]\n")
  cat("Available targets: diagnostics, eqtl, prs, all\n")
  quit(save = "no", status = 0)
}

# Validate requested targets
if (!all(targets %in% c(names(scripts), "all"))) {
  stop("Invalid target. Choose diagnostics, eqtl, prs, or all.")
}

# Expand the 'all' target
if ("all" %in% targets) {
  targets <- names(scripts)
}

# Execute selected analysis scripts
for (target in unique(targets)) {
  
  script <- scripts[[target]]
  
  stopifnot(file.exists(script))
  
  cat("\nRunning:", script, "\n")
  
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    args = c("--vanilla", shQuote(script))
  )
  
  if (status != 0) {
    stop(paste("Execution failed:", script))
  }
  
  cat("Completed:", script, "\n")
}

cat("\nAll requested targets completed successfully.\n")