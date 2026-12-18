# Freezes easyLSEA 0.2.1 outputs on the two lipidr examples, with the
# Shiny app's defaults, so every 0.3.0 change can be compared against them.
# Run with easyLSEA 0.2.1 installed:  Rscript run_baseline_0.2.1.R <csv_dir> <out_dir>
args <- commandArgs(TRUE); in_dir <- args[[1]]; out_dir <- args[[2]]
stopifnot(as.character(packageVersion("easyLSEA")) == "0.2.1")
for (ex in c("example1", "example2")) {
  d <- read.csv(file.path(in_dir, paste0("lipidr_", ex, ".csv")))
  t0 <- Sys.time()
  res <- suppressWarnings(easyLSEA::easyLSEA(
    d, lipid_col = "Molecule", fc_col = "logFC", pval_col = "P.Value",
    engine = "both", annotator = "internal", min_n = 3L, n_perm = 2000L,
    fgsea_nperm = 10000L, seed = 42L, run_chains = TRUE, plots = FALSE,
    verbose = FALSE))
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  for (k in c("ks", "fgsea", "combined"))
    write.csv(res$lsea[[k]], file.path(out_dir, paste0(ex, "_", k, ".csv")), row.names = FALSE)
  write.csv(res$chains$summary, file.path(out_dir, paste0(ex, "_chains_summary.csv")), row.names = FALSE)
  cb <- res$lsea$combined
  cat(sprintf("\n== %s (%.1f s) ==\n", ex, el))
  print(cb[cb$Level == "LipidClass", c("Group", "N_group", "FDR_LSEA", "NES", "FDR_fgsea", "Convergence")], row.names = FALSE)
  cat("Chain status:\n"); print(table(res$chains$summary$status))
  same <- identical(split(cb$Group[cb$Level=="LipidCategory_LMAPS"], 1), split(cb$Group[cb$Level=="LipidCategory_functional"], 1))
  cat("LMAPS groups == functional groups:", same, "\n")
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
