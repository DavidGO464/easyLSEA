# Null calibration of structure-defined sets and chain trends on real lipid
# names: the statistics of lipidr example 1 are shuffled between lipids, which
# removes any link between structure and change while keeping the names.
#   Rscript null_structure.R <n_rep> <out.csv>
suppressPackageStartupMessages(library(easyLSEA))
args <- commandArgs(TRUE); n_rep <- as.integer(args[[1]])
d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
prep <- prepare_lipids(d, lipid_col = "Molecule", verbose = FALSE)$data
stat <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
out <- t(vapply(seq_len(n_rep), function(r) {
  set.seed(r); x <- prep; x[stat] <- x[sample(nrow(x)), stat]
  ch <- suppressMessages(parse_lipid_chains(x, lipid_col = "Molecule"))
  st <- run_structure_sets(x, ch, lipid_col = "Molecule", engine = "fgsea",
                           fgsea_nperm = 1000L, seed = r)$combined
  cl <- run_lsea(x, group_cols = "LipidClass", engine = "fgsea", fgsea_nperm = 1000L,
                 camera_sensitivity = NULL, verbose = FALSE, seed = r)$combined
  c(structure_any = any(st$Significant), structure_n = nrow(st),
    trend_any = any(ch$trends$FDR < 0.05), trend_n = nrow(ch$trends),
    trend_raw = mean(ch$trends$perm_pval < 0.05), class_any = any(cl$Significant))
}, numeric(6)))
write.csv(out, args[[2]], row.names = FALSE)
cat(sprintf("n = %d | any false structure set: %.1f%% | any false chain trend (FDR): %.1f%% | chain trend raw p < 0.05: %.1f%% | any false class: %.1f%%\n",
            n_rep, 100 * mean(out[, 1]), 100 * mean(out[, 3]), 100 * mean(out[, 5]), 100 * mean(out[, 6])))
