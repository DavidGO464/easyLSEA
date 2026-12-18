# inst/benchmarks/simulation.R
# Calibration and power of the easyLSEA engines (design: Appendix B of the
# 0.3.0 review). 200 lipids in 11 classes, 6 vs 6 samples, within-class
# correlation rho through a class-level random effect.
#   Rscript simulation.R <scenario> <n_rep> <out.csv>
suppressPackageStartupMessages({library(easyLSEA); library(limma)})
args <- commandArgs(TRUE); scen <- args[[1]]; n_rep <- as.integer(args[[2]]); out <- args[[3]]
class_sizes <- c(PC = 40, PE = 30, TG = 45, SM = 15, Cer = 12, LPC = 10,
                 PI = 10, DG = 14, CE = 8, PS = 8, PG = 8)
cls <- rep(names(class_sizes), class_sizes); n_per <- 6L
group <- rep(c("A", "B"), each = n_per)
nm <- paste0(cls, " ", 30 + 2 * ave(seq_along(cls), cls, FUN = seq_along), ":",
             ave(seq_along(cls), cls, FUN = seq_along) %% 7)
simulate <- function(rho, shift_idx = integer(0), delta = 0) {
  n_lip <- length(cls); n_smp <- 2L * n_per
  s_j <- runif(n_lip, 0.5, 1.5)
  b <- matrix(rnorm(length(class_sizes) * n_smp), nrow = length(class_sizes),
              dimnames = list(names(class_sizes), NULL))
  e <- matrix(rnorm(n_lip * n_smp), nrow = n_lip)
  y <- 20 + s_j * (sqrt(rho) * b[cls, , drop = FALSE] + sqrt(1 - rho) * e)
  if (length(shift_idx))
    y[shift_idx, group == "B"] <- y[shift_idx, group == "B"] + delta * s_j[shift_idx]
  dimnames(y) <- list(nm, paste0("s", seq_len(n_smp))); y
}
sc <- switch(scen,
  null0   = list(rho = 0),  null02 = list(rho = 0.2), null05 = list(rho = 0.5),
  distrib = list(rho = 0, shift_idx = which(cls == "PC"), delta = 0.5),
  sparse  = list(rho = 0, shift_idx = which(cls == "PC")[1:6], delta = 2))
smp <- data.frame(Group = group)
rows <- vector("list", n_rep)
for (r in seq_len(n_rep)) {
  set.seed(1000L + r)
  y <- do.call(simulate, sc)
  res <- easyLSEA(expr = y, samples = smp, case_lbl = "B", ref_lbl = "A",
                  engine = "both", group_cols = "LipidClass", n_perm = 20L,
                  fgsea_nperm = 1000L, run_chains = FALSE, plots = FALSE,
                  verbose = FALSE, seed = 1000L + r)
  cmb <- res$lsea$combined
  # fgsea with the 0.2.1 rank metric, and KS on logFC (0.2.1), on the same data
  old <- run_lsea(res$input$data, group_cols = "LipidClass", engine = "both",
                  primary_engine = "fgsea", rank_metric = "signed_logp",
                  ks_stat = "logFC", n_perm = 20L, fgsea_nperm = 1000L,
                  camera_sensitivity = NULL, verbose = FALSE, seed = 1000L + r)$combined
  old <- old[match(cmb$Group, old$Group), ]
  pr <- limma::cameraPR(setNames(res$input$data$t, res$input$data$.lipid_id),
                        res$lsea$sets$LipidClass, inter.gene.cor = 0.01, sort = FALSE)
  rows[[r]] <- data.frame(scenario = scen, rep = r, Group = cmb$Group,
    camera = cmb$FDR_camera, fgsea_t = cmb$FDR_fgsea, ks_t = cmb$FDR_KS,
    fgsea_slp = old$FDR_fgsea, ks_logFC = old$FDR_KS,
    cameraPR001 = p.adjust(pr[cmb$Group, "PValue"], "BH"))
}
write.csv(do.call(rbind, rows), out, row.names = FALSE)
