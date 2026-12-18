# Summarises simulation.R outputs: % of runs with >=1 false significant class
# (null scenarios), power for PC and bystander false positives (shift scenarios).
args <- commandArgs(TRUE); dir <- args[[1]]
meth <- c("camera", "cameraPR001", "fgsea_t", "ks_t", "fgsea_slp", "ks_logFC")
out <- list()
for (f in list.files(dir, pattern = "^(null|distrib|sparse).*csv$", full.names = TRUE)) {
  d <- read.csv(f); sc <- d$scenario[1]; n <- length(unique(d$rep))
  d$either_old <- pmin(d$fgsea_slp, d$ks_logFC)
  for (m in c(meth, "either_old")) {
    sig <- d[[m]] < 0.05
    if (grepl("null", sc)) {
      any_false <- tapply(sig, d$rep, any)
      out[[length(out) + 1]] <- data.frame(scenario = sc, method = m, measure = "any false set",
        pct = 100 * mean(any_false), mcse = 100 * sqrt(mean(any_false) * (1 - mean(any_false)) / n), n = n)
    } else {
      pc <- tapply(sig & d$Group == "PC", d$rep, any)
      oth <- tapply(sig & d$Group != "PC", d$rep, any)
      out[[length(out) + 1]] <- data.frame(scenario = sc, method = m, measure = c("PC detected", "other class false"),
        pct = 100 * c(mean(pc), mean(oth)),
        mcse = 100 * sqrt(c(mean(pc) * (1 - mean(pc)), mean(oth) * (1 - mean(oth))) / n), n = n)
    }
  }
}
res <- do.call(rbind, out)
write.csv(res, file.path(dir, "summary.csv"), row.names = FALSE)
w <- reshape(res[, c("scenario", "measure", "method", "pct")], idvar = c("scenario", "measure"),
             timevar = "method", direction = "wide")
names(w) <- sub("^pct\\.", "", names(w)); print(w, row.names = FALSE, digits = 3)
cat("max Monte Carlo SE:", round(max(res$mcse), 2), "percentage points; n =", unique(res$n), "\n")
