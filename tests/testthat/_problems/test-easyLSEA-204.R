# Extracted from test-easyLSEA.R:204

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "easyLSEA", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
RES <- easyLSEA(MINIMAL_DATA, engine = "ks", case_lbl = "A", ref_lbl = "B",
                n_perm = 100L, plots = FALSE, verbose = FALSE)

# test -------------------------------------------------------------------------
skip_if_not_installed("limma")
set.seed(1)
nm <- c(paste0("PC 16:0/", c("20:4", "22:6", "20:5", "18:2", "18:3", "22:5")),
          paste0("PC 16:0/", c("16:0", "18:0", "14:0", "20:0", "22:0", "24:0")),
          "LPC 18:1", "LPE 16:0", "PC P-16:0/20:4")
expr <- matrix(rnorm(length(nm) * 8, 10), ncol = 8, dimnames = list(nm, paste0("s", 1:8)))
expr[1:6, 5:8] <- expr[1:6, 5:8] + 1
smp <- data.frame(id = paste0("s", 1:8), Group = rep(c("A", "B"), each = 4))
r <- expect_no_warning(easyLSEA(expr = expr, samples = smp, sample_group_col = "Group",
    sample_id_col = "id", case_lbl = "B", ref_lbl = "A", n_perm = 50L, plots = FALSE,
    verbose = FALSE))
