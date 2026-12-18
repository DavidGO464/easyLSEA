# data-raw/lipidr_examples.R
# Rebuilds the two example differential-analysis tables used by the app and
# the vignettes from lipidr's public murine serum dataset (data_normalized;
# Mohamed et al. 2020, J Proteome Res 19:2890-2897).
#   Example 1: HighFat_water - NormalDiet_water
#   Example 2: HighFat_DCA   - NormalDiet_DCA
# Output columns are lipidr's de_analysis() table.
suppressPackageStartupMessages(library(lipidr))
data("data_normalized", package = "lipidr")
contrasts <- list(
  example1 = "HighFat_water - NormalDiet_water",
  example2 = "HighFat_DCA - NormalDiet_DCA"
)
out_dir <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[[1]] else "inst/extdata"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
for (nm in names(contrasts)) {
  de <- eval(parse(text = sprintf(
    "lipidr::de_analysis(data_normalized, %s, measure = 'Area')", contrasts[[nm]])))
  de <- as.data.frame(de)
  utils::write.csv(de, file.path(out_dir, paste0("lipidr_", nm, ".csv")), row.names = FALSE)
  message(nm, ": ", nrow(de), " rows; columns: ", paste(names(de), collapse = ", "))
}
