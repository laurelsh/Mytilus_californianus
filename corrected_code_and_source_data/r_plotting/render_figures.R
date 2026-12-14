#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Expected package directory, input directory and output directory.")
package_dir <- normalizePath(args[[1]], mustWork = TRUE)
data_root <- normalizePath(args[[2]], mustWork = TRUE)
out_dir <- normalizePath(args[[3]], mustWork = TRUE)
options(warn = 1)
required <- c("ggplot2", "patchwork", "scales", "pheatmap", "ggplotify", "MASS", "viridisLite", "gtable")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R plotting packages: ", paste(missing, collapse = ", "),
                         ". Use the R environment that ran the original figure notebooks.")
if (!isTRUE(capabilities("cairo"))) stop("The R environment needs Cairo PDF/PNG support.")
dir.create(file.path(out_dir, "qa"), showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
write.table(data.frame(package = required, version = vapply(required, function(p) as.character(packageVersion(p)), character(1))),
            file.path(out_dir, "qa", "R_plotting_package_versions.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
source(file.path(package_dir, "render_figures_1_2.R"), local = TRUE)
source(file.path(package_dir, "render_figures_s1_s4.R"), local = TRUE)
source(file.path(package_dir, "render_figures_4_s3.R"), local = TRUE)
message("Drawing Figures 1 and 2 from completed corrected tables.")
render_figures_1_2(data_root, out_dir)
message("Drawing Figures S1 and S4 from completed corrected tables.")
render_figures_s1_s4(data_root, out_dir)
message("Drawing Figures 4 and S3 from recorded display selections and completed results.")
render_figures_4_s3(data_root, out_dir)
expected <- c("Figure1_corrected", "Figure2_corrected", "Figure_4_corrected",
              "Figure_S1_corrected", "Figure_S3_corrected", "Figure_S4_all_transcripts_sensitivity")
for (stem in expected) {
  for (extension in c("pdf", "png")) {
    p <- file.path(out_dir, paste0(stem, ".", extension))
    if (!file.exists(p) || file.info(p)$size <= 0) stop("Expected figure export missing or empty: ", p)
  }
}
writeLines(c("All six R figure exports completed.",
             "Input data, model fits, group assignments and recorded display selections were not changed.",
             "The exported PDFs still require visual review before replacing publication files."),
           file.path(out_dir, "COMPLETED.txt"))
message("All six figures exported. Scientific analyses were not rerun.")
