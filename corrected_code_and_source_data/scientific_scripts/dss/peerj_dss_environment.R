#!/usr/bin/env Rscript
# Read-only environment identity export. This performs no fit and loads no BSseq data.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: peerj_dss_environment.R NEW_OUTPUT_DIRECTORY")
out <- path.expand(args[1L])
if (file.exists(out) || !dir.create(out, recursive = TRUE)) stop("Environment output must be a fresh directory")
packages <- c("bsseq", "DSS", "GenomicRanges", "GenomicFeatures", "txdbmaker",
  "IRanges", "GenomeInfoDb", "S4Vectors", "SummarizedExperiment", "AnnotationDbi", "jsonlite")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
write.table(data.frame(package = packages, version = vapply(packages,
  function(p) as.character(utils::packageVersion(p)), "")),
  file.path(out, "package_versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
source_functions <- c("DMLfit.multiFactor", "DMLfit.multiFactor.engine", "DMLfit.oneCG",
  "DMLtest.multiFactor", "DMLtest.multiFactor.coef")
source_text <- unlist(lapply(source_functions, function(nm) {
  if (!exists(nm, envir = asNamespace("DSS"), inherits = FALSE)) return(paste("MISSING", nm))
  c(paste0("# Installed DSS function: ", nm), deparse(get(nm, envir = asNamespace("DSS"))), "")
}))
writeLines(source_text, file.path(out, "installed_DSS_functions.R.txt"))
writeLines(R.version.string, file.path(out, "R_version.txt"))
cat("DSS environment identity export complete.\n")
