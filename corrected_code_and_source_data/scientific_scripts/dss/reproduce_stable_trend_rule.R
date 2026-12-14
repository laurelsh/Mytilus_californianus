# Minimal reproduction of the approved plotting/trend-classification rule.
# This does not fit DSS, change its tests or select a new union.
stable_trend <- function(Young, Intermediate, Old, tolerance = 1e-12) {
  stopifnot(length(Young) == length(Intermediate), length(Young) == length(Old),
            length(tolerance) == 1L, is.finite(tolerance), tolerance >= 0)
  result <- rep("Flat/Irregular", length(Young))
  valid <- is.finite(Young) & is.finite(Intermediate) & is.finite(Old)
  increasing <- valid & (Intermediate - Young > tolerance) &
    (Old - Intermediate > tolerance) & (Old - Young >= 0.10)
  decreasing <- valid & (Young - Intermediate > tolerance) &
    (Intermediate - Old > tolerance) & (Young - Old >= 0.10)
  result[which(increasing)] <- "Increasing"
  result[which(decreasing)] <- "Decreasing"
  result
}

# Example use after reading the native 17-digit export:
# d <- read.delim(gzfile("DML_union_fdr05_complete_plot_data.tsv.gz"),
#                 check.names = FALSE, stringsAsFactors = FALSE)
# d$native_trend <- d$trend
# d$trend <- stable_trend(d$Young_mean, d$Intermediate_mean, d$Old_mean)
# table(d$trend)
# Expected: Decreasing 1910; Flat/Irregular 16820; Increasing 1506.
# The pinned, audited Python script additionally writes the source checksums,
# exact field-preservation checks, three-locus ledger and derived summaries.
