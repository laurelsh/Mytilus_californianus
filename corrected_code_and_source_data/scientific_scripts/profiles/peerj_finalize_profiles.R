#!/usr/bin/env Rscript
# Author-confirmed choices: summed TPM for Fig. 1, MC24 throughout Fig. 2.
# Rscript peerj_finalize_profiles.R --preflight
# Rscript peerj_finalize_profiles.R PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR

needed <- c("bsseq", "GenomicRanges", "IRanges", "S4Vectors", "rtracklayer",
  "dplyr", "jsonlite")
context <- new.env(parent = emptyenv()); context$out <- NULL
load_packages <- function() {
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages({ library(bsseq); library(GenomicRanges); library(dplyr) })
}
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
fingerprint <- function(paths) {
  info <- file.info(paths)
  data.frame(path = paths, bytes = info$size,
    modified_UTC = format(info$mtime, tz = "UTC", usetz = TRUE),
    MD5 = unname(tools::md5sum(paths)), stringsAsFactors = FALSE)
}
category_sum <- function(x) ifelse(is.na(x), NA_character_,
  ifelse(x < 1, "Low", ifelse(x <= 10, "Intermediate", "High")))
region_mean <- function(obj, regions, sample_name) {
  if (!nrow(obj)) return(rep(NA_real_, length(regions)))
  ans <- as.matrix(bsseq::getMeth(obj, regions = regions, type = "raw", what = "perRegion"))
  if (!identical(dim(ans), c(length(regions), 1L))) stop("Unexpected regional matrix dimensions")
  as.numeric(ans[, 1])
}
profile_chunk <- function(obj, genes, sample_name) {
  tile_region <- function(gr, n, label) {
    bins <- unlist(GenomicRanges::tile(gr, n = n), use.names = FALSE)
    bins$gene_id <- rep(genes$gene_id, each = n)
    bins$bin_index <- rep(seq_len(n), times = length(genes))
    bins$region <- label
    bins$gene_strand <- rep(as.character(strand(genes)), each = n)
    bins
  }
  bins <- c(tile_region(GenomicRanges::promoters(genes, upstream = 2000, downstream = 0), 20L, "upstream"),
    tile_region(genes, 100L, "body"),
    tile_region(GenomicRanges::flank(genes, width = 2000, start = FALSE), 20L, "downstream"))
  nb <- ifelse(bins$region == "body", 100L, 20L)
  bi <- ifelse(bins$gene_strand == "-", nb + 1L - bins$bin_index, bins$bin_index)
  bg <- bi + ifelse(bins$region == "upstream", 0L, ifelse(bins$region == "body", 20L, 120L))
  data.frame(gene_id = bins$gene_id, bin_index = as.integer(bi), region = bins$region,
    gene = bins$gene_strand, methylation = region_mean(obj, bins, sample_name),
    sample = sample_name, bin_global = as.integer(bg), stringsAsFactors = FALSE)
}
summarize_profile <- function(df) {
  # Each gene contributes at most one observation to each distinct bin.
  df %>% filter(!is.na(group)) %>% group_by(group, bin_global) %>% summarise(
    n_total = n(), n_unique_genes = n_distinct(gene_id),
    n_finite = sum(is.finite(methylation)),
    n_ordinary_NA = sum(is.na(methylation) & !is.nan(methylation)),
    n_NaN = sum(is.nan(methylation)),
    mean_meth = if (any(is.finite(methylation))) mean(methylation[is.finite(methylation)]) else NA_real_,
    sd_meth = if (sum(is.finite(methylation)) > 1L) sd(methylation[is.finite(methylation)]) else NA_real_,
    .groups = "drop") %>% mutate(
      sem = ifelse(n_finite > 1L, sd_meth / sqrt(n_finite), NA_real_),
      region = ifelse(bin_global <= 20L, "upstream", ifelse(bin_global <= 120L, "body", "downstream")),
      bin_index = bin_global - ifelse(region == "upstream", 0L, ifelse(region == "body", 20L, 120L)),
      upstream_center_bp = ifelse(region == "upstream", -2000 + (bin_index - .5) * 100, NA_real_),
      body_center_percent = ifelse(region == "body", bin_index - .5, NA_real_),
      downstream_center_bp = ifelse(region == "downstream", (bin_index - .5) * 100, NA_real_))
}
native_preflight <- function() {
  toy <- bsseq::BSseq(chr = rep("toy", 3), pos = c(3010L, 3020L, 3030L),
    M = matrix(c(0L, 4L, 0L), 3, 1), Cov = matrix(c(1L, 4L, 0L), 3, 1), sampleNames = "MC24_test")
  genes <- GenomicRanges::GRanges("toy", IRanges::IRanges(c(3001L, 4001L), c(3100L, 4100L)), strand = c("+", "-"))
  genes$gene_id <- c("plus", "minus")
  prof <- profile_chunk(toy, genes, "MC24_test")
  stopifnot(nrow(prof) == 280L, identical(sort(unique(prof$bin_global)), seq_len(140L)),
    prof$bin_index[prof$gene_id == "minus" & prof$region == "body"][1] == 100L,
    identical(unique(prof$sample), "MC24_test"),
    isTRUE(all.equal(region_mean(toy, genes[1], "MC24_test"), .5)))
  d <- data.frame(gene_id = c("a", "b", "c", "d"), group = "one", bin_global = 20L,
    methylation = c(0, 1, NA_real_, NaN))
  s <- summarize_profile(d)
  stopifnot(s$n_finite == 2L, s$n_unique_genes == 4L, s$n_ordinary_NA == 1L, s$n_NaN == 1L,
    isTRUE(all.equal(s$mean_meth, .5)), isTRUE(all.equal(s$sem, .5)),
    identical(category_sum(c(0, 1, 10, 11)), c("Low", "Intermediate", "Intermediate", "High")))
  cat("Native profile preflight passed: sample labels, strand/bin structure, site means, finite SEM, and expression boundaries.\n")
}

main <- function(args) {
  load_packages()
  if (identical(args, "--preflight")) { native_preflight(); return(invisible(NULL)) }
  if (length(args) != 3L) stop("Expected PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR")
  project <- normalizePath(args[1], mustWork = TRUE)
  followup <- normalizePath(args[2], mustWork = TRUE)
  out <- path.expand(args[3])
  if (file.exists(out)) stop("Output directory already exists: ", out)
  if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory")
  out <- normalizePath(out, mustWork = TRUE); context$out <- out
  reports <- file.path(out, "reports"); dir.create(reports)
  data_dir <- file.path(out, "data"); dir.create(data_dir)
  success <- FALSE
  on.exit(if (!success) writeLines("Profile finalization failed; see stage log", file.path(out, "FAILED.txt")), add = TRUE)
  write_report <- function(x, name) {
    # Explicit 17-significant-digit numeric serialization preserves rank/threshold distinctions.
    z <- as.data.frame(x)
    for (nm in names(z)) if (is.double(z[[nm]]))
      z[[nm]] <- ifelse(is.na(z[[nm]]), NA_character_, sprintf("%.17g", z[[nm]]))
    con <- if (grepl("\\.gz$", name)) gzfile(file.path(reports, name), "wt") else file(file.path(reports, name), "wt")
    on.exit(close(con))
    write.table(z, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  }
  native_preflight()
  status <- jsonlite::fromJSON(file.path(followup, "run_status.json"), simplifyVector = FALSE)
  if (!identical(status$status, "completed") || !identical(status$selected_mask$policy, "inclusive_ALT") ||
      !isTRUE(status$selected_mask$legacy_physical_union_identity_verified)) stop("Follow-up lacks verified inclusive-mask completion")
  policy <- jsonlite::fromJSON(file.path(followup, basename(dirname(status$mask_policy_report)), "summary.json"), simplifyVector = FALSE)
  if (!isTRUE(policy$selection_allowed) ||
      !isTRUE(policy$comparisons$legacy_vs_inclusive$equal_physical_union) ||
      policy$comparisons$legacy_vs_inclusive$totals$symmetric_difference_bp != 0) stop("Mask equality gate not recorded")
  new6 <- file.path(followup, "corrected_inputs", "bsseq_snp_masked.RData")
  obj_manifest <- read_tsv(file.path(followup, "corrected_inputs", "corrected_object_files.tsv"))
  record <- obj_manifest[basename(obj_manifest$file) == basename(new6), , drop = FALSE]
  if (nrow(record) != 1L || record$loci != 23536296L || record$samples != 6L ||
      unname(tools::md5sum(new6)) != record$MD5) stop("New6 checksum or manifest mismatch")
  prior_reports <- file.path(followup, "regional_analysis", "reports")
  manifest <- read_tsv(file.path(prior_reports, "input_manifest.tsv"))
  gff_row <- manifest[basename(manifest$file) == "GCF_021869535.1_genomic.gff", , drop = FALSE]
  if (nrow(gff_row) != 1L || !file.exists(gff_row$file) || unname(tools::md5sum(gff_row$file)) != gff_row$MD5)
    stop("Annotation differs from completed regional run")
  gff_path <- gff_row$file
  profile_path <- file.path(followup, "regional_analysis", "data", "df_profile_MC09.rds")
  expression_path <- file.path(prior_reports, "profile_gene_expression_categories.tsv.gz")
  state_path <- file.path(prior_reports, "regional_methylation_expression_states.tsv.gz")
  baseline_path <- file.path(prior_reports, "profile_MC09_by_expression_finite_SEM.tsv")
  before <- fingerprint(c(new6, gff_path, profile_path, expression_path, state_path, baseline_path))
  write_report(before, "input_manifest.tsv")
  expression <- read_tsv(expression_path)
  states <- read_tsv(state_path)
  if (anyDuplicated(expression$gene_id) || anyDuplicated(states$gene)) stop("Duplicate gene IDs in completed tables")
  expression$category_sum_final <- category_sum(expression$tpm_sum_06)
  # Categories are calculated from quantification values; native state labels are preserved.
  # Do not recalculate threshold states from rounded regional TSV methylation values.
  map <- expression %>% dplyr::select(gene_id, tpm_max_05, tpm_sum_06,
    category_max_original_cut, category_sum_final) %>%
    left_join(states %>% dplyr::select(gene, state_AB_MC24_strict, state_C_six_mean_inclusive), by = c("gene_id" = "gene"))
  if (nrow(map) != 26243L) stop("Unexpected profile gene universe")
  write_report(map, "final_figure_gene_group_map.tsv.gz")
  write_report(map %>% count(category_sum_final, .drop = FALSE), "Figure1_summed_TPM_gene_counts.tsv")
  write_report(map %>% count(state_AB_MC24_strict, .drop = FALSE), "Figure2_MC24_state_gene_counts.tsv")
  write_report(map %>% count(category_max_original_cut, category_sum_final, .drop = FALSE), "Figure1_expression_category_changes.tsv")

  cat("Validating the completed MC09 profile against its native-R summary.\n")
  profile09 <- readRDS(profile_path)
  required <- c("gene_id", "bin_index", "region", "gene", "methylation", "sample", "bin_global", "expr_cat")
  if (!identical(names(profile09), required) || nrow(profile09) != 3674020L ||
      !identical(unique(as.character(profile09$sample)), "M44-9-1yr") ||
      any(is.infinite(profile09$methylation))) stop("Unexpected completed MC09 profile schema")
  if (!setequal(unique(profile09$gene_id), map$gene_id)) stop("MC09 profile gene universe differs from mapping")
  validate_bins <- function(p) {
    if (anyDuplicated(paste(p$gene_id, p$bin_global, sep = ":"))) stop("Duplicate gene/bin observation")
    if (!identical(sort(unique(p$bin_global)), seq_len(140L)) || any(table(p$gene_id) != 140L))
      stop("Expected exactly 140 distinct bins for every profile gene")
  }
  validate_bins(profile09)
  profile09$group <- profile09$expr_cat
  baseline_new <- summarize_profile(profile09)
  baseline_old <- read_tsv(baseline_path)
  ix <- match(paste(baseline_new$group, baseline_new$bin_global), paste(baseline_old$expr_cat, baseline_old$bin_global))
  if (anyNA(ix) || nrow(baseline_new) != nrow(baseline_old)) stop("MC09 baseline group/bin mismatch")
  if (any(baseline_new$n_finite != baseline_old$n_finite[ix]) ||
      any(abs(baseline_new$mean_meth - baseline_old$mean_meth[ix]) > 1e-12, na.rm = TRUE) ||
      any(abs(baseline_new$sd_meth - baseline_old$sd_meth[ix]) > 1e-12, na.rm = TRUE)) stop("MC09 profile does not reproduce completed summary")
  write_report(baseline_new, "Figure1_MC09_max_TPM_sensitivity.tsv")
  profile09$group <- map$category_sum_final[match(profile09$gene_id, map$gene_id)]
  final1 <- summarize_profile(profile09)
  if (any(final1$n_total != final1$n_unique_genes)) stop("Repeated gene observations in Figure 1 bins")
  write_report(final1, "Figure1_MC09_summed_TPM_final.tsv")
  write_report(final1 %>% filter((region == "upstream" & bin_index >= 17L) |
    (region == "body" & bin_index <= 3L)), "Figure1_TSS_zoom_final.tsv")
  profile09$group <- map$state_C_six_mean_inclusive[match(profile09$gene_id, map$gene_id)]
  write_report(summarize_profile(profile09), "Figure2C_MC09_six_mean_states_sensitivity.tsv")
  profile09$group <- map$state_AB_MC24_strict[match(profile09$gene_id, map$gene_id)]
  write_report(summarize_profile(profile09), "Figure2C_MC09_MC24_states_sensitivity.tsv")
  rm(profile09, baseline_new, baseline_old); invisible(gc())

  cat("Computing the MC24 profile from the verified corrected object.\n")
  env <- new.env(parent = emptyenv()); load(new6, envir = env)
  if (!exists("BSseq_obj_masked", envir = env, inherits = FALSE)) stop("New6 object name not found")
  obj <- env$BSseq_obj_masked; rm(env)
  prov <- S4Vectors::metadata(obj)$peerj_coordinate_and_mask_rebuild
  samples <- c("M44-9-1yr", "M46-14-4yr", "M47-15-6yr", "M48-18-8yr", "M49-19-8yr", "M50-24-1yr")
  if (!methods::is(obj, "BSseq") || !identical(colnames(obj), samples) || nrow(obj) != record$loci ||
      !isTRUE(prov$legacy_coordinate_identity) ||
      !identical(prov$coordinate_conversion, "one-based C = original stored position + 1") ||
      !identical(prov$raw_variant_site_mask_MD5, "3712ea45281f15823d79f28fa7791c28")) stop("New6 provenance mismatch")
  gff <- rtracklayer::import(gff_path)
  genes <- gff[gff$type == "gene" & !is.na(gff$gene_biotype) & gff$gene_biotype == "protein_coding"]
  genes$gene_id <- paste0("gene-", genes$gene)
  if (anyDuplicated(genes$gene_id) || !setequal(genes$gene_id, map$gene_id)) stop("Annotation/profile gene universe mismatch")
  rm(gff); invisible(gc())
  seqs <- unique(as.character(seqnames(genes))); pieces <- vector("list", length(seqs))
  for (k in seq_along(seqs)) {
    idx <- which(seqnames(obj) == seqs[k]); gi <- which(seqnames(genes) == seqs[k])
    cat(sprintf("MC24 sequence %d/%d %s: %d genes\n", k, length(seqs), seqs[k], length(gi)))
    small <- obj[idx, "M50-24-1yr", drop = FALSE]
    pieces[[k]] <- profile_chunk(small, genes[gi], "M50-24-1yr")
    rm(small, idx); if (k %% 10L == 0L) invisible(gc())
  }
  rm(obj); invisible(gc())
  profile24 <- bind_rows(pieces); rm(pieces); invisible(gc())
  profile24$expr_cat <- map$category_sum_final[match(profile24$gene_id, map$gene_id)]
  validate_bins(profile24)
  if (nrow(profile24) != 3674020L || any(is.infinite(profile24$methylation))) stop("Invalid MC24 profile")
  saveRDS(profile24, file.path(data_dir, "df_profile_MC24.rds"))
  profile24$group <- map$state_AB_MC24_strict[match(profile24$gene_id, map$gene_id)]
  final2 <- summarize_profile(profile24)
  if (any(final2$n_total != final2$n_unique_genes)) stop("Repeated gene observations in Figure 2 bins")
  write_report(final2, "Figure2C_MC24_MC24_states_final.tsv")
  profile24$group <- map$state_C_six_mean_inclusive[match(profile24$gene_id, map$gene_id)]
  write_report(summarize_profile(profile24), "Figure2C_MC24_six_mean_states_sensitivity.tsv")
  write_report(data.frame(metric = c("MC24_profile_rows", "MC24_profile_genes", "MC24_finite_values",
    "MC24_ordinary_NA", "MC24_NaN", "Figure1_expression_classified_genes", "Figure2_state_classified_genes"),
    value = c(nrow(profile24), n_distinct(profile24$gene_id), sum(is.finite(profile24$methylation)),
      sum(is.na(profile24$methylation) & !is.nan(profile24$methylation)), sum(is.nan(profile24$methylation)),
      sum(!is.na(map$category_sum_final)), sum(!is.na(map$state_AB_MC24_strict)))), "key_counts.tsv")
  after <- fingerprint(before$path); write_report(after, "input_manifest_after.tsv")
  if (!identical(before, after)) stop("Source input changed during profile finalization")
  capture.output(sessionInfo(), file = file.path(reports, "sessionInfo.txt"))
  writeLines(c("AUTHOR-CONFIRMED PRIMARY FIGURE DEFINITIONS, 11 December 2026",
    "Figure 1 uses MC09 methylation profiles and summed mapped transcript TPM per gene.",
    "Expression groups: Low TPM<1; Intermediate 1<=TPM<=10; High TPM>10.",
    "Figure 2 uses MC24 for regional state assignments and panel C profiles.",
    "States retain strict <0.1/>0.1 boundaries; native state labels are retained without recalculating them from rounded TSV values.",
    "Each profile has 140 separate bins; TSS/TTS boundary bins are not pooled into repeated-gene observations.",
    "SEM uses finite gene observations separately within each bin. No bin imputation or extra depth threshold is introduced.",
    "The validated existing MC09 profile is reused; MC24 is freshly calculated from the verified corrected six-specimen object.",
    "Earlier expression/state/specimen definitions are exported as labeled sensitivity comparisons.",
    "These are figure-ready numerical summaries. Publication figure files are prepared after all returned outputs are reviewed."),
    file.path(reports, "README_final_figure_definitions.txt"))
  writeLines("Profile finalization completed; figure summaries require review", file.path(out, "COMPLETED.txt"))
  success <- TRUE
  cat("Profile finalization completed:", out, "\n")
}
tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) {
  if (!is.null(context$out)) writeLines(conditionMessage(e), file.path(context$out, "FAILED.txt"))
  message("ERROR: ", conditionMessage(e)); quit(status = 1L)
})
