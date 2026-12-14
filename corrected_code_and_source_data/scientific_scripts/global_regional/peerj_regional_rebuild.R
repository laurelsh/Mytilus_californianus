#!/usr/bin/env Rscript
# Rebuild notebook 05/06 calculations in a NEW directory from verified new6.
# No DSS fits, S1 feature reconstruction, old-result cache reads, or final figures.
# Usage: Rscript peerj_regional_rebuild.R PROJECT VERIFIED_NEW6 NEW_OUTPUT_DIR
# Small native API checks: Rscript peerj_regional_rebuild.R --preflight

required_packages <- c("bsseq", "GenomicRanges", "IRanges", "S4Vectors",
  "GenomeInfoDb", "SummarizedExperiment", "rtracklayer", "tximport",
  "dplyr", "tidyr", "tibble", "stringr", "ppcor")
run_context <- new.env(parent = emptyenv())
run_context$log_path <- NULL
load_packages <- function() {
  missing <- required_packages[!vapply(required_packages, requireNamespace,
    logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages({
    library(bsseq); library(GenomicRanges); library(dplyr)
    library(tidyr); library(tibble)
  })
}

state_strict <- function(p, b) {
  ans <- rep(NA_character_, length(p))
  ok <- is.finite(p) & is.finite(b)
  ans[ok & p < .1 & b < .1] <- "Low Prom, Low Body"
  ans[ok & p < .1 & b > .1] <- "Low Prom, High Body"
  ans[ok & p > .1 & b < .1] <- "High Prom, Low Body"
  ans[ok & p > .1 & b > .1] <- "High Prom, High Body"
  ans
}
state_inclusive <- function(p, b) {
  ans <- rep(NA_character_, length(p))
  ok <- is.finite(p) & is.finite(b)
  ans[ok & p < .1 & b < .1] <- "Low Prom, Low Body"
  ans[ok & p < .1 & b >= .1] <- "Low Prom, High Body"
  ans[ok & p >= .1 & b < .1] <- "High Prom, Low Body"
  ans[ok & p >= .1 & b >= .1] <- "High Prom, High Body"
  ans
}
notebook_category <- function(tpm) {
  as.character(cut(tpm, c(-Inf, 1, 10, Inf),
    labels = c("Low", "Intermediate", "High")))
}
manuscript_category <- function(tpm) {
  ifelse(is.na(tpm), NA_character_,
    ifelse(tpm < 1, "Low", ifelse(tpm <= 10, "Intermediate", "High")))
}

# Package getMeth is retained: an unweighted mean of per-CpG M/Cov values.
region_matrix <- function(obj, regions, sample_names) {
  if (!length(regions)) return(matrix(numeric(), 0, length(sample_names),
    dimnames = list(NULL, sample_names)))
  if (!nrow(obj)) return(matrix(NA_real_, length(regions), length(sample_names),
    dimnames = list(NULL, sample_names)))
  ans <- as.matrix(bsseq::getMeth(obj, regions = regions,
    type = "raw", what = "perRegion"))
  if (!identical(dim(ans), c(length(regions), length(sample_names))))
    stop("Unexpected getMeth perRegion dimensions.")
  colnames(ans) <- sample_names
  ans
}

make_profile_chunk <- function(obj_mc09, genes) {
  tile_region <- function(gr, n, label) {
    ans <- unlist(GenomicRanges::tile(gr, n = n), use.names = FALSE)
    ans$gene_id <- rep(genes$gene_id, each = n)
    ans$bin_index <- rep(seq_len(n), times = length(genes))
    ans$region <- label
    ans$gene_strand <- rep(as.character(strand(genes)), each = n)
    ans
  }
  upstream <- GenomicRanges::promoters(genes, upstream = 2000, downstream = 0)
  downstream <- GenomicRanges::flank(genes, width = 2000, start = FALSE)
  bins <- c(tile_region(upstream, 20, "upstream"),
    tile_region(genes, 100, "body"), tile_region(downstream, 20, "downstream"))
  nbin <- ifelse(bins$region == "body", 100L, 20L)
  bi <- ifelse(bins$gene_strand == "-", nbin + 1L - bins$bin_index,
    bins$bin_index)
  bg <- bi + ifelse(bins$region == "upstream", 0L,
    ifelse(bins$region == "body", 20L, 120L))
  data.frame(gene_id = bins$gene_id, bin_index = as.integer(bi),
    region = bins$region, gene = bins$gene_strand,
    methylation = as.numeric(region_matrix(obj_mc09, bins, "M44-9-1yr")[, 1]),
    sample = "M44-9-1yr", bin_global = as.integer(bg),
    stringsAsFactors = FALSE)
}

profile_summary <- function(dat, group_columns) {
  # n_total and n_not_nan reproduce the historical denominator for comparison.
  # n_finite is the denominator for the corrected SEM. No bin values are imputed.
  dat %>% group_by(across(all_of(group_columns))) %>% summarise(
    n_total = n(), n_ordinary_NA = sum(is.na(methylation) & !is.nan(methylation)),
    n_NaN = sum(is.nan(methylation)), n_finite = sum(is.finite(methylation)),
    n_unique_genes_total = n_distinct(gene_id),
    n_unique_genes_finite = n_distinct(gene_id[is.finite(methylation)]),
    mean_meth = if (any(is.finite(methylation)))
      mean(methylation[is.finite(methylation)]) else NA_real_,
    sd_meth = if (sum(is.finite(methylation)) >= 2L)
      sd(methylation[is.finite(methylation)]) else NA_real_,
    .groups = "drop") %>% mutate(
      n_not_nan = n_total - n_NaN,
      sem_finite = ifelse(n_finite > 1L, sd_meth / sqrt(n_finite), NA_real_),
      sem_historical_denominator = ifelse(n_finite > 1L,
        sd_meth / sqrt(n_not_nan), NA_real_),
      sem_denominator_factor = ifelse(n_finite > 1L,
        sqrt(n_not_nan / n_finite), NA_real_))
}

native_preflight <- function() {
  toy <- bsseq::BSseq(chr = rep("toy", 3), pos = c(3010L, 3020L, 3030L),
    M = matrix(c(0L, 4L, 0L), 3, 1),
    Cov = matrix(c(1L, 4L, 0L), 3, 1), sampleNames = "M44-9-1yr")
  regions <- GenomicRanges::GRanges("toy",
    IRanges::IRanges(c(3001L, 3100L), c(3050L, 3150L)))
  got <- region_matrix(toy, regions, "M44-9-1yr")
  stopifnot(isTRUE(all.equal(unname(got[1, 1]), .5)), is.na(got[2, 1]))
  toy_two <- bsseq::BSseq(chr = rep("toy", 3), pos = c(3010L, 3020L, 3030L),
    M = matrix(c(0L, 4L, 0L, 1L, 0L, 0L), 3, 2),
    Cov = matrix(c(1L, 4L, 0L, 1L, 1L, 0L), 3, 2),
    sampleNames = c("M44-9-1yr", "preflight_second"))
  got_two <- region_matrix(toy_two, regions[1], colnames(toy_two))
  stopifnot(identical(dim(got_two), c(1L, 2L)),
    isTRUE(all.equal(unname(got_two[1, ]), c(.5, .5))))
  genes <- GenomicRanges::GRanges("toy",
    IRanges::IRanges(c(3001L, 4001L), c(3100L, 4100L)), strand = c("+", "-"))
  genes$gene_id <- c("gene-plus", "gene-minus")
  prof <- make_profile_chunk(toy, genes)
  stopifnot(nrow(prof) == 280L,
    identical(sort(unique(prof$bin_global)), seq_len(140L)),
    prof$bin_index[prof$gene_id == "gene-minus" & prof$region == "body"][1] == 100L)
  check <- data.frame(gene_id = c("a", "b", "c", "d"),
    grp = "one", methylation = c(0, 1, NA_real_, NaN))
  sm <- profile_summary(check, "grp")
  stopifnot(sm$n_finite == 2, sm$n_ordinary_NA == 1, sm$n_NaN == 1,
    isTRUE(all.equal(sm$mean_meth, .5)), isTRUE(all.equal(sm$sem_finite, .5)),
    isTRUE(all.equal(sm$sem_historical_denominator, sqrt(.5) / sqrt(3))))
  stopifnot(is.na(state_strict(.1, .2)),
    identical(state_inclusive(.1, .2), "High Prom, High Body"),
    identical(notebook_category(1), "Low"),
    identical(manuscript_category(1), "Intermediate"))
  cat("Native preflight passed: getMeth weighting/empty regions, tiling and strand, finite SEM, thresholds.\n")
}

input_record <- function(paths) {
  fi <- file.info(paths)
  data.frame(file = paths, bytes = fi$size,
    modified_UTC = format(fi$mtime, tz = "UTC", usetz = TRUE),
    MD5 = unname(tools::md5sum(paths)), stringsAsFactors = FALSE)
}

main <- function(args) {
  load_packages()
  if (identical(args, "--preflight")) { native_preflight(); return(invisible(NULL)) }
  if (length(args) != 3L)
    stop("Usage: Rscript peerj_regional_rebuild.R PROJECT VERIFIED_NEW6 NEW_OUTPUT_DIR")
  project <- normalizePath(args[1], mustWork = TRUE)
  new6 <- normalizePath(args[2], mustWork = TRUE)
  out <- path.expand(args[3])
  if (file.exists(out)) stop("Output directory already exists; provide a new directory: ", out)
  if (!dir.create(out, recursive = TRUE)) stop("Could not create output directory: ", out)
  out <- normalizePath(out, mustWork = TRUE)
  reports <- file.path(out, "reports"); dir.create(reports)
  data_out <- file.path(out, "data"); dir.create(data_out)
  log <- file(file.path(reports, "regional_rebuild.log"), open = "wt")
  run_context$log_path <- file.path(reports, "regional_rebuild.log")
  sink(log, split = TRUE); sink(log, type = "message")
  on.exit({ sink(type = "message"); sink(); close(log) }, add = TRUE)
  writeLines("RUNNING", file.path(out, "STATUS.txt"))
  success <- FALSE
  on.exit(if (!success) {
    writeLines("FAILED; see reports/regional_rebuild.log", file.path(out, "STATUS.txt"))
    writeLines("Regional/profile computation did not complete; see reports/regional_rebuild.log",
      file.path(out, "FAILED.txt"))
  }, add = TRUE)
  write_tsv <- function(x, filename) {
    write.table(as.data.frame(x), file.path(reports, filename), sep = "\t",
      quote = FALSE, row.names = FALSE, na = "NA")
  }
  write_gz <- function(x, filename) {
    con <- gzfile(file.path(reports, filename), "wt")
    on.exit(close(con))
    write.table(as.data.frame(x), con, sep = "\t", quote = FALSE,
      row.names = FALSE, na = "NA")
  }
  find_input <- function(relative) {
    candidates <- unique(c(file.path(project, "data", relative),
      file.path(project, relative), file.path(project, "1", "data", relative),
      file.path(project, "1", relative)))
    found <- candidates[file.exists(candidates) & !dir.exists(candidates)]
    if (!length(found)) stop("Required input not found: ", relative)
    if (length(found) > 1L && length(unique(unname(tools::md5sum(found)))) > 1L)
      stop("Different copies of input found; resolve provenance before rerun: ",
        paste(found, collapse = "; "))
    normalizePath(found[1], mustWork = TRUE)
  }
  native_preflight()
  cat("Project:", project, "\nVerified new6:", new6, "\nOutput:", out, "\n")
  gff_file <- find_input("GCF_021869535.1_genomic.gff")
  quant_file <- find_input(file.path("salmon_quant", "quant.sf"))
  manifest_before <- input_record(c(new6, gff_file, quant_file))
  write_tsv(manifest_before, "input_manifest.tsv")
  write_tsv(data.frame(package = required_packages,
    version = vapply(required_packages, function(p) as.character(utils::packageVersion(p)), "")),
    "package_versions.tsv")

  env <- new.env(parent = emptyenv()); loaded <- load(new6, envir = env)
  if (!"BSseq_obj_masked" %in% loaded) stop("New6 lacks BSseq_obj_masked.")
  obj <- env$BSseq_obj_masked; rm(env)
  if (!methods::is(obj, "BSseq")) stop("Input object is not BSseq.")
  samples <- c("M44-9-1yr", "M46-14-4yr", "M47-15-6yr",
    "M48-18-8yr", "M49-19-8yr", "M50-24-1yr")
  if (!identical(colnames(obj), samples)) stop("Unexpected specimen order/names in new6.")
  prov <- S4Vectors::metadata(obj)$peerj_coordinate_and_mask_rebuild
  if (is.null(prov) || !identical(prov$coordinate_conversion,
      "one-based C = original stored position + 1") ||
      !isTRUE(prov$legacy_coordinate_identity))
    stop("Missing verified reconstruction provenance in new6. Do not use the legacy object.")
  if (length(prov$retained_loci) != 1L || !isTRUE(prov$retained_loci == nrow(obj)))
    stop("New6 row count does not match its reconstruction provenance.")
  capture.output(str(prov), file = file.path(reports, "new6_provenance.txt"))
  cat("New6 rows:", nrow(obj), " Specimens:", paste(samples, collapse = ", "), "\n")
  gff <- rtracklayer::import(gff_file)
  gff_df <- as.data.frame(gff)
  needed <- c("type", "gene", "protein_id", "gene_biotype", "Name", "ID")
  if (!all(needed %in% names(gff_df))) stop("GFF lacks required notebook fields.")
  tx2gene <- gff_df %>% filter(type == "CDS", !is.na(protein_id), !is.na(gene)) %>%
    dplyr::select(protein_id, gene) %>% distinct()
  txi <- tximport::tximport(setNames(quant_file, "sample1"), type = "salmon", txOut = TRUE)
  if (ncol(txi$abundance) != 1L) stop("This module expects the original single RNA sample.")
  expr <- data.frame(tx_id = rownames(txi$abundance),
    tpm = as.numeric(txi$abundance[, 1]), stringsAsFactors = FALSE)
  if (any(!is.finite(expr$tpm)) || any(expr$tpm < 0)) stop("Invalid TPM values.")
  direct <- left_join(expr, tx2gene, by = c("tx_id" = "protein_id"))
  frac_direct <- mean(!is.na(direct$gene)); if (is.na(frac_direct)) frac_direct <- 0
  extracted <- expr %>% mutate(protein_id = stringr::str_extract(tx_id, "XP_\\d+\\.\\d+")) %>%
    left_join(tx2gene, by = "protein_id")
  # Unmapped records never match actual gene features; explicitly count then omit them.
  mapped05 <- extracted %>% filter(!is.na(gene)) %>% mutate(gene = paste0("gene-", gene))
  mapped06 <- (if (frac_direct < .10) extracted else direct) %>%
    filter(!is.na(gene)) %>% mutate(gene = paste0("gene-", gene))
  exp05 <- mapped05 %>% group_by(gene) %>% slice_max(tpm, n = 1, with_ties = FALSE) %>%
    summarise(tpm_max_05 = sum(tpm), top_protein_05 = first(protein_id), .groups = "drop")
  exp06 <- mapped06 %>% group_by(gene) %>%
    summarise(tpm_sum_06 = sum(tpm), mapped_rows_06 = n(), .groups = "drop")
  write_tsv(data.frame(metric = c("transcript_rows", "direct_mapped_fraction_after_join",
    "XP_unmapped_rows", "direct_unmapped_rows", "proteins_mapping_to_multiple_genes",
    "notebook06_uses_XP_fallback"), value = c(nrow(expr), frac_direct,
    sum(is.na(extracted$gene)), sum(is.na(direct$gene)),
    sum(table(tx2gene$protein_id) > 1L), as.integer(frac_direct < .10))),
    "expression_mapping_audit.tsv")
  expression_compare <- full_join(exp05, exp06, by = "gene") %>% mutate(
    category_max_original_cut = notebook_category(tpm_max_05),
    category_sum_same_cut = notebook_category(tpm_sum_06),
    category_max_manuscript_boundaries = manuscript_category(tpm_max_05),
    category_sum_manuscript_boundaries = manuscript_category(tpm_sum_06),
    tpm_max_equals_1 = tpm_max_05 == 1, tpm_sum_equals_1 = tpm_sum_06 == 1,
    tpm_max_equals_10 = tpm_max_05 == 10, tpm_sum_equals_10 = tpm_sum_06 == 10)
  write_gz(expression_compare, "expression_max_vs_sum_by_gene.tsv.gz")
  write_tsv(expression_compare %>% count(category_max_original_cut, category_sum_same_cut,
    .drop = FALSE), "expression_category_crosswalk_all_mapped.tsv")

  all_genes <- gff[gff$type == "gene"]
  gid <- dplyr::coalesce(as.character(all_genes$gene), as.character(all_genes$Name),
    as.character(all_genes$ID))
  keep <- !is.na(gid) & gid != ""
  all_genes <- all_genes[keep]; gid <- paste0("gene-", gid[keep])
  all_genes$gene_id <- gid
  # Notebook 06 calculates all ranges and keeps the first row for duplicate IDs.
  # Keeping the first before extraction is equivalent and avoids unnecessary work.
  dup_gene <- duplicated(gid)
  write_tsv(data.frame(gene = gid[dup_gene]), "regional_duplicate_gene_ids_first_retained.tsv")
  all_genes <- all_genes[!dup_gene]; gid <- all_genes$gene_id
  names(all_genes) <- gid
  profile_genes <- gff[gff$type == "gene" & !is.na(gff$gene_biotype) &
    gff$gene_biotype == "protein_coding"]
  profile_genes$gene_id <- paste0("gene-", profile_genes$gene)
  if (anyNA(profile_genes$gene) || anyDuplicated(profile_genes$gene_id))
    stop("Profile gene IDs are missing or duplicated; the original join needs review.")
  profile_genes$tpm <- exp05$tpm_max_05[match(profile_genes$gene_id, exp05$gene)]
  profile_genes$expr_cat <- notebook_category(profile_genes$tpm)
  profile_gene_info <- data.frame(gene_id = profile_genes$gene_id,
    sequence = as.character(seqnames(profile_genes)), start = start(profile_genes),
    end = end(profile_genes), strand = as.character(strand(profile_genes)),
    tpm_max_05 = profile_genes$tpm, expr_cat = profile_genes$expr_cat)
  profile_gene_info <- left_join(profile_gene_info,
    expression_compare %>% dplyr::select(-tpm_max_05, -top_protein_05),
    by = c("gene_id" = "gene"))
  write_gz(profile_gene_info, "profile_gene_expression_categories.tsv.gz")
  write_tsv(profile_gene_info %>% count(expr_cat, .drop = FALSE), "profile_expression_counts.tsv")
  write_tsv(profile_gene_info %>% count(category_max_original_cut, category_sum_same_cut,
    .drop = FALSE), "profile_expression_category_crosswalk.tsv")
  write_tsv(profile_gene_info %>% count(category_max_original_cut,
    category_max_manuscript_boundaries, .drop = FALSE), "profile_expression_boundary_crosswalk.tsv")

  body <- promoter <- matrix(NA_real_, length(all_genes), length(samples),
    dimnames = list(gid, samples))
  chroms <- union(as.character(seqnames(all_genes)), as.character(seqnames(profile_genes)))
  pieces <- vector("list", length(chroms))
  sequence_report <- vector("list", length(chroms))
  for (k in seq_along(chroms)) {
    chrom <- chroms[k]
    ix <- which(seqnames(obj) == chrom)
    ob <- obj[ix, , drop = FALSE]
    gi <- which(seqnames(all_genes) == chrom)
    pi <- which(seqnames(profile_genes) == chrom)
    cat(sprintf("Sequence %d/%d %s: %d CpGs, %d regional genes, %d profile genes\n",
      k, length(chroms), chrom, nrow(ob), length(gi), length(pi)))
    if (length(gi)) {
      body[gi, ] <- region_matrix(ob, all_genes[gi], samples)
      promoter[gi, ] <- region_matrix(ob,
        GenomicRanges::promoters(all_genes[gi], upstream = 150, downstream = 0), samples)
    }
    if (length(pi)) pieces[[k]] <- make_profile_chunk(ob[, "M44-9-1yr", drop = FALSE],
      profile_genes[pi])
    sequence_report[[k]] <- data.frame(sequence = chrom, CpGs = nrow(ob),
      regional_genes = length(gi), profile_genes = length(pi))
    rm(ob, ix); if (k %% 10L == 0L) invisible(gc())
  }
  write_tsv(bind_rows(sequence_report), "sequence_feature_counts.tsv")
  rm(obj, gff, gff_df, txi, direct, extracted, mapped05, mapped06); invisible(gc())
  gene_meth <- as.data.frame(body); names(gene_meth) <- paste0(samples, "_geneMeth")
  prox_meth <- as.data.frame(promoter); names(prox_meth) <- paste0(samples, "_proxMeth")
  regional_all <- data.frame(gene = gid, sequence = as.character(seqnames(all_genes)),
    start = start(all_genes), end = end(all_genes), strand = as.character(strand(all_genes)),
    gene_meth, prox_meth, check.names = FALSE)
  write_gz(regional_all, "regional_methylation_all_genes.tsv.gz")
  meth_expr <- regional_all %>% inner_join(exp06, by = "gene") %>% mutate(
    tpm = tpm_sum_06, expr_log = log10(tpm + 1),
    promoter = .data[["M50-24-1yr_proxMeth"]],
    gene_body = .data[["M50-24-1yr_geneMeth"]])
  meth_expr$mean_promoter_6 <- rowMeans(as.matrix(meth_expr[, paste0(samples, "_proxMeth")]),
    na.rm = TRUE)
  meth_expr$mean_gene_body_6 <- rowMeans(as.matrix(meth_expr[, paste0(samples, "_geneMeth")]),
    na.rm = TRUE)
  meth_expr$state_AB_MC24_strict <- state_strict(meth_expr$promoter, meth_expr$gene_body)
  meth_expr$state_C_six_mean_inclusive <- state_inclusive(meth_expr$mean_promoter_6,
    meth_expr$mean_gene_body_6)
  meth_expr$MC24_complete <- complete.cases(meth_expr[, c("promoter", "gene_body", "expr_log")])
  meth_expr$MC24_threshold_boundary <- meth_expr$MC24_complete &
    (meth_expr$promoter == .1 | meth_expr$gene_body == .1)
  write_gz(meth_expr, "regional_methylation_expression_states.tsv.gz")
  if (any(is.infinite(as.matrix(meth_expr[, c(paste0(samples, "_geneMeth"),
      paste0(samples, "_proxMeth"), "expr_log")])))) stop("Infinite regional/input values.")

  partial_pair <- function(d, label) {
    result <- data.frame(analysis = label, N = nrow(d),
      rho_promoter = NA_real_, p_promoter = NA_real_, statistic_promoter = NA_real_,
      rho_gene_body = NA_real_, p_gene_body = NA_real_, statistic_gene_body = NA_real_,
      status = "OK", warnings = "", stringsAsFactors = FALSE)
    if (nrow(d) < 4L || any(vapply(d[, c("expr_log", "promoter", "gene_body")],
        function(x) length(unique(x)) < 2L, logical(1)))) {
      result$status <- "Not estimable: insufficient observations or constant variable"
      return(result)
    }
    warnings <- character()
    got <- tryCatch(withCallingHandlers({
      pr <- ppcor::pcor.test(d$expr_log, d$promoter, d["gene_body"], method = "spearman")
      gb <- ppcor::pcor.test(d$expr_log, d$gene_body, d["promoter"], method = "spearman")
      list(pr = pr, gb = gb)
    }, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) e)
    if (inherits(got, "error")) { result$status <- conditionMessage(got); return(result) }
    result[1, c("rho_promoter", "p_promoter", "statistic_promoter",
      "rho_gene_body", "p_gene_body", "statistic_gene_body")] <-
      c(got$pr$estimate, got$pr$p.value, got$pr$statistic,
        got$gb$estimate, got$gb$p.value, got$gb$statistic)
    result$warnings <- paste(unique(warnings), collapse = " | ")
    if (length(warnings)) result$status <- "Completed with warnings; review"
    result
  }
  df <- meth_expr[meth_expr$MC24_complete, , drop = FALSE]
  all_stats <- partial_pair(df, "MC24_all_complete_genes")
  thresholds <- c(.05, .001, 1e-6)
  table_s3 <- bind_rows(lapply(thresholds, function(thr) {
    d <- df[df$promoter >= thr & df$gene_body >= thr, , drop = FALSE]
    cbind(threshold = thr, partial_pair(d, paste0("MC24_both_ge_", format(thr))))
  }))
  table_s2 <- bind_rows(lapply(samples, function(s) {
    d <- data.frame(expr_log = meth_expr$expr_log,
      promoter = meth_expr[[paste0(s, "_proxMeth")]],
      gene_body = meth_expr[[paste0(s, "_geneMeth")]])
    d <- d[complete.cases(d), , drop = FALSE]
    cbind(sample = s, partial_pair(d, "all_complete_genes"))
  }))
  write_tsv(all_stats, "MC24_partial_correlations.tsv")
  write_tsv(table_s3, "TableS3_threshold_sensitivity_unrounded.tsv")
  write_tsv(table_s2, "TableS2_per_sample_sensitivity_unrounded.tsv")
  if (nrow(df) < 5L) stop("Too few complete MC24 genes for interaction model.")
  model <- lm(expr_log ~ promoter * gene_body, data = df)
  model_summary <- summary(model)
  saveRDS(model, file.path(data_out, "MC24_interaction_model.rds"))
  coef_tab <- as.data.frame(coef(model_summary)) %>% rownames_to_column("term")
  write_tsv(coef_tab, "MC24_interaction_model_coefficients.tsv")
  write_tsv(data.frame(N = nobs(model), rank = model$rank, residual_df = df.residual(model),
    R_squared = model_summary$r.squared, adjusted_R_squared = model_summary$adj.r.squared,
    residual_sigma = model_summary$sigma,
    F = unname(model_summary$fstatistic[1]), numerator_df = unname(model_summary$fstatistic[2]),
    denominator_df = unname(model_summary$fstatistic[3]),
    F_p = pf(model_summary$fstatistic[1], model_summary$fstatistic[2],
      model_summary$fstatistic[3], lower.tail = FALSE)), "MC24_interaction_model_fit.tsv")
  capture.output(model_summary, file = file.path(reports, "MC24_interaction_model.txt"))
  write_tsv(meth_expr %>% count(state_AB_MC24_strict, .drop = FALSE), "state_AB_MC24_counts.tsv")
  write_tsv(meth_expr %>% count(state_C_six_mean_inclusive, .drop = FALSE),
    "state_C_six_mean_counts_all_expression_genes.tsv")
  write_tsv(meth_expr %>% count(state_AB_MC24_strict, state_C_six_mean_inclusive, .drop = FALSE),
    "state_AB_vs_C_crosswalk.tsv")
  write_tsv(meth_expr %>% filter(MC24_threshold_boundary) %>%
    dplyr::select(gene, promoter, gene_body, tpm, expr_log), "MC24_exact_0.1_boundary_genes.tsv")
  write_tsv(meth_expr %>% filter(!is.na(state_AB_MC24_strict)) %>%
    group_by(state_AB_MC24_strict) %>% summarise(N = n(),
      mean_expr_log = mean(expr_log), median_expr_log = median(expr_log),
      min_expr_log = min(expr_log), max_expr_log = max(expr_log),
      .groups = "drop"), "state_AB_expression_summaries.tsv")

  profile <- bind_rows(pieces); rm(pieces); invisible(gc())
  profile$expr_cat <- profile_gene_info$expr_cat[match(profile$gene_id, profile_gene_info$gene_id)]
  if (nrow(profile) != 140L * length(profile_genes) || any(is.infinite(profile$methylation)))
    stop("Profile dimensions or finite-value assumptions failed.")
  # Original eight-column profile schema, using the new object and original 05 categories.
  saveRDS(profile, file.path(data_out, "df_profile_MC09.rds"))
  expression_summary <- profile_summary(profile[!is.na(profile$expr_cat), ],
    c("expr_cat", "bin_global"))
  expression_summary$region <- ifelse(expression_summary$bin_global <= 20L, "upstream",
    ifelse(expression_summary$bin_global <= 120L, "body", "downstream"))
  expression_summary$bin_index <- expression_summary$bin_global -
    ifelse(expression_summary$region == "upstream", 0L,
      ifelse(expression_summary$region == "body", 20L, 120L))
  write_tsv(expression_summary, "profile_MC09_by_expression_finite_SEM.tsv")
  zoom <- expression_summary %>% filter((region == "upstream" & bin_index >= 17L) |
    (region == "body" & bin_index <= 3L)) %>% mutate(
      upstream_center_bp = ifelse(region == "upstream", -2000 + (bin_index - .5) * 100, NA_real_),
      body_center_percent = ifelse(region == "body", bin_index - .5, NA_real_))
  write_tsv(zoom, "profile_MC09_TSS_zoom_data_no_axis_clipping.tsv")
  profile$state <- meth_expr$state_C_six_mean_inclusive[match(profile$gene_id, meth_expr$gene)]
  state_profile_genes <- distinct(profile[, c("gene_id", "state")])
  write_tsv(state_profile_genes %>% count(state, .drop = FALSE),
    "state_C_counts_among_MC09_profile_genes.tsv")
  x_legacy <- c(seq(-2, 0, length.out = 20), seq(0, 2, length.out = 100),
    seq(2, 4, length.out = 20))
  profile$x_notebook06 <- x_legacy[profile$bin_global]
  classified <- profile[!is.na(profile$state), ]
  write_tsv(profile_summary(classified, c("state", "bin_global")),
    "profile_MC09_by_six_sample_state_by_bin_finite_SEM.tsv")
  write_tsv(profile_summary(classified, c("state", "x_notebook06")),
    "profile_MC09_by_six_sample_state_notebook_x_finite_SEM.tsv")
  write_tsv(data.frame(bin_global = seq_len(140L), x_notebook06 = x_legacy),
    "notebook06_state_profile_x_mapping.tsv")
  write_tsv(data.frame(metric = c("new6_loci", "profile_genes", "profile_rows",
    "profile_ordinary_NA", "profile_NaN", "profile_finite", "MC24_complete_genes",
    "MC24_both_ge_0.05", "MC24_strict_state_classified", "MC24_exact_0.1_boundary",
    "profile_max_TPM_exactly_1", "profile_sum_TPM_exactly_1",
    "profile_max_vs_sum_category_changes"),
    value = c(prov$retained_loci, length(profile_genes), nrow(profile),
      sum(is.na(profile$methylation) & !is.nan(profile$methylation)),
      sum(is.nan(profile$methylation)), sum(is.finite(profile$methylation)), nrow(df),
      sum(df$promoter >= .05 & df$gene_body >= .05),
      sum(!is.na(meth_expr$state_AB_MC24_strict)), sum(meth_expr$MC24_threshold_boundary),
      sum(profile_gene_info$tpm_max_05 == 1, na.rm = TRUE),
      sum(profile_gene_info$tpm_sum_06 == 1, na.rm = TRUE),
      sum(profile_gene_info$category_max_original_cut != profile_gene_info$category_sum_same_cut,
        na.rm = TRUE))), "key_counts.tsv")
  manifest_after <- input_record(manifest_before$file)
  write_tsv(manifest_after, "input_manifest_after.tsv")
  if (!identical(manifest_before, manifest_after)) stop("A source input changed during this run.")
  capture.output(sessionInfo(), file = file.path(reports, "sessionInfo.txt"))
  writeLines(c(
    "COMPUTATION COMPLETED, pending scientific/output review; no replacement figures produced.",
    "Input: the explicit verified new6 supplied by the mask-policy gate. No old numerical cache was read.",
    "Regional methylation: raw getMeth perRegion; mean of per-CpG M/Cov over observed CpGs, not pooled read counts.",
    "No additional 4x coverage or zero-row filter was imposed.",
    "Notebook 05: protein-coding genes, highest mapped transcript TPM, Low <=1 / Intermediate >1 <=10 / High >10.",
    "Notebook 06: all annotated gene ranges; first occurrence retained for duplicate gene IDs; transcript TPMs summed.",
    "Regional windows: full gene body and strand-aware 150-bp upstream promoter.",
    "MC24 remains the main specimen; all six specimens are separately tested. Table S3 retains 0.05, 0.001 and 1e-6.",
    "Fig. 2 A/B retains strict <0.1 or >0.1 MC24 states. Exact boundary genes are reported and remain unclassified.",
    "Fig. 2 C retains inclusive >=0.1 high states from the six-sample regional means, paired with MC09 profiles.",
    "Profiles: 20 bins in each 2-kb flank and 100 gene-body bins; minus strands reversed within each region.",
    "SEM = sample SD of finite bin values / sqrt(number of finite bin values). Historical denominators are reported only for comparison.",
    "The notebook 06 x coordinate combines neighboring bins at TSS/TTS: 140 bins become 138 positions.",
    "Both per-bin and original per-x state summaries are exported. The per-x n counts observations, with separate unique-gene counts.",
    "The TSS zoom export uses correct 100-bp flank-bin centers and scaled body percentages, without historical axis clipping.",
    "Expression max/sum and TPM=1 conventions are quantified, not harmonized. They require explicit Methods/caption decisions before final figures.",
    "Later DSS stage: use verified new6, original Young/Intermediate/Old design and no stale fit/test RDS files.",
    "Original contrasts are Intermediate vs Young and Old vs Young; FDR <=0.05 separately, followed by the union.",
    "Capture installed DSS behavior for zero-coverage/design eligibility and numbers of finite tests; do not add a new cutoff silently.",
    "Preserve 2-kb promoter-first region annotation and the >=0.10 directional change rule unless an explicit scientific change is made.",
    "Fisher-table correction to review for the later regional enrichment stage: selected versus remaining loci must use nonoverlapping counts.",
    "The notebook selected-versus-all table includes selected loci again in the background row; subtract selected counts for the remainder row.",
    "The all-retained versus DSS-testable background choice must be declared; this module does not change that choice.",
    "S1 is a separate later reconstruction: use the author-confirmed longest-CDS representative transcript per gene, its own promoter, and an all-transcript sensitivity analysis.",
    "Document CDS-length, tie and failure handling for that S1 reconstruction; it is not rebuilt here.",
    "Return reports/ and STATUS.txt for review. Keep data/df_profile_MC09.rds on the cluster for final-figure regeneration."
  ), file.path(reports, "README_results_and_remaining_decisions.txt"))
  writeLines("COMPLETED; computed outputs require review before publication",
    file.path(out, "STATUS.txt"))
  cat("Regional and profile rebuild completed:", out, "\n")
  writeLines("Regional/profile computation completed; outputs require review before publication",
    file.path(out, "COMPLETED.txt"))
  success <- TRUE
  invisible(out)
}

cli_args <- commandArgs(trailingOnly = TRUE)
tryCatch(main(cli_args), error = function(e) {
  # main() has unwound and closed its sinks. Append only to this failed run's log.
  if (!is.null(run_context$log_path) && file.exists(run_context$log_path))
    cat("ERROR: ", conditionMessage(e), "\n", file = run_context$log_path, append = TRUE, sep = "")
  message("ERROR: ", conditionMessage(e)); quit(status = 1L)
})
