#!/usr/bin/env Rscript
# Fresh reconstruction of notebook 07 numerical results. No final figures.
# Rscript --vanilla peerj_dss_rebuild.R --preflight
# Rscript --vanilla peerj_dss_rebuild.R PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR

PACKAGES <- c("bsseq", "DSS", "GenomicRanges", "GenomicFeatures", "txdbmaker",
  "IRanges", "GenomeInfoDb", "S4Vectors", "SummarizedExperiment", "AnnotationDbi", "jsonlite")
SAMPLES <- c("M44-9-1yr", "M46-14-4yr", "M47-15-6yr", "M48-18-8yr", "M49-19-8yr", "M50-24-1yr")
GROUPS <- c("Young", "Intermediate", "Intermediate", "Old", "Old", "Young")
MC <- c("MC09", "MC14", "MC15", "MC18", "MC19", "MC24")
AGE_LEVELS <- c("Young", "Intermediate", "Old")
REGIONS <- c("Gene Body", "5' Regulatory Region", "Intergenic")
TRENDS <- c("Increasing", "Decreasing", "Flat/Irregular")
EXPECTED <- list(new6_MD5 = "98164890d9e46c016903592633937f29", loci = 23536296L,
  new6_bytes = 178143704, gff_MD5 = "7228472f08029bdff91c78a54e37e37f",
  mask_MD5 = "3712ea45281f15823d79f28fa7791c28",
  mask_SHA256 = "9310e4fffd6fdfc08049dbb41b9040a67099524a1d1638cd937b365d1d3fbba7",
  mask_union_bp = 23751448L, zero_coverage_rows = 184063L)
run_context <- new.env(parent = emptyenv()); run_context$log <- NULL

load_packages <- function() {
  missing <- PACKAGES[!vapply(PACKAGES, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages({ library(bsseq); library(GenomicRanges) })
}
read_tsv <- function(p) read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
read_json <- function(p) jsonlite::fromJSON(p, simplifyVector = FALSE)
input_manifest <- function(paths) {
  paths <- unique(normalizePath(paths, mustWork = TRUE)); fi <- file.info(paths)
  data.frame(file = paths, bytes = fi$size,
    modified_UTC = format(fi$mtime, tz = "UTC", usetz = TRUE),
    MD5 = unname(tools::md5sum(paths)), stringsAsFactors = FALSE)
}
serialization_frame <- function(x) {
  x <- as.data.frame(x)
  # write.table's internal numeric conversion can lose near-tie distinctions.
  # Format doubles explicitly before writing; integer coordinates stay integers.
  for (nm in names(x)) if (is.double(x[[nm]])) x[[nm]] <- sprintf("%.17g", x[[nm]])
  x
}
save_fresh_rds <- function(x, path) {
  if (file.exists(path) || file.exists(paste0(path, ".partial")))
    stop("Refusing to overwrite a result: ", path)
  saveRDS(x, paste0(path, ".partial"), compress = TRUE)
  if (!file.rename(paste0(path, ".partial"), path)) stop("Could not finalize: ", path)
}
find_project_input <- function(project, name) {
  paths <- c(file.path(project, "data", name), file.path(project, name),
    file.path(project, "1", "data", name), file.path(project, "1", name))
  # data/ is the explicit original notebook path, not a recursive latest-file search.
  found <- paths[file.exists(paths) & !dir.exists(paths)]
  if (!length(found)) stop("Required project input is missing: ", name)
  normalizePath(found[1], mustWork = TRUE)
}

make_design <- function(covariates, samples = SAMPLES) {
  if (!all(c("sample", "group") %in% names(covariates)))
    stop("combined_covariates.csv must contain sample and group.")
  selected <- covariates[covariates$sample %in% samples, , drop = FALSE]
  if (nrow(selected) != length(samples) || anyDuplicated(selected$sample))
    stop("Covariates must contain each analysis specimen exactly once.")
  selected <- selected[match(samples, selected$sample), , drop = FALSE]
  if (!identical(as.character(selected$sample), samples) ||
      !identical(as.character(selected$group), GROUPS))
    stop("Covariate age classes differ from the verified original six-specimen map.")
  design <- selected[, setdiff(names(selected), "sample"), drop = FALSE]
  rownames(design) <- samples
  design$group <- factor(design$group, levels = AGE_LEVELS)
  X <- stats::model.matrix(~ group, data = design)
  if (!identical(colnames(X), c("(Intercept)", "groupIntermediate", "groupOld")) ||
      qr(X)$rank != 3L) stop("Unexpected design matrix or contrast coding.")
  design
}

trend_class <- function(y, i, o) {
  ans <- rep("Flat/Irregular", length(y))
  # Missing class means remain Flat/Irregular, as in original case_when(TRUE ~ ...).
  inc <- y < i & i < o & (o - y) >= .10
  dec <- y > i & i > o & (y - o) >= .10
  ans[which(inc)] <- "Increasing"; ans[which(dec)] <- "Decreasing"
  factor(ans, levels = TRENDS)
}
region_codes <- function(gr, gene_body_index, promoter_index) {
  code <- rep(3L, length(gr))
  code[IRanges::overlapsAny(gr, gene_body_index, ignore.strand = TRUE)] <- 1L
  code[IRanges::overlapsAny(gr, promoter_index, ignore.strand = TRUE)] <- 2L
  code
}
region_counts <- function(codes, selection = NULL) {
  if (!is.null(selection)) codes <- codes[selection]
  setNames(as.numeric(tabulate(as.integer(codes), nbins = length(REGIONS))), REGIONS)
}

fisher_selected_rest <- function(selected, universe, source, background) {
  stopifnot(identical(names(selected), REGIONS), identical(names(universe), REGIONS),
    all(is.finite(selected)), all(is.finite(universe)),
    all(selected >= 0), all(universe >= selected))
  ans <- lapply(seq_along(REGIONS), function(j) {
    si <- selected[j]; so <- sum(selected) - si
    ri <- universe[j] - si; ro <- sum(universe) - universe[j] - so
    # Rows are disjoint selected/remainder, columns in-region/outside-region.
    tab <- matrix(c(si, so, ri, ro), nrow = 2L, byrow = TRUE,
      dimnames = list(c("selected", "remainder"), c("in_region", "outside_region")))
    stopifnot(all(tab >= 0), sum(tab) == sum(universe), sum(tab[1, ]) == sum(selected))
    out <- data.frame(source = source, background = background, region = REGIONS[j],
      selected_in = si, selected_out = so, remainder_in = ri, remainder_out = ro,
      universe_N = sum(universe), selected_N = sum(selected),
      selected_proportion = if (sum(selected)) si / sum(selected) else NA_real_,
      universe_proportion = if (sum(universe)) universe[j] / sum(universe) else NA_real_,
      OR_conditional = NA_real_, OR_CI_low = NA_real_, OR_CI_high = NA_real_,
      p = NA_real_, status = "OK", stringsAsFactors = FALSE, row.names = NULL)
    if (any(rowSums(tab) == 0) || any(colSums(tab) == 0)) {
      out$status <- "Not estimable: an empty margin"; return(out)
    }
    ft <- stats::fisher.test(tab, alternative = "two.sided", conf.int = TRUE)
    out$OR_conditional <- unname(ft$estimate)
    out$OR_CI_low <- ft$conf.int[1]; out$OR_CI_high <- ft$conf.int[2]
    out$p <- ft$p.value; out
  })
  ans <- do.call(rbind, ans)
  # Same family as the original: BH over the three regions within each source/background.
  ans$q_BH_three_regions <- stats::p.adjust(ans$p, method = "BH")
  ans
}

test_fields <- function(test, gr, label) {
  test <- as.data.frame(test)
  if (!all(c("chr", "pos", "stat", "pvals", "fdrs") %in% names(test)))
    stop(label, " lacks the expected DSS result columns.")
  if (nrow(test) != length(gr)) stop(label, " changed the number of loci.")
  # Check coordinates in blocks without allocating a 23-million-element character key.
  for (lo in seq.int(1L, length(gr), by = 500000L)) {
    ix <- seq.int(lo, min(length(gr), lo + 499999L))
    if (!identical(as.character(test$chr[ix]), as.character(seqnames(gr[ix]))) ||
        !isTRUE(all.equal(as.numeric(test$pos[ix]), as.numeric(start(gr[ix])),
          check.attributes = FALSE))) stop(label, " changed coordinate order.")
  }
  for (nm in c("pvals", "fdrs")) {
    v <- test[[nm]]
    if (any(is.infinite(v)) || any(v[is.finite(v)] < 0 | v[is.finite(v)] > 1))
      stop(label, " has invalid ", nm, ".")
  }
  test
}

empty_dml_table <- function() data.frame(chr = character(), pos = integer(), stat = numeric(),
  pvals = numeric(), fdrs = numeric(), row_index = integer(), winning_contrast = character(),
  stringsAsFactors = FALSE)
assemble_union <- function(selected_tables) {
  ans <- do.call(rbind, selected_tables)
  if (is.null(ans)) ans <- empty_dml_table()
  if (nrow(ans)) {
    ord <- order(ans$chr, ans$pos, ans$fdrs, seq_len(nrow(ans)), method = "radix")
    ans <- ans[ord, , drop = FALSE]
    ans <- ans[!duplicated(ans$row_index), , drop = FALSE]
  }
  rownames(ans) <- NULL
  # Preserve the DSS chr factor order during sorting, then use plain output labels.
  ans$chr <- as.character(ans$chr)
  ans$locus <- if (nrow(ans)) paste0(ans$chr, ":", ans$pos) else character()
  ans
}
coefficient_export <- function(fit, rows,
    tests = c(Intermediate = "groupIntermediate", Old = "groupOld")) {
  p <- ncol(fit$X)
  beta <- fit$fit$beta; vb <- fit$fit$var.beta
  if (!is.matrix(beta) || !is.matrix(vb) || ncol(beta) != p || ncol(vb) != p * p ||
      nrow(beta) != nrow(vb)) stop("Unexpected installed DSS beta/variance structure.")
  if (anyNA(rows) || any(rows < 1L | rows > nrow(beta))) stop("Invalid fit-row index.")
  ans <- data.frame(row_index = as.integer(rows))
  for (label in names(tests)) {
    j <- match(unname(tests[label]), colnames(fit$X))
    if (is.na(j)) stop("Missing DSS coefficient: ", tests[label])
    # DMLtest.multiFactor.coef reconstructs matrix(vb_row, ncol=p) then takes diag.
    # Its j-th diagonal entry is j + (j-1)*p in the flattened covariance row.
    vi <- j + (j - 1L) * p
    ans[[paste0(label, "_arcsine_coefficient")]] <- as.numeric(beta[rows, j])
    ans[[paste0(label, "_coefficient_SE")]] <- sqrt(as.numeric(vb[rows, vi]))
  }
  ans
}

native_preflight <- function() {
  cat("R:", R.version.string, " DSS:", as.character(utils::packageVersion("DSS")), "\n")
  form <- formals(DSS::DMLfit.multiFactor)
  if (!all(c("BSobj", "design", "formula", "smoothing") %in% names(form)))
    stop("Installed DSS has an unexpected multi-factor fit interface.")
  if (!identical(eval(form$smoothing), FALSE))
    stop("Installed DSS no longer defaults to the original unsmoothed model.")
  # Exercise the exported IRanges generic on the same GRanges/GNCList types as the full run.
  # A physically overlapping promoter must take precedence over gene-body annotation.
  body <- GRanges("preflight", IRanges(100, 200)); promoter <- GRanges("preflight", IRanges(150, 250))
  points <- GRanges("preflight", IRanges(c(125, 175, 225, 300), width = 1))
  stopifnot(identical(region_codes(points, GenomicRanges::GNCList(body),
    GenomicRanges::GNCList(promoter)), c(1L, 2L, 2L, 3L)))
  cat("Annotation preflight passed: IRanges::overlapsAny dispatch and promoter priority.\n")
  design <- make_design(data.frame(sample = SAMPLES, group = GROUPS))
  patterns <- 0:63
  present <- vapply(0:5, function(b) as.integer(bitwAnd(patterns, bitwShiftL(1L, b)) > 0),
    integer(64))
  N <- present * matrix(rep(c(12L, 14L, 16L, 18L, 20L, 22L), each = 64L), 64L, 6L)
  rate <- outer(seq_len(64L), seq_len(6L), function(a, b) ((a + 3 * b) %% 11) / 10)
  M <- round(N * rate); storage.mode(N) <- "integer"; storage.mode(M) <- "integer"
  toy <- bsseq::BSseq(chr = rep("preflight", 64), pos = 100L + 10L * seq_len(64),
    M = M, Cov = N, sampleNames = SAMPLES)
  fit <- DSS::DMLfit.multiFactor(toy, design = design, formula = ~ group, smoothing = FALSE)
  stopifnot(identical(dim(fit$fit$beta), c(64L, 3L)),
    identical(dim(fit$fit$var.beta), c(64L, 9L)))
  ti <- test_fields(DSS::DMLtest.multiFactor(fit, coef = "groupIntermediate"),
    granges(toy), "preflight Intermediate")
  to <- test_fields(DSS::DMLtest.multiFactor(fit, coef = "groupOld"),
    granges(toy), "preflight Old")
  exported <- coefficient_export(fit, seq_len(64L))
  stopifnot(isTRUE(all.equal(exported$Intermediate_arcsine_coefficient /
      exported$Intermediate_coefficient_SE, ti$stat, check.attributes = FALSE)),
    isTRUE(all.equal(exported$Old_arcsine_coefficient /
      exported$Old_coefficient_SE, to$stat, check.attributes = FALSE)))
  support <- sapply(AGE_LEVELS, function(g) rowSums(present[, GROUPS == g, drop = FALSE]))
  expected_estimable <- rowSums(present) >= 4L & rowSums(support > 0) == 3L
  stopifnot(!is.finite(ti$pvals[1]), !is.finite(to$pvals[1]),
    is.finite(ti$pvals[64]), is.finite(to$pvals[64]),
    isTRUE(all.equal(ti$fdrs, stats::p.adjust(ti$pvals, "BH"))),
    isTRUE(all.equal(to$fdrs, stats::p.adjust(to$pvals, "BH"))),
    isTRUE(all.equal(as.matrix(bsseq::getMeth(toy, type = "raw")), M / N,
      check.attributes = FALSE)))
  tc <- trend_class(c(0, .2, .5, .5, 0, NA), c(.05, .25, .4, .5, .11, .2),
    c(.10, .29, .3, .7, .1, .4))
  stopifnot(identical(as.character(tc),
    c("Increasing", "Flat/Irregular", "Decreasing", "Flat/Irregular", "Flat/Irregular", "Flat/Irregular")))
  f <- fisher_selected_rest(setNames(c(12, 6, 2), REGIONS),
    setNames(c(40, 30, 30), REGIONS), "toy", "toy")
  known <- stats::fisher.test(matrix(c(12, 8, 28, 52), 2, byrow = TRUE))
  stopifnot(f$selected_in[1] == 12, f$selected_out[1] == 8,
    f$remainder_in[1] == 28, f$remainder_out[1] == 52,
    isTRUE(all.equal(f$p[1], known$p.value)),
    isTRUE(all.equal(f$OR_conditional[1], unname(known$estimate))))
  near_ties <- c(.1, .1 + .Machine$double.eps / 8, pi, 1e-300)
  encoded <- serialization_frame(data.frame(x = near_ties))$x
  stopifnot(identical(as.numeric(encoded), near_ties), encoded[1] != encoded[2])
  # Empty and tied unions exercise the exact helpers used after the full fit.
  empty <- assemble_union(list(empty_dml_table(), empty_dml_table()))
  empty_coef <- coefficient_export(fit, empty$row_index)
  for (nm in setdiff(names(empty_coef), "row_index")) empty[[nm]] <- empty_coef[[nm]]
  em <- matrix(numeric(), 0L, 3L, dimnames = list(NULL, AGE_LEVELS))
  empty$trend <- trend_class(em[, "Young"], em[, "Intermediate"], em[, "Old"])
  empty$missing_any_class_mean <- rowSums(!is.finite(em)) > 0L
  stopifnot(nrow(empty) == 0L, nrow(empty_coef) == 0L, length(empty$locus) == 0L,
    identical(levels(empty$trend), TRENDS))
  a <- data.frame(chr = "c", pos = c(10L, 20L), stat = 1, pvals = .01,
    fdrs = c(.02, .01), row_index = c(1L, 2L), winning_contrast = "Intermediate")
  b <- data.frame(chr = "c", pos = c(10L, 20L, 30L), stat = 2, pvals = .001,
    fdrs = c(.01, .01, .03), row_index = c(1L, 2L, 3L), winning_contrast = "Old")
  u <- assemble_union(list(a, b)); one <- assemble_union(list(empty_dml_table(), b))
  stopifnot(identical(u$row_index, c(1L, 2L, 3L)),
    identical(u$winning_contrast, c("Old", "Intermediate", "Old")),
    nrow(one) == 3L, identical(one$row_index, b$row_index))
  # Exercise the actual TxDb creation and durable SQLite APIs before the large GFF.
  td <- tempfile("peerj_dss_preflight_"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  gf <- file.path(td, "toy.gff")
  writeLines(c("##gff-version 3", "##sequence-region preflight 1 10000",
    "preflight\ttoy\tgene\t3001\t3200\t.\t+\t.\tID=g1;Name=g1",
    "preflight\ttoy\tmRNA\t3001\t3200\t.\t+\t.\tID=t1;Parent=g1",
    "preflight\ttoy\texon\t3001\t3050\t.\t+\t.\tID=e1;Parent=t1",
    "preflight\ttoy\texon\t3151\t3200\t.\t+\t.\tID=e2;Parent=t1"), gf)
  tx <- txdbmaker::makeTxDbFromGFF(gf, format = "gff3")
  db <- file.path(td, "toy.sqlite"); AnnotationDbi::saveDb(tx, db)
  tx2 <- AnnotationDbi::loadDb(db)
  stopifnot(length(GenomicFeatures::genes(tx2)) == 1L,
    length(GenomicFeatures::exons(tx2)) == 2L,
    length(unlist(GenomicFeatures::intronsByTranscript(tx2), use.names = FALSE)) == 1L)
  cat("Native preflight passed: 64 coverage patterns, fresh DSS fit/tests/BH, annotation, trend, disjoint Fisher tables, TxDb SQLite.\n")
  invisible(data.frame(coverage_code = patterns, observed_samples = rowSums(present),
    Young_observed = support[, 1], Intermediate_observed = support[, 2], Old_observed = support[, 3],
    expected_estimable = expected_estimable, finite_p_intermediate = is.finite(ti$pvals),
    finite_p_old = is.finite(to$pvals), finite_fdr_intermediate = is.finite(ti$fdrs),
    finite_fdr_old = is.finite(to$fdrs),
    original_rank_rule_agreement = (is.finite(ti$pvals) == expected_estimable) &
      (is.finite(to$pvals) == expected_estimable)))
}

verified_inputs <- function(project, followup) {
  status_path <- file.path(followup, "run_status.json")
  if (!file.exists(status_path)) stop("Missing verified follow-up run_status.json.")
  status <- read_json(status_path)
  expected_stages <- c("input_rebuild", "mask_comparison", "object_preflight", "regional_analysis", "regional_preflight")
  if (!identical(status$status, "completed") ||
      !all(expected_stages %in% names(status$stage_exit_status)) ||
      any(unlist(status$stage_exit_status[expected_stages]) != 0)) stop("Follow-up run did not complete all required stages.")
  if (!isTRUE(status$selected_mask$legacy_physical_union_identity_verified) ||
      !identical(status$selected_mask$policy, "inclusive_ALT") ||
      !identical(status$selected_mask$sha256, EXPECTED$mask_SHA256)) stop("Unverified mask-policy selection.")
  mask_report <- file.path(followup, basename(dirname(status$mask_policy_report)), "summary.json")
  mask <- read_json(mask_report)
  cmp <- mask$comparisons$legacy_vs_inclusive
  if (!identical(mask$status, "completed") || !isTRUE(mask$selection_allowed) ||
      !isTRUE(cmp$equal_physical_union) || cmp$totals$symmetric_difference_bp != 0 ||
      !identical(mask$selected_mask$sha256, EXPECTED$mask_SHA256) ||
      mask$selected_mask$union_bp != EXPECTED$mask_union_bp)
    stop("Complete legacy/inclusive physical-union identity gate failed.")
  for (sub in c("corrected_inputs", "regional_analysis")) {
    if (!file.exists(file.path(followup, sub, "COMPLETED.txt")) ||
        file.exists(file.path(followup, sub, "FAILED.txt"))) stop("Incomplete follow-up substage: ", sub)
  }
  objects_path <- file.path(followup, "corrected_inputs", "corrected_object_files.tsv")
  objects <- read_tsv(objects_path)
  record <- objects[objects$object_name == "BSseq_obj_masked", , drop = FALSE]
  if (nrow(record) != 1L || record$MD5 != EXPECTED$new6_MD5 || record$loci != EXPECTED$loci ||
      record$samples != 6L || record$bytes != EXPECTED$new6_bytes)
    stop("Corrected-object manifest is not the reviewed faithful new6.")
  new6 <- file.path(followup, "corrected_inputs", "bsseq_snp_masked.RData")
  if (!file.exists(new6) || file.info(new6)$size != record$bytes ||
      unname(tools::md5sum(new6)) != record$MD5) stop("New6 file does not match the reviewed manifest.")
  prior_inputs_path <- file.path(followup, "regional_analysis", "reports", "input_manifest.tsv")
  prior_inputs <- read_tsv(prior_inputs_path)
  gff <- find_project_input(project, "GCF_021869535.1_genomic.gff")
  gff_record <- prior_inputs[basename(prior_inputs$file) == basename(gff), , drop = FALSE]
  if (nrow(gff_record) != 1L || gff_record$MD5 != EXPECTED$gff_MD5 ||
      unname(tools::md5sum(gff)) != EXPECTED$gff_MD5) stop("GFF differs from the reviewed regional input.")
  covariates <- find_project_input(project, "combined_covariates.csv")
  list(new6 = normalizePath(new6), gff = gff, covariates = covariates, status = status,
    reports = c(status_path, mask_report, objects_path, prior_inputs_path))
}

main <- function(args) {
  load_packages()
  if (identical(args, "--preflight")) { native_preflight(); return(invisible(NULL)) }
  if (length(args) != 3L) stop("Usage: peerj_dss_rebuild.R PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR")
  project <- normalizePath(args[1], mustWork = TRUE)
  followup <- normalizePath(args[2], mustWork = TRUE)
  out <- path.expand(args[3])
  if (file.exists(out)) stop("Output exists; use a new output directory: ", out)
  if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory.")
  out <- normalizePath(out); reports <- file.path(out, "reports"); data_out <- file.path(out, "data")
  dir.create(reports); dir.create(data_out)
  run_context$log <- file.path(reports, "dss_rebuild.log")
  log <- file(run_context$log, "wt"); sink(log, split = TRUE); sink(log, type = "message")
  on.exit({ sink(type = "message"); sink(); close(log) }, add = TRUE)
  completed <- FALSE
  on.exit(if (!completed) writeLines("DSS stage failed; see reports/dss_rebuild.log",
    file.path(out, "FAILED.txt")), add = TRUE)
  write_tsv <- function(x, filename) write.table(serialization_frame(x), file.path(reports, filename),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  write_report_gz <- function(x, filename) {
    con <- gzfile(file.path(reports, filename), "wt"); on.exit(close(con))
    write.table(serialization_frame(x), con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  }
  preflight <- native_preflight(); write_tsv(preflight, "native_preflight_coverage_patterns.tsv")
  paths <- verified_inputs(project, followup)
  before <- input_manifest(c(paths$new6, paths$gff, paths$covariates, paths$reports))
  write_tsv(before, "input_manifest.tsv")
  write_tsv(data.frame(package = PACKAGES, version = vapply(PACKAGES,
    function(p) as.character(utils::packageVersion(p)), "")), "package_versions.tsv")
  source_functions <- c("DMLfit.multiFactor", "DMLfit.multiFactor.engine", "DMLfit.oneCG",
    "DMLtest.multiFactor", "DMLtest.multiFactor.coef")
  source_text <- unlist(lapply(source_functions, function(nm) {
    if (!exists(nm, envir = asNamespace("DSS"), inherits = FALSE)) return(paste("MISSING", nm))
    c(paste0("# Installed DSS function: ", nm), deparse(get(nm, envir = asNamespace("DSS"))), "")
  }))
  writeLines(source_text, file.path(reports, "installed_DSS_functions.R.txt"))
  covariates <- read.csv(paths$covariates, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
  design <- make_design(covariates)
  write_tsv(data.frame(sample = SAMPLES, manuscript_label = MC, group = as.character(design$group)),
    "analysis_sample_map.tsv")
  write_tsv(data.frame(sample = rownames(design), design, check.names = FALSE), "design.tsv")
  write_tsv(data.frame(sample = SAMPLES, stats::model.matrix(~ group, design), check.names = FALSE),
    "design_matrix.tsv")
  write_tsv(covariates[!covariates$sample %in% SAMPLES, , drop = FALSE], "covariate_rows_not_used.tsv")
  cat("Loading verified new6:", paths$new6, "\n")
  env <- new.env(parent = emptyenv()); load(paths$new6, envir = env)
  if (!exists("BSseq_obj_masked", env, inherits = FALSE)) stop("Missing BSseq_obj_masked.")
  BSobj <- env$BSseq_obj_masked; rm(env)
  if (!methods::is(BSobj, "BSseq") || nrow(BSobj) != EXPECTED$loci ||
      !identical(colnames(BSobj), SAMPLES)) stop("Unexpected new6 class/dimensions/specimens.")
  prov <- S4Vectors::metadata(BSobj)$peerj_coordinate_and_mask_rebuild
  if (is.null(prov) || !identical(prov$coordinate_conversion, "one-based C = original stored position + 1") ||
      !isTRUE(prov$legacy_coordinate_identity) || prov$retained_loci != EXPECTED$loci ||
      !identical(prov$raw_variant_site_mask_MD5, EXPECTED$mask_MD5) ||
      !identical(prov$raw_variant_site_mask, paths$status$selected_mask$path) ||
      !identical(prov$new_minimum_coverage_cutoff, FALSE) ||
      !identical(prov$sequence_names_pruned_to_mask, FALSE)) stop("New6 provenance gate failed.")
  capture.output(str(prov), file = file.path(reports, "new6_provenance.txt"))
  gr <- granges(BSobj); n <- length(gr)
  if (any(width(gr) != 1L) || any(start(gr) < 1L)) stop("Unexpected CpG coordinate ranges.")

  cat("Creating a fresh TxDb and the original promoter-first genomic annotation.\n")
  txdb <- txdbmaker::makeTxDbFromGFF(paths$gff, format = "gff3")
  AnnotationDbi::saveDb(txdb, file.path(data_out, "txdb.sqlite"))
  genes <- suppressWarnings(GenomicFeatures::genes(txdb))
  prom <- GenomicRanges::promoters(genes, upstream = 2000, downstream = 0)
  ex <- GenomicFeatures::exons(txdb)
  intr <- unlist(GenomicFeatures::intronsByTranscript(txdb), use.names = FALSE)
  body <- GenomicRanges::reduce(c(ex, intr))
  sl <- intersect(seqlevels(gr), seqlevels(genes))
  prom <- GenomeInfoDb::keepSeqlevels(prom, sl, pruning.mode = "coarse")
  body <- GenomeInfoDb::keepSeqlevels(body, sl, pruning.mode = "coarse")
  write_tsv(data.frame(metric = c("TxDb_genes", "TxDb_exons", "transcript_introns",
    "retained_promoter_ranges", "retained_reduced_body_ranges", "shared_sequence_levels"),
    value = c(length(genes), length(ex), length(intr), length(prom), length(body), length(sl))),
    "annotation_feature_counts.tsv")
  body_index <- GenomicRanges::GNCList(body); prom_index <- GenomicRanges::GNCList(prom)
  rm(txdb, genes, ex, intr, prom, body); invisible(gc())
  code <- integer(n); coverage_code <- raw(n); mean_beta <- numeric(n)
  sample_counts <- numeric(6L); sample_coverage_sum <- sample_counts
  cat("Auditing coverage and annotating every retained locus; no rows are removed.\n")
  for (lo in seq.int(1L, n, by = 250000L)) {
    ix <- seq.int(lo, min(n, lo + 249999L)); chunk <- BSobj[ix, , drop = FALSE]
    N <- as.matrix(bsseq::getCoverage(chunk, type = "Cov"))
    M <- as.matrix(bsseq::getCoverage(chunk, type = "M"))
    if (anyNA(N) || anyNA(M) || any(!is.finite(N)) || any(!is.finite(M)) ||
        any(N < 0) || any(M < 0) || any(M > N)) stop("Invalid source counts in input chunk.")
    observed <- N > 0
    coverage_code[ix] <- as.raw(as.integer(observed %*% (2^(0:5))))
    mean_beta[ix] <- rowMeans(M / N, na.rm = TRUE)
    code[ix] <- region_codes(gr[ix], body_index, prom_index)
    sample_counts <- sample_counts + colSums(observed)
    sample_coverage_sum <- sample_coverage_sum + colSums(N)
    if ((lo - 1L) %% 1000000L == 0L) cat("Audited through locus", max(ix), "of", n, "\n")
    rm(chunk, N, M, observed)
  }
  zero <- coverage_code == as.raw(0)
  if (sum(zero) != EXPECTED$zero_coverage_rows ||
      !identical(!is.finite(mean_beta), zero)) stop("Coverage audit disagrees with reviewed new6.")
  write_tsv(data.frame(sample = SAMPLES, observed_loci = sample_counts,
    zero_coverage_loci = n - sample_counts, total_coverage = sample_coverage_sum),
    "coverage_by_sample.tsv")
  observed_mean <- is.finite(mean_beta)
  methylated <- observed_mean & mean_beta >= .5
  counts_all <- region_counts(code)
  write_tsv(data.frame(region = REGIONS, all_retained = counts_all,
    any_observed_sample = region_counts(code, observed_mean), all_zero_six_samples = region_counts(code, zero),
    methylated_mean_beta_ge_0.5 = region_counts(code, methylated), row.names = NULL),
    "coverage_and_methylation_by_region.tsv")
  rm(body_index, prom_index); invisible(gc())

  cat("Fitting DSS on all", n, "retained loci from scratch, formula ~group, smoothing=FALSE.\n")
  fit_start <- Sys.time()
  fit <- DSS::DMLfit.multiFactor(BSobj, design = design, formula = ~ group, smoothing = FALSE)
  cat("Fresh fit completed; saving data/dml_fit.rds.\n")
  save_fresh_rds(fit, file.path(data_out, "dml_fit.rds"))
  fit_seconds <- as.numeric(difftime(Sys.time(), fit_start, units = "secs"))
  tests <- c(Intermediate = "groupIntermediate", Old = "groupOld")
  eligible <- selected_rows <- selected_tables <- vector("list", length(tests))
  names(eligible) <- names(selected_rows) <- names(selected_tables) <- names(tests)
  test_counts <- vector("list", length(tests))
  for (j in seq_along(tests)) {
    label <- names(tests)[j]; cat("Testing", tests[j], "using the fresh fit.\n")
    tst <- test_fields(DSS::DMLtest.multiFactor(fit, coef = unname(tests[j])), gr, label)
    save_fresh_rds(tst, file.path(data_out, paste0("dml_test_", tolower(label), ".rds")))
    eligible[[j]] <- is.finite(tst$pvals) & is.finite(tst$fdrs)
    selected <- !is.na(tst$fdrs) & tst$fdrs <= .05
    if (any(selected & !eligible[[j]])) stop("A selected locus lacks a finite p-value/FDR.")
    selected_rows[[j]] <- which(selected)
    small <- tst[selected, c("chr", "pos", "stat", "pvals", "fdrs"), drop = FALSE]
    small$row_index <- selected_rows[[j]]
    small$winning_contrast <- rep(label, nrow(small)); selected_tables[[j]] <- small
    test_counts[[j]] <- data.frame(contrast = label, coefficient = unname(tests[j]), rows = nrow(tst),
      finite_statistic = sum(is.finite(tst$stat)), finite_p = sum(is.finite(tst$pvals)),
      finite_fdr = sum(is.finite(tst$fdrs)), finite_p_and_fdr = sum(eligible[[j]]),
      finite_all_three = sum(is.finite(tst$stat) & eligible[[j]]),
      ordinary_NA_p = sum(is.na(tst$pvals) & !is.nan(tst$pvals)), NaN_p = sum(is.nan(tst$pvals)),
      DML_fdr_le_0.05 = sum(selected), selected_nonfinite_stat = sum(selected & !is.finite(tst$stat)),
      all_zero_coverage_with_finite_test = sum(zero & eligible[[j]]))
    write_tsv(do.call(rbind, test_counts[seq_len(j)]), "DSS_test_counts.tsv")
    cat(label, "finite p/FDR:", sum(eligible[[j]]), " DMLs:", sum(selected), "\n")
    rm(tst, selected, small); invisible(gc())
  }
  # Original union rule: smallest FDR wins, with the Intermediate row first on exact ties.
  union_df <- assemble_union(selected_tables)
  ui <- union_df$row_index
  # Export both model coefficients on DSS's transformed scale before releasing the fit.
  exported <- coefficient_export(fit, ui, tests)
  for (nm in setdiff(names(exported), "row_index")) union_df[[nm]] <- exported[[nm]]
  rm(fit); invisible(gc())
  # Reload only test objects written by this invocation, to obtain the other contrast
  # at loci selected in either contrast. No previous-run cache is accessed.
  for (label in names(tests)) {
    fresh_test <- readRDS(file.path(data_out, paste0("dml_test_", tolower(label), ".rds")))
    for (nm in c("stat", "pvals", "fdrs"))
      union_df[[paste0(label, "_", nm)]] <- fresh_test[[nm]][ui]
    rm(fresh_test); invisible(gc())
  }
  union_df$selected_intermediate <- ui %in% selected_rows$Intermediate
  union_df$selected_old <- ui %in% selected_rows$Old
  union_df$region <- factor(REGIONS[code[ui]], levels = REGIONS)
  meth_raw <- if (length(ui)) as.matrix(bsseq::getMeth(BSobj[ui, , drop = FALSE], type = "raw")) else
    matrix(numeric(), nrow = 0L, ncol = 6L, dimnames = list(NULL, SAMPLES))
  col_ord <- order(factor(GROUPS, levels = AGE_LEVELS), MC)
  meth_raw <- meth_raw[, col_ord, drop = FALSE]; colnames(meth_raw) <- MC[col_ord]
  col_group <- factor(GROUPS[col_ord], levels = AGE_LEVELS)
  group_means <- matrix(NA_real_, nrow(union_df), 3L, dimnames = list(NULL, AGE_LEVELS))
  for (g in AGE_LEVELS) group_means[, g] <- rowMeans(meth_raw[, col_group == g, drop = FALSE], na.rm = TRUE)
  union_df$trend <- trend_class(group_means[, "Young"], group_means[, "Intermediate"], group_means[, "Old"])
  union_df$Young_mean <- group_means[, "Young"]
  union_df$Intermediate_mean <- group_means[, "Intermediate"]
  union_df$Old_mean <- group_means[, "Old"]
  union_df$Intermediate_minus_Young <- group_means[, "Intermediate"] - group_means[, "Young"]
  union_df$Old_minus_Young <- group_means[, "Old"] - group_means[, "Young"]
  union_df$missing_any_class_mean <- rowSums(!is.finite(group_means)) > 0L
  for (s in colnames(meth_raw)) union_df[[paste0(s, "_raw_beta")]] <- meth_raw[, s]
  meth_z <- if (nrow(meth_raw)) t(scale(t(meth_raw))) else meth_raw
  class_z <- if (nrow(group_means)) t(scale(t(group_means))) else group_means
  for (s in colnames(meth_z)) union_df[[paste0(s, "_sample_z")]] <- meth_z[, s]
  for (g in AGE_LEVELS) union_df[[paste0(g, "_class_z")]] <- class_z[, g]
  write_report_gz(union_df, "DML_union_fdr05_complete_plot_data.tsv.gz")
  save_fresh_rds(union_df, file.path(data_out, "DML_union_fdr05_annotated.rds"))
  save_fresh_rds(list(union = union_df, raw_beta = meth_raw, sample_z = meth_z,
    age_class_mean = group_means, age_class_z = class_z, column_group = col_group,
    original_seed_for_later_display = 1L, original_heatmap_cap = 6000L,
    original_trajectory_cap_per_class = 400L), file.path(data_out, "DML_figure_inputs.rds"))

  any_test <- eligible$Intermediate | eligible$Old
  both_tests <- eligible$Intermediate & eligible$Old
  selected_union <- rep(FALSE, n); selected_union[ui] <- TRUE
  backgrounds <- list(all_retained = rep(TRUE, n), finite_test_either_contrast = any_test,
    finite_test_both_contrasts = both_tests)
  composition <- list(); enrichments <- list(); cc <- 0L; ee <- 0L
  add_comparison <- function(selection, universe, source, background) {
    selected_in_universe <- selection & universe
    sel_counts <- region_counts(code, selected_in_universe); bg_counts <- region_counts(code, universe)
    cc <<- cc + 1L
    composition[[cc]] <<- data.frame(source = source, background = background, region = REGIONS,
      selected_count = sel_counts, selected_total = sum(sel_counts),
      selected_proportion = if (sum(sel_counts)) sel_counts / sum(sel_counts) else NA_real_,
      universe_count = bg_counts, universe_total = sum(bg_counts),
      universe_proportion = if (sum(bg_counts)) bg_counts / sum(bg_counts) else NA_real_,
      selected_outside_universe = sum(selection & !universe), row.names = NULL)
    ee <<- ee + 1L
    enrichments[[ee]] <<- fisher_selected_rest(sel_counts, bg_counts, source, background)
  }
  for (bg in names(backgrounds)) {
    add_comparison(selected_union, backgrounds[[bg]], "DML_union", bg)
    add_comparison(methylated, backgrounds[[bg]], "Methylated_CpGs_mean_beta_ge_0.5", bg)
  }
  add_comparison(methylated, observed_mean, "Methylated_CpGs_mean_beta_ge_0.5", "any_observed_methylation")
  for (label in names(tests)) {
    sel <- rep(FALSE, n); sel[selected_rows[[label]]] <- TRUE
    add_comparison(sel, rep(TRUE, n), paste0("DML_", label), "all_retained")
    add_comparison(sel, eligible[[label]], paste0("DML_", label), paste0("finite_test_", label))
  }
  write_tsv(do.call(rbind, composition), "region_composition_all_and_eligibility_backgrounds.tsv")
  write_tsv(do.call(rbind, enrichments), "region_enrichment_selected_vs_remainder.tsv")
  trend_region <- as.data.frame(table(trend = union_df$trend, region = union_df$region), stringsAsFactors = FALSE)
  names(trend_region)[3] <- "N"
  trend_totals <- setNames(as.numeric(table(union_df$trend)), TRENDS)
  trend_region$trend_total <- trend_totals[as.character(trend_region$trend)]
  trend_region$proportion_within_trend <- ifelse(trend_region$trend_total > 0,
    trend_region$N / trend_region$trend_total, NA_real_)
  write_tsv(trend_region, "DML_region_composition_within_trend.tsv")
  trajectory <- do.call(rbind, lapply(TRENDS, function(tn) do.call(rbind, lapply(AGE_LEVELS, function(g) {
    v <- class_z[union_df$trend == tn, g]
    data.frame(trend = tn, age_class = g, loci_in_class = sum(union_df$trend == tn),
      finite_z = sum(is.finite(v)), mean_z = if (length(v)) mean(v, na.rm = TRUE) else NA_real_)
  }))))
  write_tsv(trajectory, "DML_age_trajectory_means.tsv")
  coverage_n <- tabulate(as.integer(coverage_code) + 1L, nbins = 64L)
  patterns <- preflight
  patterns$loci <- coverage_n
  patterns$finite_test_intermediate <- tabulate(as.integer(coverage_code[eligible$Intermediate]) + 1L, nbins = 64L)
  patterns$finite_test_old <- tabulate(as.integer(coverage_code[eligible$Old]) + 1L, nbins = 64L)
  patterns$DML_union <- tabulate(as.integer(coverage_code[ui]) + 1L, nbins = 64L)
  write_tsv(patterns, "DSS_eligibility_by_coverage_pattern.tsv")
  write_tsv(data.frame(region = REGIONS, all_retained = counts_all,
    finite_Intermediate = region_counts(code, eligible$Intermediate),
    finite_Old = region_counts(code, eligible$Old), finite_either = region_counts(code, any_test),
    finite_both = region_counts(code, both_tests), no_finite_test = region_counts(code, !any_test),
    row.names = NULL), "DSS_eligibility_by_region.tsv")
  key <- data.frame(metric = c("retained_loci", "all_zero_coverage_in_six", "finite_methylation_mean",
    "methylated_mean_beta_ge_0.5", "finite_test_intermediate", "finite_test_old", "finite_test_either",
    "finite_test_both", "DML_intermediate", "DML_old", "DML_both_contrasts", "DML_union",
    "increasing", "decreasing", "flat_irregular", "union_with_missing_age_class_mean",
    "union_outside_common_test_background", "fit_and_save_seconds"),
    value = c(n, sum(zero), sum(observed_mean), sum(methylated),
      sum(eligible$Intermediate), sum(eligible$Old), sum(any_test), sum(both_tests),
      length(selected_rows$Intermediate), length(selected_rows$Old),
      length(intersect(selected_rows$Intermediate, selected_rows$Old)), nrow(union_df),
      trend_totals, sum(union_df$missing_any_class_mean), sum(selected_union & !both_tests), fit_seconds))
  write_tsv(key, "DSS_key_counts.tsv")
  write_tsv(data.frame(manuscript_label = MC[col_ord], sample = SAMPLES[col_ord],
    group = as.character(col_group)), "figure_column_order.tsv")
  flags <- as.integer(eligible$Intermediate) + 2L * as.integer(eligible$Old) +
    4L * as.integer(selected_union) + 8L * as.integer(methylated)
  save_fresh_rds(list(gr = gr, region_code = as.raw(code), region_levels = REGIONS,
    coverage_presence_code = coverage_code, coverage_bit_sample_order = SAMPLES,
    mean_raw_beta_across_observed_samples = mean_beta, flags = as.raw(flags),
    flag_bits = c(Intermediate_finite_p_and_fdr = 1L, Old_finite_p_and_fdr = 2L,
      DML_union = 4L, methylated_mean_beta_ge_0.5 = 8L)),
    file.path(data_out, "all_locus_background_and_eligibility.rds"))
  after <- input_manifest(before$file); write_tsv(after, "input_manifest_after.tsv")
  if (!identical(before, after)) stop("An input changed during the DSS run.")
  capture.output(sessionInfo(), file = file.path(reports, "sessionInfo.txt"))
  writeLines(c(
    "Fresh DSS numerical reconstruction completed. No final figure has been generated.",
    "The supplied follow-up run was verified against reviewed new6/GFF manifests and the complete mask-union gate.",
    "All retained rows, including zero-coverage rows, were supplied to the original ~group model; no added depth filter or cache reuse.",
    "DMLfit.multiFactor smoothing=FALSE; coefficient tests groupIntermediate and groupOld; FDR<=0.05 separately, then their union.",
    "A union row carries the smaller contrast-specific FDR, not a new FDR calculated over a pooled set of tests.",
    "The original 2-kb promoter window takes priority over reduced exon+intron body annotation; other positions are intergenic.",
    "Methylated CpGs use mean raw beta across observed specimens >=0.5. The all-retained background includes unobserved rows.",
    "Primary composition/enrichment uses all_retained, matching the original background definition.",
    "Eligibility sensitivities use finite p AND finite FDR in either contrast, or both contrasts; selected sets are restricted to each stated universe.",
    "The common-test sensitivity reports any union DMLs excluded from that restricted universe; it does not change the primary union.",
    "Methylation sensitivity also uses any_observed_methylation. No sensitivity background silently replaces the main analysis.",
    "Each Fisher table compares selected loci against the remaining loci in the universe, with no overlapping selected/all rows.",
    "Fisher tests are two-sided; conditional odds ratios and 95% CIs are reported. BH correction is over three regions per source/background.",
    "Numeric TSV doubles are explicitly serialized with 17 significant digits to preserve near-tie distinctions.",
    "The compressed union table in reports/ includes both contrast coefficients/SEs/statistics/P/FDR, six raw betas, age-class means, differences and standardized plot values.",
    "DSS coefficients are on its arcsine-transformed scale; the separate raw class-mean differences are methylation-fraction differences.",
    "Directional trends require strict monotonic age-class means and net Old-Young change >=0.10. Missing means remain Flat/Irregular and are counted.",
    "Raw and standardized full union figure inputs are retained under data/. No random heatmap/trajectory display sample was drawn.",
    "Later display sampling should retain seed 1, a 6000-row heatmap cap and 400 trajectories per trend; original heatmap sampling was unstratified.",
    "Return reports/ and root completion/failure markers. Keep data/ fit/test/locus/figure objects on the cluster."
  ), file.path(reports, "README_results.txt"))
  cat("DSS reconstruction finished:", out, "\n")
  writeLines("Fresh DSS numerical outputs completed; review results before publication.", file.path(out, "COMPLETED.txt"))
  completed <- TRUE
  invisible(out)
}

tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) {
  if (!is.null(run_context$log) && file.exists(run_context$log))
    cat("ERROR: ", conditionMessage(e), "\n", file = run_context$log, append = TRUE, sep = "")
  message("ERROR: ", conditionMessage(e)); quit(status = 1L)
})
