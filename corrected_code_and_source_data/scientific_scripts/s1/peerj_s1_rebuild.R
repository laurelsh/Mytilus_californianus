#!/usr/bin/env Rscript
# Figure S1 reconstruction, from an explicitly verified follow-up run.
# Rscript peerj_s1_rebuild.R --preflight
# Rscript peerj_s1_rebuild.R PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR REVIEWED_PHASE_RULES_JSON
# Sources are read only. All writes are confined to the new output directory.

required_packages <- c("bsseq", "GenomicRanges", "IRanges", "S4Vectors",
  "GenomeInfoDb", "SummarizedExperiment", "Biostrings", "Rsamtools",
  "rtracklayer", "jsonlite", "digest", "data.table")
expected_samples <- c("M44-9-1yr", "M45-11-5yr", "M46-14-4yr", "M47-15-6yr",
  "M48-18-8yr", "M49-19-8yr", "M50-24-1yr")
context <- new.env(parent = emptyenv())
context$log <- NULL

load_packages <- function() {
  missing <- required_packages[!vapply(required_packages, requireNamespace,
    logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages({ library(bsseq); library(GenomicRanges)
    library(Biostrings); library(data.table) })
  data.table::setDTthreads(1L)
}
md5 <- function(path) unname(tools::md5sum(path))
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
seqhash <- function(x) digest::digest(as.character(x), algo = "sha256", serialize = FALSE)
now <- function() format(Sys.time(), tz = "UTC", usetz = TRUE)
read_tsv <- function(path) data.table::fread(path, sep = "\t", header = TRUE,
  data.table = FALSE, showProgress = FALSE, na.strings = "NA")
read_json <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)
input_record <- function(paths) {
  paths <- unique(normalizePath(paths, mustWork = TRUE))
  fi <- file.info(paths)
  data.frame(path = paths, bytes = fi$size,
    modified_UTC = format(fi$mtime, tz = "UTC", usetz = TRUE),
    MD5 = vapply(paths, md5, ""), stringsAsFactors = FALSE)
}
same_path <- function(a, b) identical(normalizePath(a, mustWork = TRUE),
  normalizePath(b, mustWork = TRUE))
inside <- function(path, directory) startsWith(normalizePath(path, mustWork = TRUE),
  paste0(normalizePath(directory, mustWork = TRUE), .Platform$file.sep))
find_input <- function(project, relative, required = TRUE) {
  paths <- unique(c(file.path(project, "data", relative), file.path(project, relative),
    file.path(project, "1", "data", relative), file.path(project, "1", relative)))
  paths <- unique(normalizePath(paths[file.exists(paths) & !dir.exists(paths)],
    mustWork = TRUE))
  if (!length(paths)) {
    if (required) stop("Required input not found: ", relative)
    return(NULL)
  }
  if (length(paths) > 1L && length(unique(vapply(paths, md5, ""))) > 1L)
    stop("Conflicting copies of ", relative, ": ", paste(paths, collapse = "; "))
  paths[1L]
}

validate_followup <- function(project, followup) {
  status_path <- file.path(followup, "run_status.json")
  status <- read_json(status_path)
  required_stages <- c("mask_comparison", "input_rebuild", "object_preflight",
    "regional_preflight", "regional_analysis")
  if (!identical(status$status, "completed") || !same_path(status$project, project) ||
      !all(required_stages %in% names(status$stage_exit_status)) ||
      any(unlist(status$stage_exit_status[required_stages]) != 0))
    stop("The supplied follow-up run has not completed every required stage successfully.")
  sm <- status$selected_mask
  if (!identical(sm$policy, "inclusive_ALT") ||
      !isTRUE(sm$legacy_physical_union_identity_verified))
    stop("Follow-up does not select the verified faithful inclusive-ALT mask.")
  mask_report <- status$mask_policy_report
  if (!inside(mask_report, followup)) stop("Mask report is not inside the supplied follow-up run.")
  gate <- read_json(mask_report)
  comp <- gate$comparisons$legacy_vs_inclusive
  if (!identical(gate$status, "completed") || !isTRUE(gate$selection_allowed) ||
      !isTRUE(comp$equal_physical_union) ||
      !isTRUE(comp$totals$symmetric_difference_bp == 0) ||
      !isTRUE(comp$totals$a_only_bp == 0) || !isTRUE(comp$totals$b_only_bp == 0) ||
      !identical(gate$selected_mask$sha256, sm$sha256) ||
      !same_path(gate$selected_mask$path, sm$path) ||
      !identical(gate$input_files$inclusive$sha256, sm$sha256))
    stop("The complete physical-mask equality gate is inconsistent or has not passed.")
  if (!identical(sha256(sm$path), sm$sha256)) stop("Selected mask SHA256 no longer matches its gate.")
  manifest_path <- file.path(followup, "corrected_inputs", "corrected_object_files.tsv")
  manifest <- read_tsv(manifest_path)
  row <- manifest[manifest$object_name == "BSseq_obj_masked7" & manifest$samples == 7, ]
  if (nrow(row) != 1L || !inside(row$file, file.path(followup, "corrected_inputs")) ||
      !file.exists(file.path(followup, "corrected_inputs", "COMPLETED.txt")))
    stop("No unique completed seven-specimen object is declared by the follow-up manifest.")
  if (!identical(md5(row$file), as.character(row$MD5)) || file.info(row$file)$size != row$bytes)
    stop("Corrected seven-specimen object fingerprint does not match its manifest.")
  regional_manifest <- file.path(followup, "regional_analysis", "reports", "input_manifest.tsv")
  gff_manifest <- read_tsv(regional_manifest)
  gr <- gff_manifest[basename(gff_manifest$file) == "GCF_021869535.1_genomic.gff", ]
  if (nrow(gr) != 1L) stop("Prior regional run does not identify one GFF fingerprint.")
  list(status = status, mask = sm, mask_report = mask_report, object_row = row,
    gff_row = gr, paths = c(status_path, mask_report, manifest_path, regional_manifest, sm$path))
}

# Fingerprints of the exact four-record diagnostic reviewed on 12 December 2026.
reviewed_phase_diagnostic_sha256 <- "838ffd915af5c3d4ab031b9dc8b9665a42f0a9861b851539bb38571999af2ec9"
reviewed_phase_input_MD5 <- c(
  gff = "7228472f08029bdff91c78a54e37e37f",
  cds_fasta = "decc23c2ef3487d0dcdd8d88e111b949",
  genome = "d3bf308c2c4c10e4654a05208548dbd6",
  genome_fai = "404b21f2c60867fd1cb910e3fb592cae")
reviewed_phase_targets <- list(
  "rna-XM_052231982.1" = list(
    transcript_id = "rna-XM_052231982.1",
    gene_id = "127725152",
    protein_id = "XP_052087942.1",
    sequence = "NW_026262628.1",
    strand = "-",
    CDS_signature = "NW_026262628.1:-:21091-21187,22519-22879",
    annotated_CDS_length = 458L,
    full_CDS_sha256 = "47be59c9ddccc6fc0c59cd171c237b7addfd4f100399f83e90c964967bd4e557",
    first_CDS_phase = 2L,
    fasta_record_id = "lcl|NW_026262628.1_cds_XP_052087942.1_13154",
    fasta_length = 456L,
    fasta_sha256 = "efb459afd7c36a7af6e4c426099c7484a824a0b46878e32b41837e30732cf273"),
  "rna-XM_052207843.1" = list(
    transcript_id = "rna-XM_052207843.1",
    gene_id = "127703763",
    protein_id = "XP_052063803.1",
    sequence = "NW_026262702.1",
    strand = "-",
    CDS_signature = "NW_026262702.1:-:1406300-1406441,1407904-1408024,1410782-1411048,1411694-1411829,1413033-1413271",
    annotated_CDS_length = 905L,
    full_CDS_sha256 = "e958393015e6839d9eef7d23605980673f14d106d308870dc2b71e380fd53f59",
    first_CDS_phase = 2L,
    fasta_record_id = "lcl|NW_026262702.1_cds_XP_052063803.1_36067",
    fasta_length = 903L,
    fasta_sha256 = "4a80592853cc5a65ba1adf7d46cac3326572768306b89d25681607d03d39b79c"),
  "rna-XM_052207877.1" = list(
    transcript_id = "rna-XM_052207877.1",
    gene_id = "127703800",
    protein_id = "XP_052063837.1",
    sequence = "NW_026262703.1",
    strand = "-",
    CDS_signature = "NW_026262703.1:-:1314042-1314674,1315128-1315324",
    annotated_CDS_length = 830L,
    full_CDS_sha256 = "9e1008fa4e5edbdfe15aeafb3b87f173ebdb112294224f52168a76ade52e4223",
    first_CDS_phase = 2L,
    fasta_record_id = "lcl|NW_026262703.1_cds_XP_052063837.1_36094",
    fasta_length = 828L,
    fasta_sha256 = "336bd30c5ca23424f1a3d39342848c5c013c3a72a0e1cb28dbc5ed690dea6447"),
  "rna-XM_052216219.1" = list(
    transcript_id = "rna-XM_052216219.1",
    gene_id = "127710388",
    protein_id = "XP_052072179.1",
    sequence = "NW_026262729.1",
    strand = "+",
    CDS_signature = "NW_026262729.1:+:36-228,2200-2304,5913-6122,6915-7029,9256-9945",
    annotated_CDS_length = 1313L,
    full_CDS_sha256 = "467102235da380b0967a9f375176108408eaff81d817ce24fcf973865ceee257",
    first_CDS_phase = 2L,
    fasta_record_id = "lcl|NW_026262729.1_cds_XP_052072179.1_43391",
    fasta_length = 1311L,
    fasta_sha256 = "fd3a5e548cc52a6d945b43367ad3d1c91520a088e7aa8e67fd0c3d60fa57fb72")
)

# Full annotated CDS remains the analysis feature. Only the temporary reference
# comparison can omit the annotated initial partial codon.
cds_reference_accepted <- function(status) {
  !is.na(status) & status %in% c("exact_match", "exact_annotated_5prime_phase_omission")
}

same_approval_scalar <- function(observed, expected) {
  if (length(observed) != 1L || length(expected) != 1L || is.na(observed) || is.na(expected)) return(FALSE)
  if (is.numeric(expected)) return(is.numeric(observed) && identical(as.numeric(observed), as.numeric(expected)))
  is.character(observed) && identical(observed, expected)
}

load_phase_approval <- function(path, input_paths) {
  path <- normalizePath(path, mustWork = TRUE)
  rule <- read_json(path)
  if (!identical(rule$schema, "peerj_s1_phase_identity_v1") ||
      !identical(rule$diagnostic_summary_sha256, reviewed_phase_diagnostic_sha256))
    stop("The phase approval does not identify the reviewed diagnostic and schema.")
  if (!setequal(names(rule$input_MD5), names(reviewed_phase_input_MD5)) ||
      !setequal(names(input_paths), names(reviewed_phase_input_MD5)))
    stop("The phase approval must identify exactly the four reviewed source inputs.")
  for (key in names(reviewed_phase_input_MD5)) {
    expected <- unname(reviewed_phase_input_MD5[[key]])
    if (!identical(rule$input_MD5[[key]], expected) || !identical(md5(input_paths[[key]]), expected))
      stop("Phase-identity source fingerprint differs from the reviewed input: ", key)
  }
  if (!is.list(rule$targets) || length(rule$targets) != length(reviewed_phase_targets))
    stop("The phase approval must contain exactly the four reviewed transcripts.")
  ids <- vapply(rule$targets, function(x) {
    if (!is.character(x$transcript_id) || length(x$transcript_id) != 1L || is.na(x$transcript_id))
      stop("Invalid transcript ID in phase approval.")
    x$transcript_id
  }, "")
  if (anyDuplicated(ids) || !setequal(ids, names(reviewed_phase_targets)))
    stop("Phase approval contains an unexpected or duplicate transcript.")
  targets <- setNames(rule$targets, ids)
  for (id in names(reviewed_phase_targets)) {
    expected <- reviewed_phase_targets[[id]]
    supplied <- targets[[id]]
    if (!setequal(names(supplied), names(expected)) ||
        !all(vapply(names(expected), function(key) same_approval_scalar(supplied[[key]], expected[[key]]), logical(1))))
      stop("Phase approval differs from the reviewed target fingerprints: ", id)
  }
  list(path = path, sha256 = sha256(path), diagnostic_summary_sha256 = rule$diagnostic_summary_sha256,
    input_MD5 = rule$input_MD5, targets = targets)
}

ordered_cds_phase_metadata <- function(segment_table, orientation) {
  if (!orientation %in% c("+", "-") || !nrow(segment_table))
    return(list(order = integer(), first_phase = NA_integer_, first_5prime_partial = FALSE,
      phase_chain_consistent = FALSE, expected_phases = integer()))
  ord <- order(segment_table$start, segment_table$end, decreasing = orientation == "-")
  z <- segment_table[ord, , drop = FALSE]
  ptext <- as.character(z$phase)
  valid <- !is.na(ptext) & grepl("^[012]$", ptext)
  phases <- suppressWarnings(as.integer(ptext))
  widths <- z$end - z$start + 1L
  first_phase <- if (valid[1L]) phases[1L] else NA_integer_
  boundary <- if (orientation == "+") as.character(z$start_range[1L]) else as.character(z$end_range[1L])
  boundary_partial <- length(boundary) == 1L && !is.na(boundary) &&
    grepl(if (orientation == "+") "^\\.,[0-9]+$" else "^[0-9]+,\\.$", boundary)
  partial_flag <- length(z$partial) >= 1L && !is.na(z$partial[1L]) &&
    identical(tolower(as.character(z$partial[1L])), "true")
  chain_valid <- all(valid) && all(is.finite(widths)) && all(widths > 0L)
  expected <- if (chain_valid) as.integer((first_phase - c(0L, head(cumsum(widths), -1L))) %% 3L) else rep(NA_integer_, nrow(z))
  list(order = ord, first_phase = first_phase,
    first_5prime_partial = boundary_partial && partial_flag,
    phase_chain_consistent = chain_valid && all(phases == expected), expected_phases = expected)
}

phase_identity_check <- function(full_sequence, ann_row, segment_table, candidate_rows, approved_target) {
  fail <- function(reason) list(accepted = FALSE, reason = reason, omitted_bp = NA_integer_,
    comparison_length = NA_integer_, comparison_sha256 = NA_character_)
  if (is.null(approved_target)) return(fail("not_one_of_the_reviewed_phase_targets"))
  if (nrow(candidate_rows) != 1L) return(fail("phase_rule_requires_one_identifier_linked_FASTA_record"))
  mapping <- c(transcript_id = "transcript_id", gene_id = "gene_id", protein_id = "protein_id",
    sequence = "sequence", strand = "strand", CDS_signature = "CDS_signature",
    annotated_CDS_length = "CDS_length")
  for (key in names(mapping)) {
    if (!same_approval_scalar(ann_row[[mapping[[key]]]], approved_target[[key]]))
      return(fail(paste0("reviewed_annotation_identity_mismatch_", key)))
  }
  if (!isTRUE(ann_row$representative) || !isTRUE(ann_row$mRNA_5prime_incomplete) ||
      !identical(as.character(ann_row$promoter_exclusion), "annotated_5prime_end_incomplete"))
    return(fail("reviewed_representative_or_promoter_exclusion_changed"))
  meta <- ordered_cds_phase_metadata(segment_table, as.character(ann_row$strand))
  if (!meta$first_5prime_partial) return(fail("first_CDS_is_not_explicitly_5prime_partial"))
  if (is.na(meta$first_phase) || !meta$first_phase %in% c(1L, 2L) ||
      !same_approval_scalar(meta$first_phase, approved_target$first_CDS_phase))
    return(fail("first_CDS_phase_differs_from_reviewed_nonzero_phase"))
  if (!meta$phase_chain_consistent) return(fail("CDS_phase_chain_inconsistent"))
  full_text <- as.character(full_sequence)
  if (length(full_text) != 1L || nchar(full_text) != ann_row$CDS_length ||
      !identical(seqhash(full_text), approved_target$full_CDS_sha256))
    return(fail("full_annotated_CDS_fingerprint_mismatch"))
  ref <- candidate_rows[1L, , drop = FALSE]
  ref_mapping <- c(fasta_record_id = "record_id", fasta_length = "length", fasta_sha256 = "sequence_sha256")
  for (key in names(ref_mapping)) {
    if (!same_approval_scalar(ref[[ref_mapping[[key]]]], approved_target[[key]]))
      return(fail(paste0("reviewed_FASTA_fingerprint_mismatch_", key)))
  }
  if (!identical(as.character(ref$protein_id), as.character(ann_row$protein_id)) ||
      !identical(as.character(ref$gene_id), as.character(ann_row$gene_id)))
    return(fail("FASTA_gene_or_protein_identity_missing_or_disagrees"))
  if (!isTRUE(ref$FASTA_frame_field_n == 1L) || !isTRUE(ref$FASTA_partial_field_n == 1L) ||
      !isTRUE(ref$FASTA_frame == meta$first_phase + 1L) ||
      !identical(as.character(ref$FASTA_partial), "5'"))
    return(fail("FASTA_partial_or_frame_does_not_confirm_initial_phase"))
  # This temporary string is used ONLY for reference identity. Never replace
  # joined$sequence, the full CDS composition, CDS_length or genomic intervals.
  compared <- substring(full_text, meta$first_phase + 1L)
  compared_hash <- seqhash(compared)
  if (nchar(full_text) - nchar(compared) != meta$first_phase ||
      nchar(compared) != ref$length || !identical(compared_hash, as.character(ref$sequence_sha256)))
    return(fail("initial_phase_omission_does_not_exactly_match_FASTA"))
  list(accepted = TRUE, reason = "reviewed_5prime_partial_phase_exact_suffix",
    omitted_bp = meta$first_phase, comparison_length = nchar(compared), comparison_sha256 = compared_hash)
}

header_field_lists <- function(headers, field) {
  pattern <- paste0("\\[", field, "=([^\\]]+)\\]")
  matches <- regmatches(headers, gregexpr(pattern, headers, perl = TRUE))
  lapply(matches, function(values) sub(pattern, "\\1", values, perl = TRUE))
}

# rtracklayer parses GFF3 Parent/Dbxref lists and percent escapes.
attribute_list <- function(gr, key) {
  if (!key %in% names(S4Vectors::mcols(gr))) return(rep(list(character()), length(gr)))
  x <- S4Vectors::mcols(gr)[[key]]
  if (methods::is(x, "List") || is.list(x)) {
    ans <- lapply(x, as.character)
  } else ans <- lapply(as.character(x), function(v) v)
  # A dot in start_range/end_range encodes an incomplete boundary and is data.
  lapply(ans, function(v) unique(v[!is.na(v) & nzchar(v) &
    (v != "." | key %in% c("start_range", "end_range"))]))
}
attribute_one <- function(gr, key) vapply(attribute_list(gr, key), function(v)
  if (length(v) == 1L) v else if (!length(v)) NA_character_ else paste(v, collapse = "|"), "")
geneid_list <- function(gr) lapply(attribute_list(gr, "Dbxref"), function(v) {
  v <- v[grepl("^GeneID:[0-9]+$", v)]
  unique(sub("^GeneID:", "", v))
})
first_scalar <- function(values, fallback = NA_character_) {
  values <- unique(values[!is.na(values) & nzchar(values)])
  if (length(values) == 1L) values else fallback
}
empty_reason <- function(x) if (length(x)) paste(unique(x), collapse = "|") else ""
is_partial_range <- function(x) !is.na(x) & grepl("(^|,)\\.($|,)", x)

build_annotation <- function(gff, ref_lengths) {
  type <- as.character(gff$type)
  relevant <- which(type %in% c("gene", "mRNA", "CDS"))
  gff <- gff[relevant]; type <- type[relevant]
  ids <- attribute_one(gff, "ID")
  parents <- attribute_list(gff, "Parent")
  dbgenes <- geneid_list(gff)
  txacc <- attribute_one(gff, "transcript_id")
  names_attr <- attribute_one(gff, "Name")
  protein <- attribute_one(gff, "protein_id")
  partial <- attribute_one(gff, "partial")
  start_range <- vapply(attribute_list(gff, "start_range"), paste, "", collapse = ",")
  end_range <- vapply(attribute_list(gff, "end_range"), paste, "", collapse = ",")
  exception <- attribute_one(gff, "exception")
  phase <- if ("phase" %in% names(S4Vectors::mcols(gff))) as.character(gff$phase) else rep(NA_character_, length(gff))
  ss <- as.character(seqnames(gff)); st <- start(gff); en <- end(gff)
  strands <- as.character(strand(gff))
  signature <- paste(type, ids, ss, st, en, strands, phase,
    vapply(parents, paste, "", collapse = ","),
    vapply(dbgenes, paste, "", collapse = ","), txacc, protein,
    partial, start_range, end_range, exception, sep = "\t")
  exact_duplicate <- duplicated(signature)
  gene_rows <- which(type == "gene" & !exact_duplicate)
  mrna_rows <- which(type == "mRNA" & !exact_duplicate)
  cds_rows <- which(type == "CDS" & !exact_duplicate)
  genes_by_id <- split(gene_rows, ids[gene_rows])
  cds_parent <- rep(cds_rows, lengths(parents[cds_rows]))
  cds_tx <- unlist(parents[cds_rows], use.names = FALSE)
  cds_by_tx <- split(cds_parent, cds_tx)
  duplicate_tx_ids <- unique(ids[mrna_rows][duplicated(ids[mrna_rows])])
  orphan <- data.frame(source_GFF_row = relevant[cds_rows], CDS_ID = ids[cds_rows],
    Parent = vapply(parents[cds_rows], paste, "", collapse = ","),
    has_mRNA_parent = vapply(parents[cds_rows], function(p) any(p %in% ids[mrna_rows]), logical(1)),
    unresolved_mRNA_parents = vapply(parents[cds_rows], function(p)
      paste(setdiff(p, ids[mrna_rows]), collapse = "|"), ""),
    stringsAsFactors = FALSE)
  records <- vector("list", length(mrna_rows)); segments <- vector("list", length(mrna_rows))
  for (j in seq_along(mrna_rows)) {
    i <- mrna_rows[j]; id <- ids[i]; reason <- character()
    if (is.na(id) || !nzchar(id)) reason <- c(reason, "missing_transcript_ID")
    if (!is.na(id) && id %in% duplicate_tx_ids) reason <- c(reason, "conflicting_duplicate_transcript_ID")
    pr <- parents[[i]]
    grow <- if (length(pr) == 1L) genes_by_id[[pr]] else NULL
    if (length(pr) != 1L || length(grow) != 1L) reason <- c(reason, "unresolved_single_gene_parent")
    gids <- unique(c(dbgenes[[i]], if (length(grow) == 1L) dbgenes[[grow]] else character()))
    if (length(gids) != 1L) reason <- c(reason, "missing_or_conflicting_GeneID")
    ci <- if (!is.na(id)) cds_by_tx[[id]] else NULL
    if (!length(ci)) reason <- c(reason, "no_CDS")
    if (length(ci)) {
      # Exact repeated coordinate/phase annotations do not multiply observations.
      geometry_key <- paste(ss[ci], st[ci], en[ci], strands[ci], phase[ci], protein[ci], sep = ":")
      ci <- ci[!duplicated(geometry_key)]
      cds_gids <- unique(unlist(dbgenes[ci], use.names = FALSE))
      if (length(cds_gids) && (length(gids) != 1L || any(cds_gids != gids[1L])))
        reason <- c(reason, "CDS_GeneID_disagrees_with_transcript")
      if (any(ss[ci] != ss[i]) || any(strands[ci] != strands[i]))
        reason <- c(reason, "CDS_sequence_or_strand_disagrees")
      if (any(st[ci] < st[i] | en[ci] > en[i])) reason <- c(reason, "CDS_outside_mRNA")
      ci <- ci[order(st[ci], en[ci])]
      if (length(ci) > 1L && any(st[ci][-1L] <= cummax(en[ci])[-length(ci)]))
        reason <- c(reason, "nonidentical_overlapping_CDS_segments")
    }
    valid_sequence <- ss[i] %in% names(ref_lengths)
    if (!valid_sequence || st[i] < 1L || en[i] < st[i] ||
        (valid_sequence && en[i] > ref_lengths[[ss[i]]])) reason <- c(reason, "mRNA_reference_bounds_invalid")
    if (!strands[i] %in% c("+", "-")) reason <- c(reason, "unknown_strand")
    if (length(grow) == 1L && (ss[grow] != ss[i] || strands[grow] != strands[i] ||
        st[i] < st[grow] || en[i] > en[grow])) reason <- c(reason, "mRNA_gene_geometry_disagrees")
    prot <- if (length(ci)) unique(protein[ci][!is.na(protein[ci])]) else character()
    if (length(prot) != 1L) reason <- c(reason, "missing_or_multiple_protein_IDs")
    acc <- txacc[i]
    if (is.na(acc) || !nzchar(acc)) {
      acc <- if (!is.na(names_attr[i]) && grepl("^[NX][MR]_[0-9]+\\.[0-9]+$", names_attr[i])) names_attr[i] else NA_character_
    }
    sr <- start_range[i]; er <- end_range[i]
    incomplete5 <- if (strands[i] == "+") is_partial_range(sr) else if (strands[i] == "-") is_partial_range(er) else TRUE
    incomplete3 <- if (strands[i] == "+") is_partial_range(er) else if (strands[i] == "-") is_partial_range(sr) else TRUE
    tss <- if (strands[i] == "+") st[i] else en[i]
    ps <- if (strands[i] == "+") tss - 1000L else tss + 1L
    pe <- if (strands[i] == "+") tss - 1L else tss + 1000L
    if (valid_sequence) { ps <- max(1L, ps); pe <- min(ref_lengths[[ss[i]]], pe) }
    prom_reason <- if (incomplete5) "annotated_5prime_end_incomplete" else ""
    if (!valid_sequence || pe < ps) prom_reason <- empty_reason(c(prom_reason[prom_reason != ""], "empty_or_invalid_promoter"))
    cds_length <- if (length(ci)) sum(width(IRanges::reduce(IRanges::IRanges(st[ci], en[ci])))) else 0L
    cds_start <- if (length(ci)) if (strands[i] == "+") min(st[ci]) else max(en[ci]) else NA_integer_
    records[[j]] <- data.frame(annotation_index = j, source_GFF_row = relevant[i],
      gene_id = if (length(gids) == 1L) gids else NA_character_,
      gene_GFF_ID = if (length(pr) == 1L) pr else paste(pr, collapse = "|"),
      transcript_id = if (is.na(id)) paste0("missing-ID-row-", relevant[i]) else id,
      transcript_accession = acc, tie_key = if (!is.na(acc)) acc else id,
      protein_id = if (length(prot) == 1L) prot else paste(prot, collapse = "|"),
      sequence = ss[i], strand = strands[i], mRNA_start = st[i], mRNA_end = en[i],
      annotated_TSS = tss, CDS_5prime_position = cds_start,
      mRNA_to_CDS_5prime_distance = abs(cds_start - tss), CDS_length = cds_length,
      CDS_segments = length(ci), CDS_joined = length(ci) > 1L,
      partial_annotation = (!is.na(partial[i]) && tolower(partial[i]) == "true") ||
        any(!is.na(partial[ci]) & tolower(partial[ci]) == "true"),
      mRNA_5prime_incomplete = incomplete5, mRNA_3prime_incomplete = incomplete3,
      start_range = sr, end_range = er,
      annotation_exception = paste(unique(c(exception[i], exception[ci])[!is.na(c(exception[i], exception[ci]))]), collapse = "|"),
      structural_exclusion = empty_reason(reason),
      promoter_start = as.integer(ps), promoter_end = as.integer(pe),
      promoter_length = as.integer(max(0, pe - ps + 1)),
      promoter_clipped = max(0, pe - ps + 1) != 1000,
      promoter_exclusion = prom_reason, stringsAsFactors = FALSE)
    segments[[j]] <- data.frame(start = st[ci], end = en[ci], phase = phase[ci],
      start_range = start_range[ci], end_range = end_range[ci], partial = partial[ci],
      source_GFF_row = relevant[ci], stringsAsFactors = FALSE)
  }
  annotation <- data.table::rbindlist(records, fill = TRUE)
  annotation[, eligible := structural_exclusion == ""]
  annotation[, representative := FALSE]
  annotation[, longest_CDS_candidate := FALSE]
  annotation[, longest_CDS_tie_n := NA_integer_]
  for (rows in split(which(annotation$eligible), annotation$gene_id[annotation$eligible])) {
    longest <- rows[annotation$CDS_length[rows] == max(annotation$CDS_length[rows])]
    ordered <- longest[order(annotation$tie_key[longest], annotation$transcript_id[longest], method = "radix")]
    annotation$longest_CDS_candidate[longest] <- TRUE
    annotation$representative[ordered[1L]] <- TRUE
    annotation$longest_CDS_tie_n[rows] <- length(longest)
  }
  if (!any(annotation$representative) || anyDuplicated(annotation$gene_id[annotation$representative]))
    stop("Representative selection did not yield unique genes.")
  list(annotation = as.data.frame(annotation), segments = segments,
    orphan_CDS = orphan[!orphan$has_mRNA_parent | nzchar(orphan$unresolved_mRNA_parents), ],
    duplicate_rows = data.frame(source_GFF_row = relevant[exact_duplicate], ID = ids[exact_duplicate], type = type[exact_duplicate]))
}

composition <- function(sequence) {
  dna <- Biostrings::DNAString(toupper(as.character(sequence)))
  L <- length(dna); counts <- Biostrings::alphabetFrequency(dna, baseOnly = TRUE)
  C <- unname(counts["C"]); G <- unname(counts["G"])
  CG <- Biostrings::countPattern("CG", dna, fixed = TRUE)
  data.frame(length = L, N_C = C, N_G = G, N_CG = CG,
    N_ambiguous = unname(counts["other"]),
    CpG_oe = if (L > 1 && C > 0 && G > 0) CG * L^2 / (C * G * (L - 1)) else NA_real_,
    sequence_sha256 = seqhash(dna), stringsAsFactors = FALSE)
}
join_cds <- function(blocks, orientation, segment_table) {
  ord <- order(segment_table$start, segment_table$end, decreasing = orientation == "-")
  strings <- blocks[ord]
  if (orientation == "-") strings <- Biostrings::reverseComplement(strings)
  ch <- as.character(strings)
  junction_CG <- if (length(ch) > 1L) substring(ch[-length(ch)], nchar(ch[-length(ch)])) == "C" &
    substring(ch[-1L], 1L, 1L) == "G" else logical()
  rows <- segment_table[ord, , drop = FALSE]
  separated <- if (nrow(rows) <= 1L) logical() else if (orientation == "+")
    rows$start[-1L] > rows$end[-nrow(rows)] + 1L else rows$end[-1L] < rows$start[-nrow(rows)] - 1L
  list(sequence = Biostrings::DNAString(paste(ch, collapse = "")),
    segment_junction_CG = sum(junction_CG), noncontiguous_junction_CG = sum(junction_CG & separated))
}
header_field <- function(headers, field) {
  pattern <- paste0("\\[", field, "=([^\\]]+)\\]")
  matches <- regexec(pattern, headers, perl = TRUE)
  vapply(regmatches(headers, matches), function(z) if (length(z) > 1L) z[2L] else NA_character_, "")
}
fasta_catalog <- function(path) {
  dna <- Biostrings::readDNAStringSet(path, use.names = TRUE)
  header <- names(dna); protein <- header_field(header, "protein_id")
  dbx <- header_field(header, "db_xref")
  match_gid <- regexec("(?:^|[,;])GeneID:([0-9]+)(?:$|[,;])", dbx, perl = TRUE)
  gids <- vapply(regmatches(dbx, match_gid), function(v) if (length(v) > 1L) v[2L] else NA_character_, "")
  frames <- header_field_lists(header, "frame")
  partials <- header_field_lists(header, "partial")
  frame <- vapply(frames, function(v) if (length(v) == 1L && grepl("^[123]$", v)) as.integer(v) else NA_integer_, integer(1))
  catalog <- data.frame(record_id = sub("[[:space:]].*$", "", header),
    protein_id = protein, gene_id = gids, length = width(dna),
    FASTA_frame = frame, FASTA_frame_field_n = lengths(frames),
    FASTA_partial = vapply(partials, paste, "", collapse = "|"), FASTA_partial_field_n = lengths(partials),
    sequence_sha256 = vapply(seq_along(dna), function(i) seqhash(dna[[i]]), ""), stringsAsFactors = FALSE)
  if (anyDuplicated(catalog$record_id)) stop("CDS FASTA contains duplicate record identifiers.")
  list(catalog = catalog, by_protein = split(seq_len(nrow(catalog)), catalog$protein_id))
}

sequence_features <- function(annotation, segments, fasta, fai, cds_path, progress = TRUE, phase_rule = NULL) {
  reference <- Rsamtools::FaFile(fasta, index = fai)
  open(reference); on.exit(close(reference))
  catlog <- fasta_catalog(cds_path)
  n <- nrow(annotation)
  cds_results <- prom_results <- vector("list", n)
  annotation$CDS_reference_status <- "not_structurally_eligible"
  annotation$CDS_reference_records <- ""
  annotation$CDS_reference_candidate_n <- 0L
  annotation$CDS_reference_validation_mode <- "not_accepted"
  annotation$CDS_reference_validation_reason <- "not_structurally_eligible"
  annotation$CDS_reference_omitted_bp <- NA_integer_
  annotation$CDS_reference_comparison_length <- NA_integer_
  annotation$CDS_reference_comparison_sha256 <- ""
  annotation$CDS_full_sequence_sha256 <- ""
  annotation$CDS_first_segment_phase <- NA_integer_
  annotation$CDS_first_segment_5prime_partial <- FALSE
  annotation$CDS_phase_chain_consistent <- FALSE
  annotation$CDS_signature <- annotation$promoter_signature <- ""
  annotation$CDS_segment_junction_CG <- annotation$CDS_noncontiguous_junction_CG <- NA_integer_
  for (chrom in unique(annotation$sequence[annotation$eligible])) {
    ix <- which(annotation$eligible & annotation$sequence == chrom)
    if (progress) cat("Sequence composition:", chrom, length(ix), "transcripts\n")
    sg <- data.table::rbindlist(lapply(ix, function(i) data.frame(transcript = i,
      segments[[i]][, c("start", "end")], stringsAsFactors = FALSE)))
    unique_blocks <- unique(sg[, .(start, end)])
    keys <- paste(unique_blocks$start, unique_blocks$end, sep = ":")
    block_gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(unique_blocks$start, unique_blocks$end), strand = "*")
    blocks <- Rsamtools::scanFa(reference, param = block_gr)
    if (length(blocks) != length(block_gr) || any(width(blocks) != width(block_gr)))
      stop("Reference extraction returned unexpected CDS block lengths.")
    for (i in ix) {
      z <- segments[[i]]
      b <- blocks[match(paste(z$start, z$end, sep = ":"), keys)]
      joined <- join_cds(b, annotation$strand[i], z)
      comp <- composition(joined$sequence)
      if (comp$length != annotation$CDS_length[i]) stop("CDS sequence length disagrees with selected annotation.")
      cds_results[[i]] <- comp
      annotation$CDS_segment_junction_CG[i] <- joined$segment_junction_CG
      annotation$CDS_noncontiguous_junction_CG[i] <- joined$noncontiguous_junction_CG
      annotation$CDS_signature[i] <- paste(chrom, annotation$strand[i], paste(z$start, z$end, sep = "-", collapse = ","), sep = ":")
      meta <- ordered_cds_phase_metadata(z, annotation$strand[i])
      annotation$CDS_first_segment_phase[i] <- meta$first_phase
      annotation$CDS_first_segment_5prime_partial[i] <- meta$first_5prime_partial
      annotation$CDS_phase_chain_consistent[i] <- meta$phase_chain_consistent
      annotation$CDS_full_sequence_sha256[i] <- comp$sequence_sha256
      candidates <- catlog$by_protein[[annotation$protein_id[i]]]
      if (length(candidates)) candidates <- candidates[is.na(catlog$catalog$gene_id[candidates]) |
        catlog$catalog$gene_id[candidates] == annotation$gene_id[i]]
      annotation$CDS_reference_candidate_n[i] <- length(candidates)
      if (!length(candidates)) {
        annotation$CDS_reference_status[i] <- "no_matching_protein_GeneID_record"
        annotation$CDS_reference_validation_reason[i] <- "no_matching_protein_GeneID_record"
      } else {
        matched <- candidates[catlog$catalog$sequence_sha256[candidates] == comp$sequence_sha256 &
          catlog$catalog$length[candidates] == comp$length]
        annotation$CDS_reference_records[i] <- paste(catlog$catalog$record_id[candidates], collapse = "|")
        if (length(matched) == length(candidates)) {
          annotation$CDS_reference_status[i] <- "exact_match"
          annotation$CDS_reference_validation_mode[i] <- "full_annotated_sequence_exact"
          annotation$CDS_reference_validation_reason[i] <- "full_annotated_sequence_exact"
          annotation$CDS_reference_omitted_bp[i] <- 0L
          annotation$CDS_reference_comparison_length[i] <- comp$length
          annotation$CDS_reference_comparison_sha256[i] <- comp$sequence_sha256
        } else if (length(matched)) {
          annotation$CDS_reference_status[i] <- "ambiguous_reference_sequences"
          annotation$CDS_reference_validation_reason[i] <- "mixed_exact_and_disagreeing_reference_candidates"
        } else {
          target <- if (is.null(phase_rule)) NULL else phase_rule$targets[[annotation$transcript_id[i]]]
          comparison <- phase_identity_check(joined$sequence, annotation[i, , drop = FALSE], z,
            catlog$catalog[candidates, , drop = FALSE], target)
          annotation$CDS_reference_status[i] <- if (comparison$accepted)
            "exact_annotated_5prime_phase_omission" else "sequence_disagreement"
          annotation$CDS_reference_validation_reason[i] <- comparison$reason
          if (comparison$accepted) {
            annotation$CDS_reference_validation_mode[i] <- "annotated_5prime_phase_omission_comparison_only"
            annotation$CDS_reference_omitted_bp[i] <- comparison$omitted_bp
            annotation$CDS_reference_comparison_length[i] <- comparison$comparison_length
            annotation$CDS_reference_comparison_sha256[i] <- comparison$comparison_sha256
          }
        }
      }
    }
    pi <- ix[annotation$promoter_exclusion[ix] == ""]
    if (length(pi)) {
      pg <- GenomicRanges::GRanges(chrom,
        IRanges::IRanges(annotation$promoter_start[pi], annotation$promoter_end[pi]), strand = "*")
      seqs <- Rsamtools::scanFa(reference, param = pg)
      if (length(seqs) != length(pg) || any(width(seqs) != width(pg))) stop("Promoter extraction length mismatch.")
      minus <- annotation$strand[pi] == "-"
      seqs[minus] <- Biostrings::reverseComplement(seqs[minus])
      for (j in seq_along(pi)) {
        i <- pi[j]; prom_results[[i]] <- composition(seqs[[j]])
        annotation$promoter_signature[i] <- paste(chrom, annotation$strand[i],
          annotation$promoter_start[i], annotation$promoter_end[i], sep = ":")
      }
    }
  }
  empty <- composition("N"); empty[,] <- NA
  cds <- as.data.frame(data.table::rbindlist(lapply(cds_results, function(x) if (is.null(x)) empty else x)))
  promoter <- as.data.frame(data.table::rbindlist(lapply(prom_results, function(x) if (is.null(x)) empty else x)))
  list(annotation = annotation, CDS = cds, Promoter = promoter, fasta_catalog = catlog$catalog)
}

make_feature_ranges <- function(annotation, segments, type) {
  ii <- which(annotation$eligible & cds_reference_accepted(annotation$CDS_reference_status))
  if (type == "Promoter") ii <- ii[annotation$promoter_exclusion[ii] == ""]
  pieces <- lapply(ii, function(i) {
    ir <- if (type == "CDS") IRanges::reduce(IRanges::IRanges(segments[[i]]$start, segments[[i]]$end)) else
      IRanges::IRanges(annotation$promoter_start[i], annotation$promoter_end[i])
    gr <- GenomicRanges::GRanges(annotation$sequence[i], ir, strand = "*")
    gr$transcript_index <- i
    gr
  })
  if (!length(pieces)) return(GenomicRanges::GRanges())
  unlist(GenomicRanges::GRangesList(pieces), use.names = FALSE)
}

# Each retained CpG-by-specimen observation has equal weight.
aggregate_features <- function(positions, M, Cov, feature_ranges, n_transcripts) {
  samples <- colnames(M)
  scalar_names <- c("overlapping_CpGs", "covered_CpGs", "observations_ge4", "beta_sum",
    "methylated_read_sum_ge4", "coverage_read_sum_ge4", "partner_G_outside_CpGs", "partner_G_outside_covered_CpGs")
  totals <- matrix(0, n_transcripts, length(scalar_names), dimnames = list(NULL, scalar_names))
  sample_n <- sample_sum <- matrix(0, n_transcripts, ncol(M), dimnames = list(NULL, samples))
  if (!length(positions) || !length(feature_ranges)) return(list(totals = totals, sample_n = sample_n, sample_sum = sample_sum))
  if (!identical(dim(M), dim(Cov)) || nrow(M) != length(positions) ||
      any(!is.finite(M)) || any(!is.finite(Cov)) || any(M < 0 | Cov < M) ||
      any(M != floor(M) | Cov != floor(Cov))) stop("Invalid count matrices for S1 aggregation.")
  good <- Cov >= 4
  beta <- M / Cov; beta[!good] <- 0
  obs <- rowSums(good); sums <- rowSums(beta)
  used_M <- M; used_M[!good] <- 0
  used_Cov <- Cov; used_Cov[!good] <- 0
  points <- GenomicRanges::GRanges(as.character(seqnames(feature_ranges)[1L]),
    IRanges::IRanges(positions, width = 1L), strand = "*")
  ov <- GenomicRanges::findOverlaps(points, feature_ranges, ignore.strand = TRUE)
  if (!length(ov)) return(list(totals = totals, sample_n = sample_n, sample_sum = sample_sum))
  pairs <- data.table::data.table(locus = S4Vectors::queryHits(ov),
    transcript = feature_ranges$transcript_index[S4Vectors::subjectHits(ov)],
    outside = positions[S4Vectors::queryHits(ov)] == end(feature_ranges)[S4Vectors::subjectHits(ov)])
  if (anyDuplicated(pairs[, .(locus, transcript)])) stop("Duplicate transcript-region-CpG memberships after feature reduction.")
  q <- pairs$locus; group <- pairs$transcript
  values <- cbind(1, as.integer(obs[q] > 0), obs[q], sums[q], rowSums(used_M)[q],
    rowSums(used_Cov)[q], as.integer(pairs$outside), as.integer(pairs$outside & obs[q] > 0))
  sums_by_tx <- rowsum(values, group, reorder = FALSE)
  rows <- as.integer(rownames(sums_by_tx)); totals[rows, ] <- sums_by_tx
  nn <- rowsum(good[q, , drop = FALSE] * 1, group, reorder = FALSE)
  ss <- rowsum(beta[q, , drop = FALSE], group, reorder = FALSE)
  sample_n[as.integer(rownames(nn)), ] <- nn
  sample_sum[as.integer(rownames(ss)), ] <- ss
  list(totals = totals, sample_n = sample_n, sample_sum = sample_sum)
}
finish_methylation <- function(result) {
  ans <- as.data.frame(result$totals)
  ans$mean_percent <- ifelse(ans$observations_ge4 > 0, 100 * ans$beta_sum / ans$observations_ge4, NA_real_)
  ans$contributing_specimens <- rowSums(result$sample_n > 0)
  individual <- result$sample_sum / result$sample_n
  ans$equal_specimen_mean_percent_diagnostic <- 100 * rowMeans(individual, na.rm = TRUE)
  ans$equal_specimen_mean_percent_diagnostic[!is.finite(ans$equal_specimen_mean_percent_diagnostic)] <- NA_real_
  ans$pooled_read_percent_diagnostic <- ifelse(ans$coverage_read_sum_ge4 > 0,
    100 * ans$methylated_read_sum_ge4 / ans$coverage_read_sum_ge4, NA_real_)
  for (s in seq_len(ncol(result$sample_n))) {
    ans[[paste0(colnames(result$sample_n)[s], "_observations_ge4")]] <- result$sample_n[, s]
    ans[[paste0(colnames(result$sample_n)[s], "_beta_sum")]] <- result$sample_sum[, s]
  }
  if (any(is.finite(ans$mean_percent) & (ans$mean_percent < 0 | ans$mean_percent > 100)))
    stop("S1 regional methylation outside 0 to 100 percent.")
  ans
}

canonical_sample <- function(label, path) {
  aliases <- c("MC09", "MC11", "MC14", "MC15", "MC18", "MC19", "MC24")
  prefixes <- c("44-mc9a_", "45-mc11a_", "46-mc14a_", "47-mc15a_", "48-mc18a_", "49-mc19a_", "50-mc24a_")
  li <- match(as.character(label), expected_samples)
  if (is.na(li)) li <- match(toupper(as.character(label)), aliases)
  if (is.na(li) && identical(toupper(as.character(label)), "MC9")) li <- 1L
  pi <- which(startsWith(basename(path), prefixes))
  if (length(pi) > 1L || (!is.na(li) && length(pi) && li != pi))
    stop("Contradictory specimen label/filename in legacy S1 source: ", path)
  if (!is.na(li)) expected_samples[li] else if (length(pi)) expected_samples[pi] else NA_character_
}
discover_legacy_sources <- function(project) {
  meta <- find_input(project, file.path("metadata", "wgbs_cov_files.tsv"), required = FALSE)
  if (!is.null(meta)) {
    tab <- read_tsv(meta)
    if (!all(c("sample", "path") %in% names(tab))) stop("S1 metadata TSV must contain sample and path.")
    tab$path <- vapply(as.character(tab$path), function(p) {
      p <- path.expand(p)
      if (!startsWith(p, "/")) p <- file.path(project, p)
      p
    }, "")
    tab$sample <- vapply(seq_len(nrow(tab)), function(i) canonical_sample(tab$sample[i], tab$path[i]), "")
    if (nrow(tab) != 7L || anyNA(tab$sample) || anyDuplicated(tab$sample) ||
        !setequal(tab$sample, expected_samples)) stop("Legacy S1 metadata does not resolve exactly the original seven specimens.")
    if (any(!file.exists(tab$path))) return(list(status = "not_run_missing_metadata_declared_files", table = tab, manifest = meta))
    tab$path <- normalizePath(tab$path, mustWork = TRUE)
    return(list(status = "available", table = tab[match(expected_samples, tab$sample), c("sample", "path")], manifest = meta))
  }
  dirs <- unique(c(file.path(project, "data", "wgbs"), file.path(project, "wgbs"),
    file.path(project, "1", "data", "wgbs"), file.path(dirname(project), "Mytilus-WGS", "snps-removed2")))
  paths <- unique(unlist(lapply(dirs[dir.exists(dirs)], function(d)
    list.files(d, pattern = "\\.cov_4x\\.tab\\.gz$", full.names = TRUE)), use.names = FALSE))
  paths <- unique(normalizePath(paths, mustWork = TRUE))
  ids <- vapply(paths, function(p) canonical_sample(NA_character_, p), "")
  tab <- data.frame(sample = ids, path = paths, stringsAsFactors = FALSE)
  chosen <- list()
  for (s in expected_samples) {
    candidates <- tab$path[!is.na(tab$sample) & tab$sample == s]
    if (!length(candidates)) return(list(status = "not_run_missing_legacy_files", table = tab, manifest = NULL))
    if (length(candidates) > 1L && length(unique(vapply(candidates, md5, ""))) > 1L)
      stop("Conflicting legacy S1 source copies for ", s, ". An explicit metadata table is required.")
    chosen[[s]] <- data.frame(sample = s, path = candidates[1L], stringsAsFactors = FALSE)
  }
  list(status = "available", table = do.call(rbind, chosen), manifest = NULL)
}
parse_coverage_lines <- function(lines) {
  d <- data.table::fread(text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE,
    colClasses = c("character", "numeric", "numeric", "character", "numeric", "numeric"),
    data.table = FALSE, showProgress = FALSE, quote = "", fill = FALSE)
  if (ncol(d) != 6L || nrow(d) != length(lines)) stop("Legacy S1 source is not a six-column coverage table.")
  names(d) <- c("sequence", "start0", "end0", "reported_percent", "M", "U")
  nums <- as.matrix(d[, c("start0", "end0", "M", "U")])
  if (any(!is.finite(nums)) || any(nums != floor(nums)) ||
      any(d$start0 < 0 | d$end0 - d$start0 != 2 | d$M < 0 | d$U < 0) ||
      anyNA(d$sequence) || any(!nzchar(d$sequence)))
    stop("Invalid counts or non-two-base, zero-based intervals in a legacy S1 source.")
  d$Cov <- d$M + d$U
  d
}
source_lookup <- function(d, raw_indices, raw_positions) {
  rows <- rep(NA_integer_, nrow(d))
  for (chrom in unique(d$sequence)) {
    ix <- which(d$sequence == chrom)
    pos <- raw_positions[[chrom]]; rr <- raw_indices[[chrom]]
    if (!length(pos)) next
    mi <- findInterval(d$start0[ix], pos)
    equal <- mi > 0L & pos[pmax(1L, mi)] == d$start0[ix]
    rows[ix[equal]] <- rr[mi[equal]]
  }
  rows
}
compare_one_source <- function(path, sample, raw_M, raw_Cov, raw_indices,
  raw_positions, corrected_keep, chunk_size = 100000L, progress = TRUE) {
  seen <- rep(FALSE, length(raw_M))
  metrics <- c(records = 0, below_four_records = 0, rows_matching_raw = 0,
    rows_absent_from_raw = 0, duplicate_raw_keys = 0, M_mismatch_rows = 0,
    Cov_mismatch_rows = 0, any_count_mismatch_rows = 0,
    matching_raw_rows_retained_corrected = 0, matching_raw_rows_excluded_corrected = 0)
  pct_tolerance <- 0.0050000001 # percentage points; accommodates two-decimal rounding
  pct_metrics <- c(reported_percent_finite_records = 0,
    reported_percent_nonfinite_or_nonnumeric_records = 0,
    reported_percent_outside_0_100_records = 0,
    reported_percent_min = Inf, reported_percent_max = -Inf,
    reported_percent_compared_records = 0, reported_percent_max_abs_difference = 0,
    reported_percent_difference_gt_1e_minus_6 = 0,
    reported_percent_difference_gt_tolerance = 0,
    reported_percent_tolerance_percentage_points = pct_tolerance)
  examples <- list(); example_n <- 0L
  con <- gzfile(path, open = "rt"); on.exit(close(con))
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    d <- parse_coverage_lines(lines)
    reported <- suppressWarnings(as.numeric(d$reported_percent))
    finite_pct <- is.finite(reported)
    pct_metrics["reported_percent_finite_records"] <- pct_metrics["reported_percent_finite_records"] + sum(finite_pct)
    pct_metrics["reported_percent_nonfinite_or_nonnumeric_records"] <- pct_metrics["reported_percent_nonfinite_or_nonnumeric_records"] + sum(!finite_pct)
    pct_metrics["reported_percent_outside_0_100_records"] <- pct_metrics["reported_percent_outside_0_100_records"] +
      sum(finite_pct & (reported < 0 | reported > 100))
    if (any(finite_pct)) {
      pct_metrics["reported_percent_min"] <- min(pct_metrics["reported_percent_min"], reported[finite_pct])
      pct_metrics["reported_percent_max"] <- max(pct_metrics["reported_percent_max"], reported[finite_pct])
    }
    compared <- finite_pct & d$Cov > 0
    delta <- abs(reported[compared] - 100 * d$M[compared] / d$Cov[compared])
    pct_metrics["reported_percent_compared_records"] <- pct_metrics["reported_percent_compared_records"] + length(delta)
    if (length(delta)) pct_metrics["reported_percent_max_abs_difference"] <- max(pct_metrics["reported_percent_max_abs_difference"], delta)
    pct_metrics["reported_percent_difference_gt_1e_minus_6"] <- pct_metrics["reported_percent_difference_gt_1e_minus_6"] + sum(delta > 1e-6)
    pct_metrics["reported_percent_difference_gt_tolerance"] <- pct_metrics["reported_percent_difference_gt_tolerance"] + sum(delta > pct_tolerance)
    ri <- source_lookup(d, raw_indices, raw_positions)
    has <- !is.na(ri); ii <- which(has); rr <- ri[has]
    dup <- seen[rr] | duplicated(rr)
    mm <- d$M[has] != raw_M[rr]; cm <- d$Cov[has] != raw_Cov[rr]
    metrics["records"] <- metrics["records"] + nrow(d)
    metrics["below_four_records"] <- metrics["below_four_records"] + sum(d$Cov < 4)
    metrics["rows_matching_raw"] <- metrics["rows_matching_raw"] + sum(has)
    metrics["rows_absent_from_raw"] <- metrics["rows_absent_from_raw"] + sum(!has)
    metrics["duplicate_raw_keys"] <- metrics["duplicate_raw_keys"] + sum(dup)
    metrics["M_mismatch_rows"] <- metrics["M_mismatch_rows"] + sum(mm)
    metrics["Cov_mismatch_rows"] <- metrics["Cov_mismatch_rows"] + sum(cm)
    metrics["any_count_mismatch_rows"] <- metrics["any_count_mismatch_rows"] + sum(mm | cm)
    metrics["matching_raw_rows_retained_corrected"] <- metrics["matching_raw_rows_retained_corrected"] + sum(corrected_keep[rr])
    metrics["matching_raw_rows_excluded_corrected"] <- metrics["matching_raw_rows_excluded_corrected"] + sum(!corrected_keep[rr])
    if (example_n < 50L) {
      bad <- unique(c(which(!has), ii[dup | mm | cm]))
      bad <- head(bad, 50L - example_n)
      if (length(bad)) {
        ex <- d[bad, c("sequence", "start0", "end0", "M", "Cov")]
        ex$sample <- sample; ex$raw_row <- ri[bad]
        ex$raw_M <- raw_M[ri[bad]]; ex$raw_Cov <- raw_Cov[ri[bad]]
        ex$retained_corrected <- corrected_keep[ri[bad]]
        examples[[length(examples) + 1L]] <- ex; example_n <- example_n + nrow(ex)
      }
    }
    seen[rr] <- TRUE
    if (progress && metrics["records"] %% 2000000 == 0)
      cat("Legacy S1 full source:", sample, metrics["records"], "records\n")
  }
  eligible <- raw_Cov >= 4
  metrics <- c(metrics, raw_CpGs_ge4 = sum(eligible), corrected_CpGs_ge4 = sum(eligible & corrected_keep),
    unique_raw_rows_seen = sum(seen), raw_ge4_absent_legacy = sum(eligible & !seen),
    corrected_ge4_absent_legacy = sum(eligible & corrected_keep & !seen),
    excluded_ge4_absent_legacy = sum(eligible & !corrected_keep & !seen))
  shared_ok <- metrics["records"] > 0 && all(metrics[c("rows_absent_from_raw", "duplicate_raw_keys", "any_count_mismatch_rows", "below_four_records")] == 0)
  equivalent <- shared_ok && metrics["corrected_ge4_absent_legacy"] == 0 &&
    metrics["matching_raw_rows_excluded_corrected"] == 0
  if (pct_metrics["reported_percent_finite_records"] == 0)
    pct_metrics[c("reported_percent_min", "reported_percent_max")] <- NA_real_
  if (pct_metrics["reported_percent_compared_records"] == 0)
    pct_metrics["reported_percent_max_abs_difference"] <- NA_real_
  row <- data.frame(sample = sample, path = path, as.list(c(metrics, pct_metrics)),
    all_shared_counts_verified = shared_ok, source_equivalence_to_corrected_4x_certified = equivalent,
    stringsAsFactors = FALSE, check.names = FALSE)
  list(summary = row, examples = as.data.frame(data.table::rbindlist(examples, fill = TRUE)))
}
compare_legacy_sources <- function(sources, provenance, corrected_positions, corrected_n, progress = TRUE) {
  if (sources$status != "available") return(list(status = sources$status,
    summary = data.frame(), examples = data.frame(), shared_counts_verified = FALSE,
    source_equivalence_certified = FALSE))
  path <- provenance$source_object
  if (!identical(md5(path), provenance$source_object_MD5)) stop("Raw7 fingerprint differs from the corrected object's provenance.")
  if (progress) cat("Loading provenance-linked raw7 for full legacy-S1 count comparison.\n")
  env <- new.env(parent = baseenv()); loaded <- load(path, envir = env)
  names_bs <- loaded[vapply(loaded, function(n) methods::is(get(n, envir = env), "BSseq"), logical(1))]
  if (!identical(names_bs, "BSseq_obj")) stop("Expected sole original BSseq_obj in raw7 file.")
  raw <- env$BSseq_obj; rm(env)
  if (!identical(colnames(raw), expected_samples)) stop("Raw7 specimen order is not the declared original order.")
  rr <- SummarizedExperiment::rowRanges(raw)
  if (any(width(rr) != 1L)) stop("Raw object ranges are not one stored coordinate per locus.")
  chromosomes <- unique(as.character(S4Vectors::runValue(seqnames(rr))))
  raw_indices <- raw_positions <- setNames(vector("list", length(chromosomes)), chromosomes)
  corrected_keep <- rep(FALSE, nrow(raw))
  for (chrom in chromosomes) {
    idx <- which(seqnames(rr) == chrom); pos <- start(rr)[idx]
    ord <- order(pos); idx <- idx[ord]; pos <- pos[ord]
    if (anyDuplicated(pos)) stop("Raw object has duplicated coordinates.")
    raw_indices[[chrom]] <- idx; raw_positions[[chrom]] <- pos
    cp <- corrected_positions[[chrom]]
    if (length(cp)) {
      mi <- match(cp - 1L, pos)
      if (anyNA(mi)) stop("A corrected coordinate is absent from its raw source under the proven +1 conversion.")
      corrected_keep[idx[mi]] <- TRUE
    }
  }
  if (sum(corrected_keep) != corrected_n) stop("Corrected/raw complete coordinate membership does not reconcile.")
  output <- vector("list", 7L)
  for (j in seq_along(expected_samples)) {
    s <- expected_samples[j]
    if (progress) cat("Comparing complete legacy S1 source for", s, "\n")
    M <- as.numeric(bsseq::getCoverage(raw[, j, drop = FALSE], type = "M"))
    Cov <- as.numeric(bsseq::getCoverage(raw[, j, drop = FALSE], type = "Cov"))
    if (any(!is.finite(M)) || any(!is.finite(Cov)) || any(M < 0 | Cov < M) ||
        any(M != floor(M) | Cov != floor(Cov))) stop("Invalid original raw counts.")
    output[[j]] <- compare_one_source(sources$table$path[match(s, sources$table$sample)],
      s, M, Cov, raw_indices, raw_positions, corrected_keep, progress = progress)
    rm(M, Cov); invisible(gc())
  }
  tab <- as.data.frame(data.table::rbindlist(lapply(output, `[[`, "summary"), fill = TRUE))
  ex <- as.data.frame(data.table::rbindlist(lapply(output, `[[`, "examples"), fill = TRUE))
  list(status = "completed_full_files", summary = tab, examples = ex,
    shared_counts_verified = all(tab$all_shared_counts_verified),
    source_equivalence_certified = all(tab$source_equivalence_to_corrected_4x_certified))
}

phase_identity_native_preflight <- function() {
  td <- tempfile("peerj_s1_phase_preflight_"); dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  lines <- c("##gff-version 3",
    "toy\ttest\tgene\t101\t205\t.\t+\t.\tID=gp;Dbxref=GeneID:8001",
    "toy\ttest\tmRNA\t101\t205\t.\t+\t.\tID=txPhaseP;Parent=gp;Dbxref=GeneID:8001;transcript_id=XM_800001.1;partial=true;start_range=.,101",
    "toy\ttest\tCDS\t101\t105\t.\t+\t2\tID=cp;Parent=txPhaseP;Dbxref=GeneID:8001;protein_id=XP_800001.1;partial=true;start_range=.,101",
    "toy\ttest\tCDS\t201\t205\t.\t+\t0\tID=cp;Parent=txPhaseP;Dbxref=GeneID:8001;protein_id=XP_800001.1;partial=true",
    "toy\ttest\tgene\t301\t405\t.\t-\t.\tID=gm;Dbxref=GeneID:8002",
    "toy\ttest\tmRNA\t301\t405\t.\t-\t.\tID=txPhaseM;Parent=gm;Dbxref=GeneID:8002;transcript_id=XM_800002.1;partial=true;end_range=405,.",
    "toy\ttest\tCDS\t301\t305\t.\t-\t0\tID=cm;Parent=txPhaseM;Dbxref=GeneID:8002;protein_id=XP_800002.1;partial=true",
    "toy\ttest\tCDS\t401\t405\t.\t-\t2\tID=cm;Parent=txPhaseM;Dbxref=GeneID:8002;protein_id=XP_800002.1;partial=true;end_range=405,.")
  gf <- file.path(td, "phase.gff"); writeLines(lines, gf)
  built <- build_annotation(rtracklayer::import(gf), c(toy = 500L))
  ann <- built$annotation
  sequence_text <- paste(rep("A", 500L), collapse = "")
  substr(sequence_text, 101L, 105L) <- "CGAAC"
  substr(sequence_text, 201L, 205L) <- "GTCGA"
  substr(sequence_text, 301L, 305L) <- "TCGAC"
  substr(sequence_text, 401L, 405L) <- "GTTCG"
  fa <- file.path(td, "phase.fa")
  Biostrings::writeXStringSet(DNAStringSet(c(toy = sequence_text)), fa)
  Rsamtools::indexFa(fa)
  cf <- file.path(td, "phase_cds.fa")
  cds <- DNAStringSet(c("AACGTCGA", "AACGTCGA"))
  names(cds) <- c("phaseP [db_xref=GeneID:8001] [protein_id=XP_800001.1] [frame=3] [partial=5']",
    "phaseM [db_xref=GeneID:8002] [protein_id=XP_800002.1] [frame=3] [partial=5']")
  Biostrings::writeXStringSet(cds, cf)
  full <- "CGAACGTCGA"
  targets <- lapply(seq_len(nrow(ann)), function(i) {
    z <- built$segments[[i]]
    list(transcript_id = ann$transcript_id[i], gene_id = ann$gene_id[i], protein_id = ann$protein_id[i],
      sequence = ann$sequence[i], strand = ann$strand[i],
      CDS_signature = paste(ann$sequence[i], ann$strand[i], paste(z$start, z$end, sep = "-", collapse = ","), sep = ":"),
      annotated_CDS_length = 10L, full_CDS_sha256 = seqhash(full), first_CDS_phase = 2L,
      fasta_record_id = if (ann$strand[i] == "+") "phaseP" else "phaseM",
      fasta_length = 8L, fasta_sha256 = seqhash("AACGTCGA"))
  })
  names(targets) <- ann$transcript_id
  # Synthetic targets exist only in this preflight call. Production obtains its
  # rules solely through load_phase_approval(), pinned to four real records.
  rule <- list(targets = targets)
  results <- sequence_features(ann, built$segments, fa, paste0(fa, ".fai"), cf,
    progress = FALSE, phase_rule = rule)
  a <- results$annotation
  stable_fields <- c("gene_id", "transcript_id", "strand", "CDS_length", "representative",
    "longest_CDS_candidate", "annotated_TSS", "promoter_start", "promoter_end", "promoter_exclusion")
  stopifnot(identical(a[, stable_fields], ann[, stable_fields]),
    all(a$CDS_reference_status == "exact_annotated_5prime_phase_omission"),
    all(a$CDS_reference_omitted_bp == 2L), all(a$CDS_phase_chain_consistent),
    all(results$CDS$length == 10L), all(results$CDS$N_CG == 3L),
    all(results$CDS$sequence_sha256 == seqhash(full)),
    composition("AACGTCGA")$N_CG == 2L,
    all(results$CDS$CpG_oe == composition(full)$CpG_oe),
    composition(full)$CpG_oe != composition("AACGTCGA")$CpG_oe,
    all(a$CDS_noncontiguous_junction_CG == 1L))
  ranges <- make_feature_ranges(a, built$segments, "CDS")
  stopifnot(length(ranges) == 4L, identical(sort(start(ranges)), c(101L, 201L, 301L, 401L)),
    all(width(ranges) == 5L), length(make_feature_ranges(a, built$segments, "Promoter")) == 0L)
  # CpGs in the initial partial codon remain in the full annotation. On minus
  # strand the canonical genomic C is 404, not the transcriptional first base.
  M <- matrix(0, 2L, 7L, dimnames = list(NULL, expected_samples)); Cov <- M
  M[, 1L] <- 2L; Cov[, 1L] <- 4L
  meth <- finish_methylation(aggregate_features(c(101L, 404L), M, Cov, ranges, nrow(a)))
  stopifnot(all(meth$observations_ge4 == 1L), all(meth$mean_percent == 50))
  ft <- feature_table(a, results$CDS, meth, "CDS")
  stopifnot(all(ft$included), all(ft$length == 10L))

  catalog <- results$fasta_catalog
  for (i in seq_len(nrow(a))) {
    ar <- a[i, , drop = FALSE]; z <- built$segments[[i]]
    ref <- catalog[catalog$protein_id == ar$protein_id, , drop = FALSE]
    target <- targets[[ar$transcript_id]]
    check <- function(seg = z, rr = ref, tt = target, seq = full, aa = ar)
      phase_identity_check(seq, aa, seg, rr, tt)$accepted
    stopifnot(check(), !check(tt = NULL), !check(rr = rbind(ref, ref)))
    changed <- ref; changed$FASTA_frame <- 2L
    stopifnot(!check(rr = changed))
    changed <- ref; changed$FASTA_frame_field_n <- 2L
    stopifnot(!check(rr = changed))
    changed <- ref; changed$FASTA_partial <- "3'"
    stopifnot(!check(rr = changed))
    changed <- ref; changed$gene_id <- "9999"
    stopifnot(!check(rr = changed))
    ord <- ordered_cds_phase_metadata(z, ar$strand)$order
    changed <- z
    if (ar$strand == "+") changed$start_range[ord[1L]] <- "" else changed$end_range[ord[1L]] <- ""
    stopifnot(!check(seg = changed)) # mRNA partial alone is insufficient
    changed <- z; changed$phase[ord[2L]] <- "1"
    stopifnot(!check(seg = changed))
    changed <- z; changed$phase[ord[1L]] <- "1"
    stopifnot(!check(seg = changed))
    changed <- ar; changed$representative <- FALSE
    stopifnot(!check(aa = changed))
    changed <- ar; changed$promoter_exclusion <- ""
    stopifnot(!check(aa = changed))
    stopifnot(!check(seq = "CGAACGTTCA"))
    # Even an otherwise approved shorter record cannot match by trimming the
    # trailing end or searching a close sequence instead of the leading phase.
    changed <- ref; changed$sequence_sha256 <- seqhash(substr(full, 1L, 8L))
    altered_target <- target; altered_target$fasta_sha256 <- changed$sequence_sha256
    stopifnot(!check(rr = changed, tt = altered_target))
  }
  cat("S1 phase preflight passed: plus/minus exact suffix identity, unchanged full CDS composition/ranges/selection, promoter exclusions, and rejection of unapproved or inconsistent alternatives.\n")
  invisible(TRUE)
}


native_preflight <- function() {
  lines <- c("##gff-version 3",
    "toy\ttest\tgene\t1100\t1400\t.\t+\t.\tID=g1;Dbxref=GeneID:1",
    "toy\ttest\tmRNA\t1100\t1400\t.\t+\t.\tID=txB;Parent=g1;Dbxref=GeneID:1;transcript_id=XM_000001.2",
    "toy\ttest\tmRNA\t1100\t1400\t.\t+\t.\tID=txA;Parent=g1;Dbxref=GeneID:1;transcript_id=XM_000001.1",
    "toy\ttest\tCDS\t1201\t1204\t.\t+\t0\tID=c1;Parent=txA,txB;Dbxref=GeneID:1;protein_id=XP_000001.1",
    "toy\ttest\tCDS\t1301\t1304\t.\t+\t2\tID=c1;Parent=txA,txB;Dbxref=GeneID:1;protein_id=XP_000001.1",
    "toy\ttest\tCDS\t1301\t1304\t.\t+\t2\tID=c1;Parent=txA,txB;Dbxref=GeneID:1;protein_id=XP_000001.1",
    "toy\ttest\tgene\t2500\t3000\t.\t-\t.\tID=g2;Dbxref=GeneID:2",
    "toy\ttest\tmRNA\t2550\t3000\t.\t-\t.\tID=txM;Parent=g2;Dbxref=GeneID:2;transcript_id=XM_000002.1",
    "toy\ttest\tCDS\t2601\t2604\t.\t-\t2\tID=c2;Parent=txM;Dbxref=GeneID:2;protein_id=XP_000002.1",
    "toy\ttest\tCDS\t2801\t2804\t.\t-\t0\tID=c2;Parent=txM;Dbxref=GeneID:2;protein_id=XP_000002.1",
    "toy\ttest\tgene\t1\t20\t.\t+\t.\tID=g3;Dbxref=GeneID:3",
    "toy\ttest\tmRNA\t1\t20\t.\t+\t.\tID=txP;Parent=g3;Dbxref=GeneID:3;start_range=.,1;partial=true",
    "toy\ttest\tCDS\t1\t4\t.\t+\t0\tID=c3;Parent=txP;Dbxref=GeneID:3;protein_id=XP_000003.1;partial=true")
  td <- tempfile("peerj_s1_native_preflight_"); dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  gf <- file.path(td, "toy.gff"); writeLines(lines, gf)
  gff <- rtracklayer::import(gf)
  ann <- build_annotation(gff, c(toy = 4000L))
  a <- ann$annotation
  stopifnot(nrow(a) == 4L, sum(a$representative) == 3L,
    a$representative[a$transcript_id == "txA"], !a$representative[a$transcript_id == "txB"],
    all(a$CDS_length[a$transcript_id %in% c("txA", "txB", "txM")] == 8L),
    a$promoter_start[a$transcript_id == "txA"] == 100L,
    a$promoter_end[a$transcript_id == "txA"] == 1099L,
    a$annotated_TSS[a$transcript_id == "txM"] == 3000L,
    a$promoter_start[a$transcript_id == "txM"] == 3001L,
    a$mRNA_5prime_incomplete[a$transcript_id == "txP"],
    nrow(ann$duplicate_rows) == 1L)
  # Exercise reference extraction and all-transcript CDS crosschecks on disk.
  genome_text <- paste(rep("ACGT", 1000L), collapse = "")
  substr(genome_text, 1201L, 1204L) <- "AACC"
  substr(genome_text, 1301L, 1304L) <- "GTTA"
  substr(genome_text, 2601L, 2604L) <- "AGTC"
  substr(genome_text, 2801L, 2804L) <- "TCCA"
  genome <- DNAStringSet(c(toy = genome_text))
  fa <- file.path(td, "toy.fa"); Biostrings::writeXStringSet(genome, fa)
  Rsamtools::indexFa(fa)
  cds <- DNAStringSet(c("AACCGTTA", "TGGAGACT", "ACGT"))
  names(cds) <- c("r1 [db_xref=GeneID:1] [protein_id=XP_000001.1]",
    "r2 [db_xref=GeneID:2] [protein_id=XP_000002.1]", "r3 [db_xref=GeneID:3] [protein_id=XP_000003.1]")
  cf <- file.path(td, "cds.fa"); Biostrings::writeXStringSet(cds, cf)
  seqs <- sequence_features(a, ann$segments, fa, paste0(fa, ".fai"), cf, progress = FALSE)
  stopifnot(all(seqs$annotation$CDS_reference_status == "exact_match"),
    isTRUE(all.equal(composition("ACGT")$CpG_oe, 16/3)),
    is.na(composition("AAAA")$CpG_oe))
  joined <- join_cds(DNAStringSet(c("AAC", "GTA")), "+", data.frame(start = c(1L, 10L), end = c(3L, 12L)))
  minus <- join_cds(DNAStringSet(c("AAC", "GTA")), "-", data.frame(start = c(1L, 10L), end = c(3L, 12L)))
  stopifnot(as.character(joined$sequence) == "AACGTA", joined$noncontiguous_junction_CG == 1L,
    as.character(minus$sequence) == "TACGTT")
  # Three unequal-read observations: (1 + 0 + .5)/3 = .5, equal sample means .625,
  # pooled reads 14/20 = .7. A fourth read-depth-three value must not enter S1.
  M <- matrix(0, 2L, 7L, dimnames = list(NULL, expected_samples)); Cov <- M
  M[1, 1] <- 12; Cov[1, 1] <- 12
  M[1, 2] <- 0; Cov[1, 2] <- 4
  M[2, 2] <- 2; Cov[2, 2] <- 4
  M[2, 3] <- 3; Cov[2, 3] <- 3
  gr <- GRanges("toy", IRanges(c(10L, 20L), c(12L, 20L)), strand = "*")
  gr$transcript_index <- c(1L, 1L)
  ag <- aggregate_features(c(12L, 20L), M, Cov, gr, 2L); fm <- finish_methylation(ag)
  stopifnot(fm$observations_ge4[1] == 3, fm$covered_CpGs[1] == 2,
    fm$mean_percent[1] == 50, fm$equal_specimen_mean_percent_diagnostic[1] == 62.5,
    fm$pooled_read_percent_diagnostic[1] == 70, fm$partner_G_outside_CpGs[1] == 2,
    fm$contributing_specimens[1] == 2, is.na(fm$mean_percent[2]))
  src <- file.path(td, "legacy.tsv.gz"); cc <- gzfile(src, "wt")
  writeLines(c("toy\t11\t13\t100\t12\t0", "toy\t19\t21\t0\t0\t4"), cc); close(cc)
  cmp <- compare_one_source(src, expected_samples[1L], c(12, 0, 2), c(12, 4, 4),
    list(toy = 1:3), list(toy = c(11L, 19L, 30L)), c(TRUE, FALSE, TRUE), chunk_size = 1L, progress = FALSE)
  stopifnot(cmp$summary$all_shared_counts_verified,
    !cmp$summary$source_equivalence_to_corrected_4x_certified,
    cmp$summary$corrected_ge4_absent_legacy == 1,
    cmp$summary$matching_raw_rows_excluded_corrected == 1,
    cmp$summary$reported_percent_finite_records == 2,
    cmp$summary$reported_percent_max_abs_difference == 0)
  precision_values <- c(1, 1 + 2^-52, pi, 1e-20)
  stopifnot(identical(as.numeric(numeric_export(data.frame(x = precision_values))$x), precision_values))
  # Use the production feature-table and export helpers, then recompute rho
  # from the actual gzipped text. No native pipe or optional gzip reader package.
  toy_M <- matrix(0, 4L, 7L, dimnames = list(NULL, expected_samples)); toy_Cov <- toy_M
  toy_M[, 1L] <- c(1, 2, 3, 0); toy_Cov[, 1L] <- 4
  toy_gr <- GRanges("toy", IRanges(1:4, width = 1L), strand = "*")
  toy_gr$transcript_index <- 1:4
  toy_methylation <- finish_methylation(aggregate_features(1:4, toy_M, toy_Cov, toy_gr, 4L))
  toy_comp <- seqs$CDS; toy_comp$CpG_oe <- c(.2, .4, .9, .1)
  toy_features <- feature_table(seqs$annotation, toy_comp, toy_methylation, "CDS")
  stopifnot(identical(toy_features$included, c(TRUE, TRUE, TRUE, FALSE)),
    toy_features$analysis_exclusion[4L] == "observed_mean_zero")
  toy_stats <- correlation_record(toy_features[toy_features$included, ], "fixture", "CDS")
  stopifnot(toy_stats$records == 3L, toy_stats$Spearman_rho == 1)
  toy_features$precision_probe <- precision_values
  export_path <- file.path(td, "feature_export.tsv.gz")
  write_numeric_table(toy_features, export_path)
  export_con <- gzfile(export_path, "rt")
  returned <- read.delim(export_con, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = "NA"); close(export_con)
  after_stats <- correlation_record(returned[returned$included, ], "fixture", "CDS")
  stopifnot(identical(returned$precision_probe, precision_values),
    isTRUE(all.equal(as.numeric(returned$mean_percent), toy_features$mean_percent)),
    isTRUE(all.equal(after_stats$Spearman_rho, toy_stats$Spearman_rho)))
  phase_identity_native_preflight()
  cat("S1 native preflight passed: GFF parents, transcript ties, both strands, joined CDS, phases, TSS promoters, partial ends, sequence crosscheck, CpG o/e, 4x pooled weighting, zero/absent values, boundaries and streamed source comparison.\n")
  invisible(TRUE)
}

numeric_export <- function(d) {
  d <- as.data.frame(d)
  for (name in names(d)) if (is.double(d[[name]])) {
    x <- d[[name]]
    d[[name]] <- formatC(x, digits = 17L, format = "g")
    d[[name]][is.na(x)] <- NA_character_
  }
  d
}
write_numeric_table <- function(d, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(numeric_export(d), con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
correlation_record <- function(d, analysis, region) {
  keep <- is.finite(d$CpG_oe) & is.finite(d$mean_percent) & d$mean_percent > 0
  z <- d[keep, , drop = FALSE]
  estimable <- nrow(z) >= 3L && length(unique(z$CpG_oe)) > 1L && length(unique(z$mean_percent)) > 1L
  data.frame(analysis = analysis, region = region, records = nrow(z),
    unique_genes = length(unique(z$gene_id)),
    Spearman_rho = if (estimable) cor(z$CpG_oe, log10(z$mean_percent + 1e-6), method = "spearman") else NA_real_,
    distinct_feature_signatures = length(unique(z$feature_signature)),
    status = if (estimable) "computed" else "not_estimable", stringsAsFactors = FALSE)
}
feature_table <- function(annotation, comp, methylation, region) {
  d <- cbind(annotation, comp, methylation)
  d$region <- region
  d$feature_signature <- if (region == "CDS") d$CDS_signature else d$promoter_signature
  d$analysis_exclusion <- vapply(seq_len(nrow(d)), function(i) {
    reasons <- character()
    if (!d$eligible[i]) reasons <- c(reasons, d$structural_exclusion[i])
    if (d$eligible[i] && !cds_reference_accepted(d$CDS_reference_status[i]))
      reasons <- c(reasons, paste0("CDS_reference_", d$CDS_reference_status[i]))
    if (region == "Promoter" && nzchar(d$promoter_exclusion[i])) reasons <- c(reasons, d$promoter_exclusion[i])
    if (!is.finite(d$CpG_oe[i])) reasons <- c(reasons, "CpG_oe_unavailable")
    if (d$observations_ge4[i] == 0) reasons <- c(reasons, "no_CpG_sample_observations_ge4") else
      if (is.finite(d$mean_percent[i]) && d$mean_percent[i] == 0) reasons <- c(reasons, "observed_mean_zero")
    empty_reason(reasons)
  }, "")
  d$included <- d$analysis_exclusion == ""
  d$log10_mean_percent_plus_1e_minus_6 <- ifelse(d$included, log10(d$mean_percent + 1e-6), NA_real_)
  d
}

main <- function(args) {
  load_packages()
  if (identical(args, "--preflight")) { native_preflight(); return(invisible(NULL)) }
  if (length(args) != 4L)
    stop("Usage: Rscript peerj_s1_rebuild.R PROJECT VERIFIED_FOLLOWUP_RUN NEW_OUTPUT_DIR REVIEWED_PHASE_RULES_JSON")
  project <- normalizePath(args[1L], mustWork = TRUE)
  followup <- normalizePath(args[2L], mustWork = TRUE)
  out <- path.expand(args[3L])
  if (file.exists(out)) stop("Output directory already exists; give a fresh directory: ", out)
  if (!dir.create(out, recursive = TRUE)) stop("Could not create output directory: ", out)
  out <- normalizePath(out, mustWork = TRUE)
  reports <- file.path(out, "reports"); dir.create(reports)
  data_dir <- file.path(out, "data"); dir.create(data_dir)
  log <- file(file.path(reports, "s1_rebuild.log"), "wt")
  context$log <- file.path(reports, "s1_rebuild.log")
  sink(log, split = TRUE); sink(log, type = "message")
  on.exit({ sink(type = "message"); sink(); close(log) }, add = TRUE)
  success <- FALSE
  writeLines("RUNNING", file.path(out, "STATUS.txt"))
  on.exit(if (!success) {
    writeLines("FAILED; see reports/s1_rebuild.log", file.path(out, "STATUS.txt"))
    writeLines("S1 reconstruction did not complete; see reports/s1_rebuild.log", file.path(out, "FAILED.txt"))
  }, add = TRUE)
  write_table <- function(d, filename) {
    write_numeric_table(d, file.path(reports, filename))
  }
  native_preflight()
  gate <- validate_followup(project, followup)
  new7 <- gate$object_row$file
  gff_path <- find_input(project, "GCF_021869535.1_genomic.gff")
  if (!identical(md5(gff_path), as.character(gate$gff_row$MD5)))
    stop("GFF differs from the successful prior regional run.")
  cds_path <- find_input(project, "cds_from_genomic.fna")
  fasta <- find_input(project, "mytilus_californianus_genome.fasta")
  fai <- find_input(project, "mytilus_californianus_genome.fasta.fai")
  phase_rule <- load_phase_approval(args[4L], c(gff = gff_path, cds_fasta = cds_path,
    genome = fasta, genome_fai = fai))
  cat("Reviewed phase-identity rule:", phase_rule$path, "SHA256", phase_rule$sha256, "\n")
  old_cds <- find_input(project, "cpg_methylation_filtered.tsv", required = FALSE)
  old_prom <- find_input(project, "promoter_cpg_methylation_filtered.tsv", required = FALSE)
  legacy_sources <- discover_legacy_sources(project)
  write_table(legacy_sources$table, "legacy_S1_source_paths.tsv")
  writeLines(legacy_sources$status, file.path(reports, "legacy_S1_source_discovery_status.txt"))
  cat("S1 source:", new7, "\nGFF:", gff_path, "\nCDS FASTA:", cds_path,
    "\nGenome:", fasta, "\nLegacy S1 source status:", legacy_sources$status, "\n")
  env <- new.env(parent = baseenv()); loaded <- load(new7, envir = env)
  if (!"BSseq_obj_masked7" %in% loaded || !methods::is(env$BSseq_obj_masked7, "BSseq"))
    stop("Corrected seven-specimen file lacks BSseq_obj_masked7.")
  obj <- env$BSseq_obj_masked7; rm(env)
  provenance <- S4Vectors::metadata(obj)$peerj_coordinate_and_mask_rebuild
  if (!identical(colnames(obj), expected_samples) || nrow(obj) != gate$object_row$loci ||
      is.null(provenance) || !isTRUE(provenance$legacy_coordinate_identity) ||
      !identical(provenance$coordinate_conversion, "one-based C = original stored position + 1") ||
      !identical(provenance$exclusion_rule, "Exclude if physical C or G overlaps supplied raw variant-site BED") ||
      !isTRUE(provenance$retained_loci == nrow(obj)) ||
      !same_path(provenance$raw_variant_site_mask, gate$mask$path) ||
      !identical(provenance$raw_variant_site_mask_MD5, md5(gate$mask$path)) ||
      !identical(as.character(unlist(provenance$original_samples)), expected_samples))
    stop("New7 dimensions, sample identities or coordinate/mask provenance are inconsistent.")
  if (!identical(md5(provenance$source_object), provenance$source_object_MD5))
    stop("The raw object named by new7 has changed since reconstruction.")
  capture.output(str(provenance), file = file.path(reports, "new7_provenance.txt"))
  source_paths <- c(gate$paths, phase_rule$path, new7, gff_path, cds_path, fasta, fai, old_cds, old_prom,
    provenance$source_object, legacy_sources$manifest,
    if (legacy_sources$status == "available") legacy_sources$table$path else character())
  manifest_before <- input_record(source_paths)
  write_table(manifest_before, "input_manifest.tsv")
  write_table(data.frame(package = required_packages,
    version = vapply(required_packages, function(p) as.character(utils::packageVersion(p)), "")), "package_versions.tsv")
  fi <- data.table::fread(fai, header = FALSE, data.table = FALSE, showProgress = FALSE)
  if (ncol(fi) < 5L || anyDuplicated(fi[[1L]]) || any(fi[[2L]] <= 0)) stop("Invalid reference index.")
  ref_lengths <- setNames(as.numeric(fi[[2L]]), as.character(fi[[1L]]))
  gr <- SummarizedExperiment::rowRanges(obj)
  if (any(width(gr) != 1L) || any(start(gr) < 1L)) stop("New7 does not use one-base, one-based C positions.")
  chromosome_names <- unique(as.character(S4Vectors::runValue(seqnames(gr))))
  if (any(!chromosome_names %in% names(ref_lengths))) stop("Corrected object contains an unrecognized reference sequence.")
  corrected_positions <- setNames(vector("list", length(chromosome_names)), chromosome_names)
  for (chrom in chromosome_names) {
    pp <- start(gr)[which(seqnames(gr) == chrom)]
    if (anyDuplicated(pp) || any(pp + 1L > ref_lengths[[chrom]])) stop("Corrected CpG duplicates or reference-bound violations.")
    corrected_positions[[chrom]] <- sort(pp)
  }
  corrected_n <- nrow(obj)
  cat("Building structured annotation and annotation-only representatives.\n")
  gff <- rtracklayer::import(gff_path)
  structured <- build_annotation(gff, ref_lengths); rm(gff); invisible(gc())
  annotation <- structured$annotation
  write_table(structured$orphan_CDS, "CDS_without_mRNA_parent.tsv")
  write_table(structured$duplicate_rows, "exact_duplicate_GFF_rows.tsv")
  write_table(annotation, "transcript_annotation_before_sequence_validation.tsv.gz")
  sequences <- sequence_features(annotation, structured$segments, fasta, fai, cds_path, phase_rule = phase_rule)
  annotation <- sequences$annotation
  write_table(annotation, "transcript_annotation_and_selection.tsv.gz")
  write_table(annotation[annotation$eligible & annotation$longest_CDS_candidate & annotation$longest_CDS_tie_n > 1L,
    c("gene_id", "transcript_id", "transcript_accession", "CDS_length", "tie_key", "longest_CDS_tie_n", "representative")],
    "representative_longest_CDS_ties.tsv.gz")
  write_table(sequences$fasta_catalog, "CDS_FASTA_identity_catalog.tsv.gz")
  write_table(annotation[annotation$eligible & !cds_reference_accepted(annotation$CDS_reference_status), ],
    "CDS_sequence_crosscheck_failures.tsv.gz")
  mode_columns <- c("gene_id", "transcript_id", "protein_id", "representative", "eligible", "CDS_length",
    "CDS_reference_status", "CDS_reference_validation_mode", "CDS_reference_validation_reason",
    "CDS_reference_omitted_bp", "CDS_reference_comparison_length", "CDS_full_sequence_sha256",
    "CDS_reference_comparison_sha256", "CDS_reference_records", "CDS_first_segment_phase",
    "CDS_first_segment_5prime_partial", "CDS_phase_chain_consistent", "CDS_signature", "promoter_exclusion")
  write_table(annotation[, mode_columns], "CDS_reference_validation_modes.tsv.gz")
  phase_rows <- annotation$eligible & annotation$CDS_reference_status == "exact_annotated_5prime_phase_omission"
  write_table(annotation[phase_rows, ], "CDS_reviewed_phase_identity_matches.tsv.gz")
  if (any(annotation$eligible & !cds_reference_accepted(annotation$CDS_reference_status)))
    stop("An eligible CDS has an unexplained reference-sequence disagreement. See sequence crosscheck report; no alternate transcript was substituted.")
  if (sum(phase_rows) != length(reviewed_phase_targets) ||
      !setequal(annotation$transcript_id[phase_rows], names(reviewed_phase_targets)))
    stop("The phase-only reference matches are not exactly the four reviewed transcripts.")
  cds_ranges <- make_feature_ranges(annotation, structured$segments, "CDS")
  prom_ranges <- make_feature_ranges(annotation, structured$segments, "Promoter")
  saveRDS(list(annotation = annotation, CDS_ranges = cds_ranges, promoter_ranges = prom_ranges,
    CDS_segments = structured$segments), file.path(data_dir, "S1_reconstructed_feature_ranges.rds"))
  n <- nrow(annotation)
  blank_M <- matrix(numeric(), 0L, 7L, dimnames = list(NULL, expected_samples))
  results <- list(CDS = aggregate_features(integer(), blank_M, blank_M, cds_ranges, n),
    Promoter = aggregate_features(integer(), blank_M, blank_M, prom_ranges, n))
  reference <- Rsamtools::FaFile(fasta, index = fai); open(reference)
  on.exit(try(close(reference), silent = TRUE), add = TRUE)
  reference_checks <- list(); sequence_counts <- list()
  feature_chroms <- unique(c(as.character(seqnames(cds_ranges)), as.character(seqnames(prom_ranges))))
  for (k in seq_along(feature_chroms)) {
    chrom <- feature_chroms[k]
    ix <- which(seqnames(gr) == chrom)
    cg <- cds_ranges[seqnames(cds_ranges) == chrom]; pg <- prom_ranges[seqnames(prom_ranges) == chrom]
    cat("S1 methylation", k, "/", length(feature_chroms), chrom, length(ix), "CpGs\n")
    sequence_counts[[k]] <- data.frame(sequence = chrom, corrected_loci = length(ix),
      CDS_intervals = length(cg), promoter_intervals = length(pg))
    if (!length(ix)) next
    sub <- obj[ix, , drop = FALSE]
    pos <- start(gr)[ix]
    M <- as.matrix(bsseq::getCoverage(sub, type = "M"))
    Cov <- as.matrix(bsseq::getCoverage(sub, type = "Cov"))
    colnames(M) <- colnames(Cov) <- expected_samples
    chosen <- unique(as.integer(round(seq(1, length(pos), length.out = min(200L, length(pos))))))
    check_gr <- GRanges(chrom, IRanges(pos[chosen], width = 2L), strand = "*")
    windows <- Rsamtools::scanFa(reference, param = check_gr)
    all_CG <- all(as.character(windows) == "CG")
    reference_checks[[length(reference_checks) + 1L]] <- data.frame(sequence = chrom,
      CpGs_checked = length(chosen), reference_CG = sum(as.character(windows) == "CG"))
    if (!all_CG) stop("Corrected positions do not match reference CG in a per-sequence S1 validation sample.")
    for (region in c("CDS", "Promoter")) {
      z <- aggregate_features(pos, M, Cov, if (region == "CDS") cg else pg, n)
      for (part in c("totals", "sample_n", "sample_sum")) results[[region]][[part]] <- results[[region]][[part]] + z[[part]]
    }
    rm(sub, M, Cov); if (k %% 5L == 0L) invisible(gc())
  }
  close(reference)
  write_table(data.table::rbindlist(reference_checks), "S1_corrected_CpG_reference_sample.tsv")
  write_table(data.table::rbindlist(sequence_counts), "S1_counts_by_sequence.tsv")
  cds <- feature_table(annotation, sequences$CDS, finish_methylation(results$CDS), "CDS")
  promoter <- feature_table(annotation, sequences$Promoter, finish_methylation(results$Promoter), "Promoter")
  rm(obj, gr, results, structured, sequences); invisible(gc())
  statistics <- list(); exclusions <- list(); membership <- list()
  for (region in c("CDS", "Promoter")) {
    d <- if (region == "CDS") cds else promoter
    primary <- d[d$representative, , drop = FALSE]
    sensitivity <- d[d$eligible, , drop = FALSE]
    write_table(primary, paste0("S1_primary_", region, "_all_selected_features.tsv.gz"))
    write_table(sensitivity, paste0("S1_all_transcripts_", region, "_all_eligible_features.tsv.gz"))
    write_table(primary[primary$included, ], paste0("S1_primary_", region, "_plot_data.tsv.gz"))
    write_table(sensitivity[sensitivity$included, ], paste0("S1_all_transcripts_", region, "_plot_data.tsv.gz"))
    statistics[[paste0(region, "_primary")]] <- correlation_record(primary[primary$included, ], "primary_one_transcript_per_gene", region)
    statistics[[paste0(region, "_sensitivity")]] <- correlation_record(sensitivity[sensitivity$included, ], "all_transcripts_sensitivity", region)
    counts <- data.table::as.data.table(d)[, .(records = .N, genes = data.table::uniqueN(gene_id)),
      by = .(representative, eligible, included, analysis_exclusion)]
    counts$region <- region; exclusions[[region]] <- counts
    membership[[region]] <- primary[, c("gene_id", "transcript_id", "included", "analysis_exclusion")]
  }
  write_table(data.table::rbindlist(exclusions), "S1_exclusion_stage_counts.tsv")
  prim_membership <- merge(membership$CDS, membership$Promoter, by = c("gene_id", "transcript_id"),
    all = TRUE, suffixes = c("_CDS", "_Promoter"))
  write_table(prim_membership, "S1_primary_CDS_promoter_membership.tsv.gz")
  historical_tables <- list(CDS = old_cds, Promoter = old_prom)
  for (region in names(historical_tables)) {
    path <- historical_tables[[region]]
    if (is.null(path)) next
    old <- read_tsv(path); idfield <- if (region == "CDS") "gene_id" else "promoter_id"
    if (!all(c(idfield, "cpg_oe", "avg_methylation") %in% names(old))) stop("Historical S1 table lacks its expected fields.")
    old_gene <- as.character(old[[idfield]])
    old_stat <- data.frame(gene_id = old_gene, CpG_oe = old$cpg_oe, mean_percent = old$avg_methylation,
      feature_signature = if (region == "CDS" && "cds_id" %in% names(old)) old$cds_id else old_gene)
    statistics[[paste0(region, "_historical")]] <- correlation_record(old_stat, "historical_saved_table", region)
    current <- if (region == "CDS") cds else promoter
    selected <- current[current$representative, ]
    universe <- sort(unique(c(old_gene, selected$gene_id)), method = "radix")
    mi <- match(universe, selected$gene_id)
    compare <- data.frame(gene_id = universe, old_table_records = as.integer(table(factor(old_gene, levels = universe))),
      new_representative_available = !is.na(mi),
      new_primary_included = ifelse(is.na(mi), FALSE, selected$included[mi]),
      new_transcript_id = selected$transcript_id[mi], new_strand = selected$strand[mi],
      new_CDS_joined = selected$CDS_joined[mi], partial_annotation = selected$partial_annotation[mi],
      new_mRNA_TSS = selected$annotated_TSS[mi], new_CDS_5prime_position = selected$CDS_5prime_position[mi],
      new_exclusion = selected$analysis_exclusion[mi], stringsAsFactors = FALSE)
    write_table(compare, paste0("S1_old_new_", region, "_gene_membership.tsv.gz"))
  }
  stats <- as.data.frame(data.table::rbindlist(statistics, fill = TRUE))
  write_table(stats, "S1_Spearman_correlations_unrounded.tsv")
  source_comparison <- compare_legacy_sources(legacy_sources, provenance, corrected_positions, corrected_n)
  write_table(source_comparison$summary, "legacy_S1_full_source_count_comparison.tsv")
  write_table(source_comparison$examples, "legacy_S1_full_source_disagreement_examples.tsv")
  jsonlite::write_json(list(status = source_comparison$status,
    all_shared_counts_verified = source_comparison$shared_counts_verified,
    source_equivalence_to_corrected_4x_certified = source_comparison$source_equivalence_certified,
    comparison = "Full legacy source files versus provenance-linked raw7 M/Cov at stored zero-based starts; corrected membership derived from complete new7 coordinate subset",
    interpretation = "Equal shared counts do not establish equal historical filtering or retained populations. Differences in membership are reported without attributing them solely to coordinate repair."),
    file.path(reports, "legacy_S1_full_source_comparison_status.json"), auto_unbox = TRUE, pretty = TRUE, na = "null")
  manifest_after <- input_record(source_paths)
  write_table(manifest_after, "input_manifest_after.tsv")
  if (!identical(manifest_before, manifest_after)) stop("A source input changed during S1 reconstruction.")
  if (source_comparison$status == "completed_full_files" && !source_comparison$shared_counts_verified)
    stop("Full legacy-S1 comparison found unverified/duplicated keys, below-threshold records or count disagreements. Numerical outputs are provisional; inspect source comparison before interpretation.")
  summary <- list(status = "completed", completed_UTC = now(), project = project,
    verified_followup_run = followup, new7 = new7, corrected_loci = corrected_n,
    original_samples = expected_samples, minimum_coverage = 4L,
    weighting = "Equal CpG-by-specimen observations across seven specimens; observed zero ratios included before regional-positive filter",
    primary = "One longest annotated CDS transcript per gene; annotation-only selection; accession/GFF ID lexical tie-break; its own mRNA 5prime 1kb promoter",
    sensitivity = "All structurally eligible, CDS-sequence-validated transcripts; transcript dependence is not ignored for inferential claims",
    coordinate_rule = "One-based canonical C point for regional assignment; previously verified physical C-or-G variant masking",
    numerical_export = "Double columns serialized to 17 significant digits",
    annotated_mRNAs = nrow(annotation), eligible_transcripts = sum(annotation$eligible),
    representative_genes = sum(annotation$representative),
    eligible_CDS_exact_sequence_matches = sum(annotation$eligible & annotation$CDS_reference_status == "exact_match"),
    eligible_CDS_reviewed_phase_identity_matches = sum(annotation$eligible & annotation$CDS_reference_status == "exact_annotated_5prime_phase_omission"),
    eligible_CDS_reference_validated = sum(annotation$eligible & cds_reference_accepted(annotation$CDS_reference_status)),
    nonrepresentative_CDS_sequence_failures = sum(annotation$eligible & !annotation$representative & !cds_reference_accepted(annotation$CDS_reference_status)),
    reviewed_phase_rule = list(path = phase_rule$path, sha256 = phase_rule$sha256,
      diagnostic_summary_sha256 = phase_rule$diagnostic_summary_sha256,
      transcripts = names(phase_rule$targets),
      policy = "Initial annotated phase omitted only from a temporary FASTA identity comparison; full annotated CDS composition, length, ranges and representative selection retained"),
    primary_CDS_records = sum(cds$representative & cds$included),
    primary_promoter_records = sum(promoter$representative & promoter$included),
    sensitivity_CDS_records = sum(cds$eligible & cds$included),
    sensitivity_promoter_records = sum(promoter$eligible & promoter$included),
    legacy_source_comparison_status = source_comparison$status,
    legacy_shared_counts_verified = source_comparison$shared_counts_verified,
    legacy_source_equivalence_certified = source_comparison$source_equivalence_certified,
    scientific_output_review_required = TRUE,
    source_comparison_incomplete = source_comparison$status != "completed_full_files")
  jsonlite::write_json(summary, file.path(reports, "summary.json"), auto_unbox = TRUE, pretty = TRUE, na = "null", digits = 17)
  writeLines(c(
    "S1 computation completed. Final numerical/figure/text replacement still requires review.",
    "Primary unit: one longest annotated CDS transcript per gene, chosen before methylation/coverage/composition.",
    "Length sums annotated CDS bases without phase trimming. Equal lengths use transcript accession including version, then GFF ID.",
    "A failed selected transcript is not replaced by a shorter, better covered or differently tied transcript.",
    "Promoter: 1 kb upstream of that transcript's annotated mRNA 5prime boundary, excluding the boundary base; reference-edge clipping is reported.",
    "Known incomplete mRNA 5prime boundaries are excluded from promoter statistics; CDS partial annotations otherwise remain eligible.",
    "CDS includes both strands and all nonoverlapping CDS segments, excludes introns, and is checked against identifier-linked CDS FASTA sequence.",
    "Exactly four reviewed 5prime-partial CDS records may match the FASTA after omission of their annotated initial phase from a temporary identity-comparison string only. Their full sequence, CDS length, composition and genomic intervals are retained for analysis.",
    "Phase-only matches require the reviewed input MD5s, exact transcript/protein/GeneID and sequence fingerprints, first-CDS partial markup, consistent segment phases, matching FASTA frame/partial fields and exact suffix identity. No internal segment phase is stripped. Every unexplained eligible mismatch is fatal.",
    "Full exact matches and reviewed phase-only identity matches are reported separately in CDS_reference_validation_modes.tsv.gz; promoter exclusions for incomplete mRNA 5prime boundaries remain unchanged.",
    "CpG o/e retains the original spliced-sequence formula N_CG*L^2/(N_C*N_G*(L-1)); junction CG and ambiguity counts are reported.",
    "Regional assignment uses the canonical genomic C point. Partner-G boundary cases are counted, separately from prior two-base SNP masking.",
    "Coverage >=4 is applied separately to each CpG/specimen. Methylation is 100 times the unweighted mean of eligible M/Cov observations pooled across all seven specimens.",
    "Observed zero ratios enter means. Only regional means >0 and finite CpG o/e enter the S1 correlations/log plots.",
    "CDS and promoter panels have separate final coverage/positive-mean filters over the same predetermined transcript map.",
    "The S1 vertical axis is log10(mean methylation PERCENT + 1e-6), not log10 methylation proportion.",
    "All-transcript sensitivity reports records and unique genes; repeated isoforms are dependent and no naive transcript-level significance claim is supplied.",
    "Machine-readable doubles use 17 significant digits. Plot files and all-feature tables are under reports/ for independent local recomputation.",
    "Legacy reported-percentage diagnostics allow two-decimal rounding (0.0050000001 percentage points); they do not alter count-derived S1 values. The uploaded notebook03 also recalculates meth_percent from M/(M+U) before averaging.",
    paste0("Legacy S1 source comparison: ", source_comparison$status, ". Shared-count agreement does not establish identical filtering."),
    "The old/new change combines feature-selection, promoter/coordinate and common-source/mask corrections; do not attribute it solely to a one-base shift.",
    "No original file was overwritten, no new VCF scan was performed, and no final publication figure was rendered by this module."
  ), file.path(reports, "S1_Methods_legend_and_interpretation_notes.txt"))
  capture.output(sessionInfo(), file = file.path(reports, "sessionInfo.txt"))
  writeLines("COMPLETED; reconstructed S1 statistics and provenance require review", file.path(out, "STATUS.txt"))
  writeLines("S1 computation completed; inspect reports/summary.json and numerical reports before publication", file.path(out, "COMPLETED.txt"))
  cat("S1 reconstruction completed:", out, "\n")
  success <- TRUE
  invisible(out)
}

if (sys.nframe() == 0L) {
  tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) {
    if (!is.null(context$log) && file.exists(context$log))
      cat("ERROR: ", conditionMessage(e), "\n", file = context$log, append = TRUE, sep = "")
    message("ERROR: ", conditionMessage(e)); quit(status = 1L)
  })
}
