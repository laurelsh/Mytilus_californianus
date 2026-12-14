# Rebuild new BSseq inputs from existing counts and an explicitly supplied
# raw variant-site BED. Original inputs and results are never overwritten.
# Usage: Rscript peerj_rebuild_bsseq.R PROJECT NEW_OUTPUT_DIR RAW_MASK_BED_GZ [FASTA]
# Caller must first verify that the variant-mask builder completed successfully.
# The raw mask must contain physical, unpadded one-base variant sites.

peerj_rebuild_bsseq <- function(project_root, output_dir, raw_mask_bed,
                              reference_fasta = '', chunk_size = 100000L) {
  root <- normalizePath(path.expand(project_root), mustWork = TRUE)
  raw_mask_path <- normalizePath(path.expand(raw_mask_bed), mustWork = TRUE)
  out_arg <- path.expand(output_dir)
  if (file.exists(out_arg) || dir.exists(out_arg))
    stop('Output path already exists. Supply a NEW directory; nothing was changed.')
  out_parent <- normalizePath(dirname(out_arg), mustWork = TRUE)
  out <- file.path(out_parent, basename(out_arg))
  if (!dir.create(out)) stop('Cannot create new analysis output directory.')
  log_con <- file(file.path(out, 'rebuild_report.txt'), 'wt')
  original_sinks <- sink.number()
  sink(log_con, split = TRUE)
  on.exit({ while (sink.number() > original_sinks) sink(); close(log_con) }, add = TRUE)

  work <- function() {
    cat('Corrected BSseq input reconstruction\n', R.version.string, '\n')
    cat('Project:', root, '\nNew output directory:', out, '\n')
    cat('Raw physical variant-site mask:', raw_mask_path, '\n')
    cat('Policy: CpG is excluded if its physical C or G overlaps the supplied raw-site mask.\n')
    cat('Counts and coverage policy are preserved. No new four-read cutoff is imposed.\n')
    chunk_size <- as.integer(chunk_size)
    if (length(chunk_size) != 1L || is.na(chunk_size) || chunk_size < 1L)
      stop('chunk_size must be a positive integer.')
    needed <- c('bsseq','GenomicRanges','IRanges','S4Vectors','GenomeInfoDb',
                'SummarizedExperiment','Rsamtools','rtracklayer')
    missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop('Required packages missing: ', paste(missing, collapse = ', '))
    suppressPackageStartupMessages(library(bsseq))
    suppressPackageStartupMessages(library(GenomicRanges))
    write_tsv <- function(x, name) {
      target <- file.path(out, name)
      if (file.exists(target)) stop('Refusing to overwrite output: ', target)
      utils::write.table(x, target, sep='\t', quote=FALSE, row.names=FALSE, na='NA')
    }
    describe <- function(path) {
      fi <- file.info(path)
      data.frame(path=path, resolved_path=normalizePath(path), bytes=fi$size,
        modified_UTC=format(fi$mtime, tz='UTC', usetz=TRUE),
        stringsAsFactors=FALSE)
    }
    dirs <- c(root, file.path(root,'data'), file.path(root,'1'), file.path(root,'1','data'))
    raw_candidates <- file.path(dirs, 'bsseq_raw_all_samples.RData')
    raw_candidates <- raw_candidates[file.exists(raw_candidates)]
    if (!length(raw_candidates)) stop('The original seven-sample pre-mask object was not found.')
    source_path <- raw_candidates[1L]
    legacy_candidates <- file.path(c(file.path(root,'data'),root), 'bsseq_snp_masked.RData')
    legacy_candidates <- legacy_candidates[file.exists(legacy_candidates)]
    legacy_object_path <- if (length(legacy_candidates)) legacy_candidates[1L] else ''
    legacy_mask_path <- file.path(dirname(root),'Mytilus-WGS','snps','mask_all_snps_partner.bed.gz')
    if (!file.exists(legacy_mask_path)) legacy_mask_path <- ''
    if (nzchar(legacy_mask_path) && normalizePath(legacy_mask_path)==raw_mask_path)
      stop('The supplied raw mask is the old partner mask. Reconstruct the raw variant sites first.')
    write_tsv(do.call(rbind,lapply(raw_candidates,describe)), 'raw_object_candidates.tsv')

    # Use existing indexes only. Keep aliases so a data-directory FAI can be
    # used with its FASTA symlink without creating any index beside an input.
    fa_candidates <- c(file.path(root,'data','mytilus_californianus_genome.fasta'),
      file.path(root,'mytilus_californianus_genome.fasta'),
      file.path(dirname(root),'Mytilus','genome','mytilus_californianus_genome.fasta'),
      file.path(dirname(root),'Mytilus','prepped_genome','mytilus_californianus_genome.fasta'))
    if (nzchar(reference_fasta))
      fa_candidates <- c(normalizePath(path.expand(reference_fasta),mustWork=TRUE),fa_candidates)
    fa_candidates <- unique(fa_candidates[file.exists(fa_candidates)])
    if (!length(fa_candidates)) stop('No reference FASTA found.')
    fasta <- fa_candidates[1L]
    aliases <- fa_candidates[vapply(fa_candidates,normalizePath,character(1))==normalizePath(fasta)]
    indexes <- unique(c(paste0(aliases,'.fai'),paste0(normalizePath(fasta),'.fai')))
    indexes <- indexes[file.exists(indexes)]
    if (!length(indexes)) stop('No existing FASTA index for the selected reference.')
    fai <- indexes[1L]
    fa <- Rsamtools::FaFile(fasta,index=fai)
    fi <- Rsamtools::scanFaIndex(fa)
    ref_lengths <- setNames(width(fi),as.character(seqnames(fi)))
    input_paths <- unique(c(source_path,raw_mask_path,fasta,fai,
                           legacy_object_path[nzchar(legacy_object_path)],
                           legacy_mask_path[nzchar(legacy_mask_path)]))
    before <- file.info(input_paths)[,c('size','mtime'),drop=FALSE]
    write_tsv(do.call(rbind,lapply(input_paths,describe)), 'source_files.tsv')
    cat('Computing source object and new-mask MD5 fingerprints.\n')
    source_md5 <- tools::md5sum(c(source_path,raw_mask_path))
    write_tsv(data.frame(path=names(source_md5),MD5=unname(source_md5)), 'source_fingerprints.tsv')

    cat('Loading seven-sample raw counts:',source_path,'\n')
    raw_env <- new.env(parent=baseenv())
    loaded <- load(source_path,envir=raw_env)
    bs_names <- loaded[vapply(loaded,function(n)
      methods::is(get(n,envir=raw_env,inherits=FALSE),'BSseq'),logical(1))]
    if (length(bs_names)!=1L || bs_names[1L]!='BSseq_obj')
      stop('Expected the original BSseq_obj as the sole BSseq object in raw RData.')
    raw <- get('BSseq_obj',envir=raw_env,inherits=FALSE)
    rm(raw_env)
    expected <- c('M44-9-1yr','M45-11-5yr','M46-14-4yr','M47-15-6yr',
                  'M48-18-8yr','M49-19-8yr','M50-24-1yr')
    samples <- colnames(raw)
    if (length(samples)!=7L || anyDuplicated(samples) || !setequal(samples,expected))
      stop('Raw object sample identities do not match the expected seven specimens.')
    six_samples <- samples[samples!='M45-11-5yr']
    six_columns <- match(six_samples,samples)
    rr <- SummarizedExperiment::rowRanges(raw)
    if (!length(rr) || any(width(rr)!=1L)) stop('Expected single-position raw loci.')
    p <- start(rr); ch <- seqnames(rr); source_seqlevels <- GenomeInfoDb::seqlevels(rr)
    n <- length(p)
    represented <- unique(as.character(S4Vectors::runValue(ch)))
    if (any(!represented %in% names(ref_lengths))) stop('A source sequence is absent from the reference index.')
    cat('Raw loci:',n,'| represented sequences:',length(represented),'\n')
    cat('Original sample order:',paste(samples,collapse=', '),'\n')
    cat('Recorded preparation removes MC11 by column subsetting only; no loci are dropped or reordered at that step.\n')
    cat('Legacy identity check therefore expects the saved survivor coordinates in original source-row order.\n')
    write_tsv(data.frame(original_column=seq_along(samples),sample=samples,
      retained_in_six_sample_object=samples!='M45-11-5yr'), 'sample_identities.tsv')

    # Verify the proposed +1 conversion using the whole distribution and at
    # least the first locus of every represented sequence, without reading the
    # complete reference into memory.
    run_starts <- cumsum(c(1L,head(S4Vectors::runLength(ch),-1L)))
    first_each_sequence <- run_starts[!duplicated(as.character(S4Vectors::runValue(ch)))]
    si <- unique(c(as.integer(round(seq.int(1L,n,length.out=min(5000L,n)))),first_each_sequence))
    sc <- as.character(ch[si]); sp <- p[si]
    if (any(sp<0L) || any(sp+2L>unname(ref_lengths[sc])))
      stop('A sampled corrected CpG lies outside reference bounds.')
    corrected_context <- toupper(as.character(Rsamtools::scanFa(fa,
      param=GRanges(sc,IRanges(sp+1L,sp+2L)))))
    old_context <- rep(NA_character_,length(si)); old_ok <- sp>=1L
    if (any(old_ok)) old_context[old_ok] <- toupper(as.character(Rsamtools::scanFa(fa,
      param=GRanges(sc[old_ok],IRanges(sp[old_ok],sp[old_ok]+1L)))))
    write_tsv(data.frame(source_row=si,sequence=sc,original_position=sp,
      corrected_position=sp+1L,CG_at_original_position=old_context=='CG',
      CG_at_corrected_position=corrected_context=='CG'), 'coordinate_guard.tsv')
    if (anyNA(corrected_context) || !all(corrected_context=='CG'))
      stop('The sampled reference does not uniformly support C at source position +1.')
    cat('Coordinate guard passed:',length(si),'sampled loci on',length(unique(sc)),
      'sequences have CG at p+1.\n')
    # Bounds and coordinate uniqueness are checked for every source locus.
    # Only a sequence-sized integer vector is sorted when needed; the object
    # and its row order are never changed by this diagnostic.
    coordinate_checks <- vector('list',length(represented))
    for (q in seq_along(represented)) {
      sq <- represented[q]; ii <- which(ch==sq); pp <- p[ii]
      nondecreasing <- length(pp)<2L || all(diff(pp)>=0L)
      sorted_pp <- if (nondecreasing) pp else sort(pp,method='radix')
      duplicates <- if (length(sorted_pp)>1L) sum(diff(sorted_pp)==0L) else 0L
      outside <- sum(pp<0L | pp+2L>ref_lengths[[sq]])
      coordinate_checks[[q]] <- data.frame(sequence=sq,loci=length(pp),
        source_positions_nondecreasing=nondecreasing,
        duplicate_coordinate_rows=duplicates,
        corrected_CpG_out_of_bounds_rows=outside,stringsAsFactors=FALSE)
      rm(ii,pp,sorted_pp)
    }
    coordinate_table <- do.call(rbind,coordinate_checks)
    write_tsv(coordinate_table,'source_coordinate_uniqueness.tsv')
    cat('Duplicate source coordinate rows:',sum(coordinate_table$duplicate_coordinate_rows),'\n')
    cat('All per-sequence source positions nondecreasing:',
      all(coordinate_table$source_positions_nondecreasing),'\n')
    if (any(coordinate_table$duplicate_coordinate_rows>0L))
      stop('Duplicated canonical CpG coordinates are present in the source. No merging was attempted.')
    if (any(coordinate_table$corrected_CpG_out_of_bounds_rows>0L))
      stop('An original locus would have an out-of-bounds corrected CpG. See source_coordinate_uniqueness.tsv.')

    # Import raw one-base variant records, allowing duplicate sites; reduce
    # duplicates/adjacent intervals for efficient overlap queries. No padding,
    # coordinate projection, or sequence-name pruning is introduced here.
    cat('Reading caller-supplied raw variant-site BED.\n')
    variant_mask <- rtracklayer::import(raw_mask_path,format='BED')
    if (!length(variant_mask)) stop('The reconstructed raw variant mask is empty.')
    if (any(width(variant_mask)!=1L))
      stop('Raw mask must contain only unpadded one-base variant-site records.')
    input_variant_records <- length(variant_mask)
    S4Vectors::mcols(variant_mask) <- NULL
    variant_mask <- GenomicRanges::reduce(variant_mask,ignore.strand=TRUE)
    cat('Raw variant records:',input_variant_records,'| reduced intervals:',length(variant_mask),'\n')
    mask_seqs <- unique(as.character(S4Vectors::runValue(seqnames(variant_mask))))
    unknown_mask_seqs <- setdiff(mask_seqs,names(ref_lengths))
    if (length(unknown_mask_seqs))
      stop('Raw variant mask contains sequences absent from the reference: ',paste(unknown_mask_seqs,collapse=', '))
    for (sq in mask_seqs) {
      mi <- which(seqnames(variant_mask)==sq)
      if (any(start(variant_mask)[mi]<1L) || any(end(variant_mask)[mi]>ref_lengths[[sq]]))
        stop('Raw variant mask has out-of-reference coordinates on ',sq)
    }
    new_keep <- rep(TRUE,n)
    per_sequence <- vector('list',length(represented))
    for (q in seq_along(represented)) {
      sq <- represented[q]; ii <- which(ch==sq)
      sm <- variant_mask[seqnames(variant_mask)==sq]
      if (length(sm)) {
        sm <- GenomeInfoDb::keepSeqlevels(sm,sq,pruning.mode='coarse')
        sx <- GenomicRanges::GNCList(sm)
        for (lo in seq.int(1L,length(ii),by=chunk_size)) {
          jj <- ii[seq.int(lo,min(length(ii),lo+chunk_size-1L))]
          query <- GRanges(sq,IRanges(p[jj]+1L,p[jj]+2L))
          new_keep[jj] <- !IRanges::overlapsAny(query,sx,ignore.strand=TRUE)
        }
        rm(sx)
      }
      per_sequence[[q]] <- data.frame(sequence=sq,source_loci=length(ii),
        new_raw_mask_intervals=length(sm),corrected_CG_removed=sum(!new_keep[ii]),
        corrected_CG_kept=sum(new_keep[ii]),stringsAsFactors=FALSE)
      cat('New CpG mask:',sq,'kept',sum(new_keep[ii]),'of',length(ii),'\n')
      rm(sm,ii)
    }
    new_mask_intervals <- length(variant_mask)
    new_mask_bp <- sum(as.double(width(variant_mask)))
    rm(variant_mask)
    invisible(gc())

    # Legacy comparison is reconstructed from the actually applied old mask,
    # using old stored points and its original shared-sequence restriction.
    legacy_keep <- NULL; legacy_coordinate_identity <- NA
    if (nzchar(legacy_mask_path)) {
      cat('Reconstructing legacy inclusion from actual old mask.\n')
      old_mask <- rtracklayer::import(legacy_mask_path,format='BED')
      S4Vectors::mcols(old_mask) <- NULL
      shared <- intersect(source_seqlevels,GenomeInfoDb::seqlevels(old_mask))
      legacy_keep <- rep(FALSE,n)
      for (q in seq_along(represented)) {
        sq <- represented[q]; ii <- which(ch==sq)
        sm <- old_mask[seqnames(old_mask)==sq]
        if (sq %in% shared) {
          legacy_keep[ii] <- TRUE
          if (length(sm)) {
            sm <- GenomeInfoDb::keepSeqlevels(sm,sq,pruning.mode='coarse')
            sx <- GenomicRanges::GNCList(sm)
            for (lo in seq.int(1L,length(ii),by=chunk_size)) {
              jj <- ii[seq.int(lo,min(length(ii),lo+chunk_size-1L))]
              query <- GRanges(sq,IRanges(p[jj],width=1L))
              legacy_keep[jj] <- !IRanges::overlapsAny(query,sx,ignore.strand=TRUE)
            }
            rm(sx)
          }
        }
        per_sequence[[q]]$legacy_kept <- sum(legacy_keep[ii])
        per_sequence[[q]]$legacy_sequence_pruning_loss <- if (sq %in% shared) 0L else length(ii)
        per_sequence[[q]]$legacy_kept_now_removed <- sum(legacy_keep[ii] & !new_keep[ii])
        per_sequence[[q]]$legacy_removed_now_kept <- sum(!legacy_keep[ii] & new_keep[ii])
        rm(sm,ii)
      }
      rm(old_mask)
      invisible(gc())
      cat('Legacy reconstructed count:',sum(legacy_keep),'\n')
      # Load the saved six-sample object only after masks have been released.
      # Sequence run structure plus all positions verifies survivor identity,
      # rather than equating two sets merely because their counts match.
      if (nzchar(legacy_object_path)) {
        cat('Checking full legacy survivor coordinate identity against saved object.\n')
        le <- new.env(parent=baseenv()); ln <- load(legacy_object_path,envir=le)
        if (!'BSseq_obj_masked' %in% ln) stop('Saved legacy object has an unexpected name.')
        lb <- get('BSseq_obj_masked',envir=le,inherits=FALSE)
        if (!methods::is(lb,'BSseq') || !identical(colnames(lb),six_samples))
          stop('Saved legacy object sample order/identities differ from the expected six samples.')
        lr <- SummarizedExperiment::rowRanges(lb); expected_ch <- ch[legacy_keep]
        same_seq <- identical(as.character(S4Vectors::runValue(seqnames(lr))),
                              as.character(S4Vectors::runValue(expected_ch))) &&
                    identical(S4Vectors::runLength(seqnames(lr)),S4Vectors::runLength(expected_ch))
        same_pos <- identical(unname(start(lr)),unname(p[legacy_keep])) && all(width(lr)==1L)
        legacy_coordinate_identity <- isTRUE(same_seq && same_pos)
        count_check_rows <- 0L; same_m <- same_cov <- NA
        if (legacy_coordinate_identity && length(lr)) {
          legacy_source_rows <- which(legacy_keep)
          sampled_legacy_rows <- unique(as.integer(round(seq.int(1L,length(lr),
            length.out=min(1000L,length(lr))))))
          ls <- lb[sampled_legacy_rows,,drop=FALSE]
          rs <- raw[legacy_source_rows[sampled_legacy_rows],six_columns,drop=FALSE]
          same_m <- isTRUE(all(as.matrix(bsseq::getCoverage(ls,type='M'))==
                              as.matrix(bsseq::getCoverage(rs,type='M'))))
          same_cov <- isTRUE(all(as.matrix(bsseq::getCoverage(ls,type='Cov'))==
                                as.matrix(bsseq::getCoverage(rs,type='Cov'))))
          count_check_rows <- length(sampled_legacy_rows)
          rm(ls,rs,legacy_source_rows,sampled_legacy_rows)
        }
        check_pass <- legacy_coordinate_identity && isTRUE(same_m) && isTRUE(same_cov)
        write_tsv(data.frame(status=if(check_pass) 'pass' else 'fail',complete=TRUE,
          saved_object=legacy_object_path,saved_rows=length(lr),
          reconstructed_rows=sum(legacy_keep),same_sequence_runs=same_seq,
          same_positions=same_pos,full_ordered_coordinate_identity=legacy_coordinate_identity,
          count_check_rows=count_check_rows,sampled_methylated_counts_match=same_m,
          sampled_total_counts_match=same_cov,
          row_order_assumption='Column-only MC11 removal followed by row filtering preserves source order'),
          'legacy_survivor_identity.tsv')
        rm(lb,le,lr,expected_ch)
        invisible(gc())
        if (!check_pass)
          stop('Legacy ordered-coordinate or sampled-count identity failed. Resolve membership, row-order or count provenance before rebuilding.')
        cat('Full legacy ordered-coordinate identity and',count_check_rows,'sampled count rows confirmed.\n')
      } else {
        cat('Saved masked object unavailable: legacy comparison is reconstructed-rule only.\n')
        write_tsv(data.frame(status='skipped',complete=FALSE,
          reason='Saved masked object unavailable; only legacy rule could be reconstructed'),
          'legacy_survivor_identity.tsv')
      }
    } else {
      cat('Old mask absent: legacy comparison skipped, corrected construction remains explicit.\n')
      write_tsv(data.frame(status='skipped',complete=FALSE,reason='Original applied mask unavailable'),
        'legacy_survivor_identity.tsv')
    }
    seq_table <- do.call(rbind,per_sequence)
    write_tsv(seq_table,'retention_by_sequence.tsv')
    write_tsv(data.frame(raw_variant_records=input_variant_records,
      reduced_variant_intervals=new_mask_intervals,reduced_mask_bp=new_mask_bp,
      source_loci=n,corrected_loci=sum(new_keep),removed_loci=sum(!new_keep),
      reference_sample_rows=length(si),source_coordinate_offset_applied=1L),
      'corrected_input_summary.tsv')
    if (!is.null(legacy_keep)) {
      cross <- matrix(0,2L,2L,dimnames=list(legacy=c('drop','keep'),corrected=c('drop','keep')))
      for (lo in seq.int(1L,n,by=chunk_size)) {
        jj <- seq.int(lo,min(n,lo+chunk_size-1L))
        cross <- cross + matrix(tabulate(1L+as.integer(legacy_keep[jj])+
          2L*as.integer(new_keep[jj]),nbins=4L),2L,2L)
      }
      write_tsv(as.data.frame(as.table(cross),responseName='loci'),'legacy_corrected_membership.tsv')
      print(cross)
    }

    # One chunked pass computes the published per-CpG summaries. Cov=0 is
    # missing at that locus/specimen; covered zeros are retained as zeros.
    keep_sets <- list(corrected=new_keep)
    if (!is.null(legacy_keep)) keep_sets <- c(list(legacy=legacy_keep),keep_sets)
    sums <- lapply(keep_sets,function(x) setNames(numeric(7L),samples))
    observations <- lapply(keep_sets,function(x) setNames(numeric(7L),samples))
    read_m <- read_cov <- sums
    zero6 <- zero7 <- setNames(numeric(length(keep_sets)),names(keep_sets))
    cat('Computing old/new methylation summaries in bounded count chunks.\n')
    for (lo in seq.int(1L,n,by=chunk_size)) {
      jj <- seq.int(lo,min(n,lo+chunk_size-1L))
      small <- raw[jj,,drop=FALSE]
      m <- as.matrix(bsseq::getCoverage(small,type='M'))
      cov <- as.matrix(bsseq::getCoverage(small,type='Cov'))
      if (anyNA(m) || anyNA(cov) || any(!is.finite(m)) || any(!is.finite(cov)) ||
          any(m<0) || any(cov<0) || any(m>cov))
        stop('Invalid methylated/coverage counts in source rows ',lo,' through ',tail(jj,1L))
      covered <- cov>0
      beta <- matrix(0,nrow=nrow(cov),ncol=ncol(cov))
      beta[covered] <- m[covered]/cov[covered]
      allzero6 <- rowSums(cov[,six_columns,drop=FALSE])==0
      allzero7 <- rowSums(cov)==0
      for (nm in names(keep_sets)) {
        sel <- keep_sets[[nm]][jj]
        if (!any(sel)) next
        sums[[nm]] <- sums[[nm]]+colSums(beta[sel,,drop=FALSE])
        observations[[nm]] <- observations[[nm]]+colSums(covered[sel,,drop=FALSE])
        read_m[[nm]] <- read_m[[nm]]+colSums(m[sel,,drop=FALSE])
        read_cov[[nm]] <- read_cov[[nm]]+colSums(cov[sel,,drop=FALSE])
        zero6[[nm]] <- zero6[[nm]]+sum(allzero6[sel])
        zero7[[nm]] <- zero7[[nm]]+sum(allzero7[sel])
      }
      if (lo==1L || ((lo-1L) %/% chunk_size) %% 20L==0L || tail(jj,1L)==n)
        cat('Count-summary progress:',tail(jj,1L),'of',n,'loci\n')
      rm(small,m,cov,covered,beta,allzero6,allzero7)
    }
    sample_summaries <- do.call(rbind,lapply(names(keep_sets),function(nm)
      data.frame(dataset=nm,sample=samples,covered_CpGs=observations[[nm]],
        sum_per_CpG_fraction=sums[[nm]],
        mean_per_CpG_percent=100*sums[[nm]]/observations[[nm]],
        methylated_read_sum=read_m[[nm]],coverage_read_sum=read_cov[[nm]],
        read_weighted_percent_diagnostic=100*read_m[[nm]]/read_cov[[nm]],
        stringsAsFactors=FALSE)))
    write_tsv(sample_summaries,'global_methylation_by_sample.tsv')
    global_summaries <- do.call(rbind,lapply(names(keep_sets),function(nm) {
      frac <- sums[[nm]]/observations[[nm]]
      data.frame(dataset=nm,retained_loci=sum(keep_sets[[nm]]),samples=7L,
        mean_of_seven_sample_means_percent=100*mean(frac),
        pooled_observed_locus_sample_percent=100*sum(sums[[nm]])/sum(observations[[nm]]),
        mean_of_six_sample_means_percent=100*mean(frac[six_columns]),
        pooled_observed_six_sample_percent=100*sum(sums[[nm]][six_columns])/
          sum(observations[[nm]][six_columns]),
        all_zero_coverage_rows_in_six_samples=zero6[[nm]],
        all_zero_coverage_rows_in_seven_samples=zero7[[nm]],
        stringsAsFactors=FALSE)
    }))
    write_tsv(global_summaries,'global_methylation_summary.tsv')
    print(global_summaries,digits=12,row.names=FALSE)
    if (any(observations[['corrected']]==0)) stop('A corrected sample has no covered CpGs.')

    # New objects retain every selected row, including any rows with zero
    # coverage in all six analysis specimens, matching the previous policy.
    cat('Constructing corrected seven-sample object with one-based C coordinates.\n')
    BSseq_obj_masked7 <- raw[new_keep,,drop=FALSE]
    SummarizedExperiment::rowRanges(BSseq_obj_masked7) <-
      GenomicRanges::shift(SummarizedExperiment::rowRanges(BSseq_obj_masked7),1L)
    provenance <- list(created_UTC=format(Sys.time(),tz='UTC',usetz=TRUE),
      source_object=source_path,source_object_MD5=unname(source_md5[source_path]),
      raw_variant_site_mask=raw_mask_path,raw_variant_site_mask_MD5=unname(source_md5[raw_mask_path]),
      coordinate_conversion='one-based C = original stored position + 1',
      exclusion_rule='Exclude if physical C or G overlaps supplied raw variant-site BED',
      new_minimum_coverage_cutoff=FALSE,sequence_names_pruned_to_mask=FALSE,
      original_samples=samples,legacy_coordinate_identity=legacy_coordinate_identity,
      raw_variant_records=input_variant_records,retained_loci=sum(new_keep))
    meta <- S4Vectors::metadata(BSseq_obj_masked7)
    meta$peerj_coordinate_and_mask_rebuild <- provenance
    S4Vectors::metadata(BSseq_obj_masked7) <- meta
    methods::validObject(BSseq_obj_masked7)
    if (nrow(BSseq_obj_masked7)!=sum(new_keep) || !identical(colnames(BSseq_obj_masked7),samples))
      stop('Corrected object dimensions or sample names do not match selected source rows.')
    rm(raw,rr,keep_sets,legacy_keep,p,ch,new_keep)
    invisible(gc())
    file7 <- file.path(out,'bsseq_snp_masked_all_samples.RData')
    partial7 <- paste0(file7,'.partial')
    cat('Saving corrected seven-sample object:',file7,'\n')
    save(BSseq_obj_masked7,file=partial7,compress=TRUE)
    if (!file.rename(partial7,file7)) stop('Could not finalize seven-sample output file.')
    BSseq_obj_masked <- BSseq_obj_masked7[,six_samples,drop=FALSE]
    rm(BSseq_obj_masked7)
    invisible(gc())
    meta <- S4Vectors::metadata(BSseq_obj_masked)
    meta$peerj_coordinate_and_mask_rebuild$analysis_samples <- six_samples
    meta$peerj_coordinate_and_mask_rebuild$excluded_specimen <- 'M45-11-5yr'
    S4Vectors::metadata(BSseq_obj_masked) <- meta
    methods::validObject(BSseq_obj_masked)
    file6 <- file.path(out,'bsseq_snp_masked.RData')
    partial6 <- paste0(file6,'.partial')
    cat('Saving corrected six-sample object:',file6,'\n')
    save(BSseq_obj_masked,file=partial6,compress=TRUE)
    if (!file.rename(partial6,file6)) stop('Could not finalize six-sample output file.')
    output_meta <- data.frame(file=c(file7,file6),
      object_name=c('BSseq_obj_masked7','BSseq_obj_masked'),
      loci=rep(nrow(BSseq_obj_masked),2L),samples=c(7L,6L),
      bytes=file.info(c(file7,file6))$size,
      MD5=unname(tools::md5sum(c(file7,file6))),stringsAsFactors=FALSE)
    write_tsv(output_meta,'corrected_object_files.tsv')
    writeLines(capture.output(utils::sessionInfo()),file.path(out,'session_info.txt'))
    after <- file.info(input_paths)[,c('size','mtime'),drop=FALSE]
    integrity <- data.frame(path=input_paths,size_unchanged=before$size==after$size,
      modification_time_unchanged=before$mtime==after$mtime,stringsAsFactors=FALSE)
    write_tsv(integrity,'source_inputs_unchanged.tsv')
    if (!all(integrity$size_unchanged & integrity$modification_time_unchanged))
      stop('A source size or modification time changed during the run. Inspect provenance before using outputs.')
    writeLines(c('COMPLETED','Original inputs and results were not overwritten.',
      'New seven- and six-sample objects use one-based C positions and the supplied raw-site CpG filter.',
      'No expression, DML model, or figure was regenerated.',
      'Use reported values for comparison; downstream results still require recalculation.'),
      file.path(out,'COMPLETED.txt'))
    cat('REBUILD COMPLETED. New input objects and comparison reports:',out,'\n')
    TRUE
  }
  ok <- tryCatch(work(),error=function(e) {
    cat('\nREBUILD STOPPED:',conditionMessage(e),'\n')
    writeLines(c('FAILED',conditionMessage(e),
      'Partial outputs are retained for diagnosis. Do not use them as completed analysis inputs.'),
      file.path(out,'FAILED.txt'))
    FALSE
  })
  invisible(ok)
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args)<3L || length(args)>4L)
    stop('Usage: Rscript peerj_rebuild_bsseq.R PROJECT NEW_OUTPUT_DIR RAW_MASK_BED_GZ [FASTA]')
  ok <- peerj_rebuild_bsseq(args[1L],args[2L],args[3L],
    reference_fasta=if(length(args)==4L) args[4L] else '')
  if (!isTRUE(ok)) quit(status=1L)
}
