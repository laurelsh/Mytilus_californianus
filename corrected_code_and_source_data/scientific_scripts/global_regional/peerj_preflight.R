# Small API/coordinate checks run before scanning the large VCF.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop('Provide the reconstruction R script path.')
invisible(parse(file=args[1L]))
pkgs <- c('bsseq','GenomicRanges','IRanges','S4Vectors','GenomeInfoDb',
          'SummarizedExperiment','Rsamtools','rtracklayer')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Missing R packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages(library(bsseq))
suppressPackageStartupMessages(library(GenomicRanges))
cat(R.version.string,'\n')
cat('bsseq:',as.character(utils::packageVersion('bsseq')),'\n')
toy <- bsseq::BSseq(chr=rep('ctg',3),pos=c(9L,19L,29L),
  M=matrix(c(1L,0L,2L),3,1),Cov=matrix(c(4L,0L,5L),3,1),sampleNames='toy')
old <- SummarizedExperiment::rowRanges(toy)
query <- GenomicRanges::resize(GenomicRanges::shift(old,1L),width=2L,fix='start')
# G of the first CpG and the base immediately BEFORE the second CpG.
bed <- tempfile(pattern='peerj_preflight_',fileext='.bed')
tryCatch({
  writeLines(c('ctg\t10\t11','ctg\t18\t19'),bed)
  mask <- rtracklayer::import(bed,format='BED')
  stopifnot(identical(unname(start(mask)),c(11L,19L)),all(width(mask)==1L))
  hits <- IRanges::overlapsAny(query,GenomicRanges::GNCList(mask),ignore.strand=TRUE)
  stopifnot(identical(as.vector(hits),c(TRUE,FALSE,FALSE)))
},finally=unlink(bed))
SummarizedExperiment::rowRanges(toy) <- GenomicRanges::shift(old,1L)
S4Vectors::metadata(toy) <- list(peerj_preflight=TRUE)
methods::validObject(toy)
stopifnot(identical(unname(start(SummarizedExperiment::rowRanges(toy))),c(10L,20L,30L)))
stopifnot(all(as.matrix(bsseq::getCoverage(toy,type='M'))[,1]==c(1,0,2)))
stopifnot(all(as.matrix(bsseq::getCoverage(toy,type='Cov'))[,1]==c(4,0,5)))
cat('R preflight passed: script parses; BED conversion, CpG partner overlap, range replacement and counts verified.\n')
