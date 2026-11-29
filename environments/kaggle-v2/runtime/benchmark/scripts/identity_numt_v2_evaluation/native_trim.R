#!/usr/bin/env Rscript
# The TSV adapter carries raw synthetic bases and Phred values only.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
source(file.path(args[1], "R/trimming.R"))
config <- readLines(file.path(args[1], "config/variant_calling.yml"))
key <- grep("^ +mott_cutoff:", config, value=TRUE)
stopifnot(length(key) == 1L)
cutoff <- as.numeric(sub("^.*: *", "", key))
stopifnot(identical(cutoff, 0.02))

out <- args[3]
reads <- read.delim(args[2], colClasses="character", check.names=FALSE)
stopifnot(nrow(reads) == 51L, !anyDuplicated(reads$read_id))
raw <- lapply(seq_len(nrow(reads)), function(i) {
  read <- reads[i, ]
  q <- as.integer(strsplit(read$qualities, ",", fixed=TRUE)[[1]])
  stopifnot(validate_sequence_quality(read$sequence, q)$status == "valid")
  z <- modified_mott_trim(q, cutoff)
  data.frame(read_id=read$read_id, raw_length=nchar(read$sequence),
             sequence=if (z$length) substr(read$sequence, z$start, z$end) else "",
             qualities=if (z$length) paste(q[z$start:z$end], collapse=",") else "",
             trim_start=z$start, trim_end=z$end, trimmed_length=z$length,
             trim_status=z$status, trim_score=z$score)
})
trimmed <- do.call(rbind, raw)
# Preserve the producer's synthetic filename convention without creating AB1 files.
metrics <- data.frame(filename=paste0(reads$read_id, ".ab1"), group="synthetic",
                      locus=reads$locus, inferred_sample_id=reads$read_id,
                      candidate_subject_id=reads$read_id, trimmed_length=trimmed$trimmed_length)
wr <- function(x, n) write.table(x, file.path(out, n), sep="\t", quote=FALSE,
                                row.names=FALSE, na="NA")
wr(trimmed, "trimmed.tsv")
wr(metrics, "metrics.tsv")
take <- trimmed$trimmed_length > 0L
writeLines(as.vector(rbind(paste0(">", trimmed$read_id[take]), trimmed$sequence[take])),
           file.path(out, "trimmed.fasta"))
source(file.path(args[1], "R/numt_screen.R"))
wr(as.data.frame(numt_default_parameters()), "production_parameters.tsv")
