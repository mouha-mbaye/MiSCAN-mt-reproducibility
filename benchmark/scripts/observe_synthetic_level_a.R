#!/usr/bin/env Rscript
# Observation adapter for the post-base-calling synthetic benchmark only.
# Extract named, unchanged production expressions; never source CLI side effects.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, args[1] %in% c("prepare", "observe", "observe_mt"))
out <- normalizePath(args[2], mustWork=TRUE)
source("R/trimming.R")
source("R/alignment.R")
source("R/numt_screen.R")
source("R/analytical_eligibility.R")
source("R/variant_calling.R")
cfg <- parse_variant_config("config/variant_calling.yml")
stopifnot(cfg$analysis$mott_cutoff == 0.02, cfg$base_calling$minimum_phred == 20)
rd <- function(p) read.delim(p, stringsAsFactors=FALSE, check.names=FALSE)
wr <- function(x, n) write.table(x, file.path(out,n), sep="\t", quote=FALSE,
                                row.names=FALSE, na="NA")
extract <- function(path, names, env) {
  expressions <- parse(path)
  for (name in names) {
    selected <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                         identical(e[[2]], as.name(name)), as.list(expressions))
    if (length(selected) != 1L) stop("Production expression missing or ambiguous: ", name)
    eval(selected[[1]], env)
  }
}
fasta <- function(p) {
  x <- readLines(p); starts <- which(startsWith(x, ">")); ends <- c(starts[-1]-1L,length(x))
  setNames(vapply(seq_along(starts),function(i) paste0(x[(starts[i]+1):ends[i]],collapse=""),""),
           substring(x[starts],2))
}
if (args[1] == "prepare") {
  meta <- rd("benchmark/synthetic/basecalled_reads/synthetic_qualities.tsv")
  sequences <- fasta("benchmark/synthetic/basecalled_reads/synthetic_reads.fasta")
  stopifnot(nrow(meta)==800, identical(names(sequences),meta$synthetic_read_id))
  trimmed <- list(); metrics <- list(); emitted <- character()
  for(i in seq_len(nrow(meta))) {
    id <- meta$synthetic_read_id[i]; seq <- sequences[[id]]
    q <- split_integer_csv(meta$qualities[i])
    stopifnot(validate_sequence_quality(seq,q)$status=="valid")
    z <- modified_mott_trim(q,cfg$analysis$mott_cutoff)
    ts <- if(z$length) substr(seq,z$start,z$end) else ""
    tq <- if(z$length) q[z$start:z$end] else integer()
    trimmed[[i]] <- data.frame(read_id=id,sequence=ts,qualities=paste(tq,collapse=","),
      trim_start=z$start,trim_end=z$end,trimmed_length=z$length,trim_status=z$status)
    metrics[[i]] <- data.frame(filename=paste0(id,".ab1"),group="synthetic",locus=meta$locus[i],
      inferred_sample_id=meta$synthetic_subject_id[i],candidate_subject_id=meta$synthetic_subject_id[i],trimmed_length=z$length)
    if(z$length) emitted <- c(emitted,paste0(">",id),ts)
  }
  wr(do.call(rbind,trimmed),"trimmed.tsv"); wr(do.call(rbind,metrics),"metrics.tsv")
  writeLines(emitted,file.path(out,"trimmed.fasta"))
} else {
  # Only the named aggregation expressions execute, not operational output routing,
  # study diagnostics, plotting, or any production CLI input reader.
  e <- new.env(parent=globalenv()); e$reads <- rd(file.path(out,"metrics.tsv"))
  e$paf_path <- file.path(out,"mt.paf")
  extract("bin/summarize_alignment.R",c("parse_paf_line","paf_lines","alignments","primary",
    "secondary","count_for","best_for","summary_rows","alignment_summary"),e)
  n <- new.env(parent=globalenv()); n$metrics <- e$reads; n$mt_summary <- e$alignment_summary
  n$mt_paf_path <- file.path(out,"mt.paf"); n$nuclear_paf_path <- file.path(out,"nuclear.paf")
  if(args[1]=="observe") {
  extract("bin/summarize_numt_screen.R",c("parse_paf","mt_paf","nuc_paf","is_primary",
    "mt_primary","nuc_primary","nuc_secondary","best_row","rows","summary"),n)
  wr(n$summary,"identity.tsv"); wr(e$alignment_summary,"alignment.tsv")
  } else {
    extract("bin/summarize_numt_screen.R",c("parse_paf","mt_paf","is_primary","mt_primary"),n)
    wr(e$alignment_summary,"alignment.tsv")
  }
  trimmed <- rd(file.path(out,"trimmed.tsv"))
  reference <- unname(fasta("assets/reference/NC_012920.1.fasta"))
  positions <- list()
  for(i in seq_len(nrow(n$mt_primary))) {
    a <- n$mt_primary[i,]; id <- a$query_name; j <- match(id,trimmed$read_id)
    aln <- list(read_id=id,strand=a$strand,cigar=a$cigar,qstart=a$query_start0,
                qend=a$query_end0,rstart=a$reference_start-1L,rend=a$reference_end)
    positions[[i]] <- alignment_to_observations(aln,trimmed$sequence[j],
      split_integer_csv(trimmed$qualities[j]),reference,cfg$base_calling$minimum_phred)$position
  }
  p <- dplyr::bind_rows(positions)
  # Same per-read segment preference used in the current variant runner.
  p <- p |> dplyr::group_by(.data$read_id,.data$reference_position) |>
    dplyr::slice_max(order_by=.data$call_status %in% c("reference","variant","deletion"),n=1,with_ties=FALSE) |>
    dplyr::ungroup()
  wr(p,"positions.tsv")
}
cat("Synthetic observation stage complete:",args[1],"\n")
