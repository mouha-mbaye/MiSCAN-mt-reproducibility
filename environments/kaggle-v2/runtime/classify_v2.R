#!/usr/bin/env Rscript
# Identity observation only: unchanged extracted production expressions.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
payload <- normalizePath(args[1], mustWork=TRUE)
native <- normalizePath(args[2], mustWork=TRUE)
source(file.path(payload, "R/alignment.R"))
source(file.path(payload, "R/numt_screen.R"))
expressions <- parse(file.path(payload, "production_expressions.R"))
extract <- function(names, env) {
  for (name in names) {
    selected <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
      identical(e[[2]], as.name(name)), as.list(expressions))
    if (length(selected) != 1L) stop("Missing/ambiguous production expression: ", name)
    eval(selected[[1]], env)
  }
}
rd <- function(p) read.delim(p, stringsAsFactors=FALSE, check.names=FALSE)
e <- new.env(parent=globalenv()); e$reads <- rd(file.path(native, "metrics.tsv"))
e$paf_path <- file.path(native, "mt.paf")
stopifnot(nrow(e$reads) == 51L, !anyDuplicated(e$reads$filename))
extract(c("parse_paf_line", "paf_lines", "alignments", "primary", "secondary",
          "count_for", "best_for", "summary_rows", "alignment_summary"), e)
n <- new.env(parent=globalenv()); n$metrics <- e$reads; n$mt_summary <- e$alignment_summary
n$mt_paf_path <- file.path(native, "mt.paf"); n$nuclear_paf_path <- file.path(native, "nuclear.paf")
extract(c("parse_paf", "mt_paf", "nuc_paf", "is_primary", "mt_primary",
          "nuc_primary", "nuc_secondary", "best_row", "rows", "summary"), n)
stopifnot(nrow(n$summary) == 51L, !anyDuplicated(n$summary$filename),
          setequal(n$summary$filename, e$reads$filename))
write.table(e$alignment_summary, file.path(native, "alignment.tsv"), sep="\t",
            quote=FALSE, row.names=FALSE, na="NA")
write.table(n$summary, file.path(native, "identity.tsv"), sep="\t",
            quote=FALSE, row.names=FALSE, na="NA")
cat("Identity-only observation complete: 51 synthetic reads\n")
