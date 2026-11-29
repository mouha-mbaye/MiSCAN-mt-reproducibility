#!/usr/bin/env Rscript
# Run narrow synthetic probes on production functions without mapping.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, getRversion() == "4.5.1", packageVersion("dplyr") == "1.1.4")
source(file.path(args[1], "R", "alignment.R"))
source(file.path(args[1], "R", "numt_screen.R"))
expressions <- as.list(parse(file.path(args[1], "production_expressions.R")))
for (assignment in expressions) {
  if (as.character(assignment[[2L]]) %in% c("parse_paf_line", "parse_paf")) eval(assignment)
}
probe <- function(id, expression) {
  result <- tryCatch(as.character(force(expression)), error=function(e) paste0("ERREUR: ", conditionMessage(e)))
  cat(id, paste(result, collapse=" | "), sep="\t")
  cat("\n")
}
input <- list(trimmed_length=150L, complex_alignment=FALSE,
              mtdna_mapped=TRUE, nuclear_mapped=TRUE,
              mtdna_identity=0.9, nuclear_identity=0.9,
              mtdna_query_coverage=1, nuclear_query_coverage=1,
              mtdna_aligned_query_bases=150L, nuclear_aligned_query_bases=150L,
              mtdna_alignment_score=270, nuclear_alignment_score=270)
classify <- function(...) classify_identity(utils::modifyList(input, list(...)))
probe("SW01", classify(trimmed_length=99L, complex_alignment=TRUE))
for (delta in c(50L, 51L, 99L, 100L)) {
  probe(paste0("AS", delta), classify(mtdna_alignment_score=270L + delta))
}
probe("SW07", classify(mtdna_mapped=FALSE, nuclear_mapped=FALSE))
probe("SW08", classify(complex_alignment=TRUE))
probe("SW10_AS", classify(mtdna_alignment_score=NA_real_))
probe("SW10_L_classifier", classify(trimmed_length=NA_integer_))

# The two parsers are the immutable MT summary and NUMT-screen expressions.
fields <- c("probe", "150", "0", "100", "+", "ref", "1000", "0", "100", "100", "100",
            "60", "cg:Z:100M", "cs:Z::100", "AS:i:200", "tp:A:P")
for (case in c("L", "ID", "coord", "AS")) {
  f <- fields
  if (case == "L") f[2] <- "NA"
  if (case == "ID") f[1] <- ""
  if (case == "coord") f[3:4] <- c("30", "10")
  if (case == "AS") f <- f[!startsWith(f, "AS:")]
  line <- paste(f, collapse="\t")
  path <- tempfile()
  writeLines(line, path)
  probe(paste0("SW10_mt_", case), {
    r <- parse_paf_line(line)
    c(r$query_name, r$query_length, r$query_start, r$query_end, r$alignment_score)
  })
  probe(paste0("SW10_nuc_", case), {
    r <- parse_paf(path, "nuclear")
    c(r$query_name, r$query_length, r$query_start0, r$query_end0, r$alignment_score)
  })
  unlink(path)
}
