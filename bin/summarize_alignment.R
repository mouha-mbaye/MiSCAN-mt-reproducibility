# Exact top-level assignments for isolated score replay.

parse_paf_line <- function(line) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  if (length(fields) < 12L) stop("Malformed PAF line with fewer than 12 fields")
  cigar <- get_paf_tag(fields[-seq_len(12L)], "cg", "Z")
  counts <- parse_cigar_counts(cigar)
  block_length <- as.integer(fields[[11L]])
  matches <- as.integer(fields[[10L]])
  insertions <- counts[["insertions"]]
  deletions <- counts[["deletions"]]
  mismatches <- if (any(is.na(c(insertions, deletions)))) NA_integer_ else
    max(0L, block_length - matches - insertions - deletions)
  data.frame(
    query_name = fields[[1L]], filename = paste0(sub("\\|.*$", "", fields[[1L]]), ".ab1"),
    query_length = as.integer(fields[[2L]]), query_start = as.integer(fields[[3L]]) + 1L,
    query_end = as.integer(fields[[4L]]), orientation = fields[[5L]],
    reference_name = sub(" .*", "", fields[[6L]]), reference_length = as.integer(fields[[7L]]),
    reference_start = as.integer(fields[[8L]]) + 1L, reference_end = as.integer(fields[[9L]]),
    number_matches = matches, alignment_block_length = block_length,
    mapping_quality = as.integer(fields[[12L]]), cigar = cigar,
    alignment_score = suppressWarnings(as.numeric(get_paf_tag(fields[-seq_len(12L)], "AS", "i"))),
    alignment_type = get_paf_tag(fields[-seq_len(12L)], "tp", "A"),
    aligned_query_bases = counts[["query"]], aligned_reference_bases = counts[["reference"]],
    number_mismatches = mismatches, number_insertions = insertions,
    number_deletions = deletions,
    identity_fraction = if (block_length > 0L) matches / block_length else NA_real_,
    stringsAsFactors = FALSE
  )
}

target_segments <- function(locus) {
  row <- targets[targets$locus == locus, , drop = FALSE]
  if (!nrow(row)) return(data.frame(start = integer(), end = integer()))
  circular_segments(as.integer(row$start[[1L]]), as.integer(row$end[[1L]]))
}

covered_target <- function(filename, locus) {
  intervals <- primary[primary$filename == filename, c("reference_start", "reference_end"), drop = FALSE]
  target <- target_segments(locus)
  if (!nrow(intervals) || !nrow(target)) return(c(covered = 0, fraction = 0))
  pieces <- do.call(rbind, lapply(seq_len(nrow(intervals)), function(i) do.call(rbind,
    lapply(seq_len(nrow(target)), function(j) {
      x <- interval_overlap(intervals$reference_start[i], intervals$reference_end[i], target$start[j], target$end[j])
      if (is.na(x[[3L]]) || x[[3L]] == 0L) NULL else data.frame(start = x[[1L]], end = x[[2L]])
    }))))
  target_length <- sum(target$end - target$start + 1L)
  if (is.null(pieces) || !nrow(pieces)) return(c(covered = 0, fraction = 0))
  pieces <- pieces[order(pieces$start, pieces$end), , drop = FALSE]
  merged <- list(); current <- pieces[1L, ]
  if (nrow(pieces) > 1L) for (k in 2:nrow(pieces)) {
    if (pieces$start[k] <= current$end + 1L) current$end <- max(current$end, pieces$end[k])
    else { merged[[length(merged) + 1L]] <- current; current <- pieces[k, ] }
  }
  merged[[length(merged) + 1L]] <- current
  covered <- sum(vapply(merged, function(x) x$end - x$start + 1L, numeric(1)))
  c(covered = covered, fraction = covered / target_length)
}
