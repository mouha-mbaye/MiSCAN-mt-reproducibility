# Pure coordinate and PAF helpers used by alignment reporting and tests.

parse_cigar_counts <- function(cigar) {
  if (is.na(cigar) || !nzchar(cigar)) return(rep(NA_integer_, 4L))
  lengths <- as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1L]])
  operations <- strsplit(gsub("[0-9]+", "", cigar), "", fixed = TRUE)[[1L]]
  if (length(lengths) != length(operations)) return(rep(NA_integer_, 4L))
  c(
    query = sum(lengths[operations %in% c("M", "=", "X", "I")]),
    reference = sum(lengths[operations %in% c("M", "=", "X", "D", "N")]),
    insertions = sum(lengths[operations == "I"]),
    deletions = sum(lengths[operations %in% c("D", "N")])
  )
}

sam_interval_1based <- function(position, cigar) {
  counts <- parse_cigar_counts(cigar)
  if (is.na(position) || is.na(counts[["reference"]])) return(c(NA_integer_, NA_integer_))
  c(start = as.integer(position), end = as.integer(position + counts[["reference"]] - 1L))
}

interval_overlap <- function(start1, end1, start2, end2) {
  if (any(is.na(c(start1, end1, start2, end2)))) return(c(NA_integer_, NA_integer_, NA_integer_))
  start <- max(start1, start2)
  end <- min(end1, end2)
  if (start > end) return(c(start = NA_integer_, end = NA_integer_, length = 0L))
  c(start = start, end = end, length = end - start + 1L)
}

circular_segments <- function(start, end, genome_length = 16569L) {
  if (any(is.na(c(start, end)))) return(data.frame(start = integer(), end = integer()))
  if (start <= end) return(data.frame(start = as.integer(start), end = as.integer(end)))
  data.frame(start = c(as.integer(start), 1L), end = c(genome_length, as.integer(end)))
}

circular_overlap_length <- function(start1, end1, start2, end2, genome_length = 16569L) {
  a <- circular_segments(start1, end1, genome_length)
  b <- circular_segments(start2, end2, genome_length)
  sum(vapply(seq_len(nrow(a)), function(i) {
    sum(vapply(seq_len(nrow(b)), function(j) interval_overlap(a$start[i], a$end[i], b$start[j], b$end[j])[[3L]], numeric(1)))
  }, numeric(1)))
}

get_paf_tag <- function(fields, tag, type = NULL) {
  prefix <- if (is.null(type)) paste0("^", tag, ":[AifZHB]:") else paste0("^", tag, ":", type, ":")
  hit <- grep(prefix, fields, value = TRUE)
  if (!length(hit)) return(NA_character_)
  sub("^[^:]+:[^:]+:", "", hit[[1L]])
}
