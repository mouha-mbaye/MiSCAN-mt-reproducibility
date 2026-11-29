# Pure helpers for post-alignment coverage and callable-region summaries.

cigar_position_states <- function(cigar, query_start0, reference_start0) {
  if (is.na(cigar) || !nzchar(cigar)) return(data.frame())
  lens <- as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1L]])
  ops <- strsplit(gsub("[0-9]+", "", cigar), "", fixed = TRUE)[[1L]]
  if (length(lens) != length(ops)) stop("Malformed CIGAR: ", cigar)
  q <- as.integer(query_start0) + 1L
  r <- as.integer(reference_start0) + 1L
  out <- vector("list", length(lens))
  for (i in seq_along(lens)) {
    n <- lens[i]; op <- ops[i]
    if (op %in% c("M", "=", "X")) {
      out[[i]] <- data.frame(reference_position = r + seq_len(n) - 1L,
        aligned_query_position = q + seq_len(n) - 1L, cigar_operation = op,
        base_covered = TRUE, reference_callable = TRUE, unusual_N = FALSE)
      q <- q + n; r <- r + n
    } else if (op %in% c("I", "S")) q <- q + n
    else if (op == "D") {
      out[[i]] <- data.frame(reference_position = r + seq_len(n) - 1L,
        aligned_query_position = NA_integer_, cigar_operation = op,
        base_covered = FALSE, reference_callable = TRUE, unusual_N = FALSE)
      r <- r + n
    } else if (op == "N") {
      out[[i]] <- data.frame(reference_position = r + seq_len(n) - 1L,
        aligned_query_position = NA_integer_, cigar_operation = op,
        base_covered = FALSE, reference_callable = FALSE, unusual_N = TRUE)
      r <- r + n
    }
    else if (!op %in% c("H", "P")) stop("Unsupported CIGAR operation: ", op)
  }
  do.call(rbind, out[!vapply(out, is.null, logical(1))])
}

cigar_covered_positions <- function(cigar, query_start0, reference_start0) {
  x <- cigar_position_states(cigar, query_start0, reference_start0)
  x[x$base_covered, c("reference_position", "aligned_query_position"), drop = FALSE]
}

union_integer_positions <- function(...) sort(unique(as.integer(unlist(list(...)))))

positions_to_segments <- function(positions, ordered_domain = NULL, circular = FALSE) {
  positions <- sort(unique(as.integer(positions)))
  if (!length(positions)) return(data.frame(start = integer(), end = integer(), length = integer(), circular = logical()))
  domain <- if (is.null(ordered_domain)) seq(min(positions), max(positions)) else as.integer(ordered_domain)
  present <- domain %in% positions
  runs <- rle(present)
  ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1L
  keep <- which(runs$values)
  segments <- data.frame(start = domain[starts[keep]], end = domain[ends[keep]],
                         length = runs$lengths[keep], circular = FALSE)
  if (circular) segments$circular <- segments$start > segments$end
  segments
}

coverage_profile <- function(subject_positions, subjects, positions) {
  subjects <- unique(as.character(subjects))
  mapped <- unique(as.character(subject_positions$subject))
  covered <- vapply(positions, function(p) length(unique(subject_positions$subject[subject_positions$position == p])), integer(1))
  data.frame(reference_position = positions, subjects_total = length(subjects),
             subjects_mapped = length(intersect(subjects, mapped)), subjects_covered = covered,
             coverage_fraction_all_subjects = if (length(subjects)) covered / length(subjects) else NA_real_,
             coverage_fraction_mapped_subjects = if (length(intersect(subjects, mapped))) covered / length(intersect(subjects, mapped)) else NA_real_)
}

threshold_regions <- function(profile, threshold, fraction_column, ordered_domain, circular = FALSE) {
  positions_to_segments(profile$reference_position[profile[[fraction_column]] >= threshold],
                        ordered_domain = ordered_domain, circular = circular)
}
