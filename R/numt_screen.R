# Pure NUMT-screen comparison and classification helpers.

numt_default_parameters <- function() list(
  minimum_informative_length = 100L,
  close_identity_margin = 0.01,
  close_query_coverage_margin = 0.10,
  close_aligned_bases_margin = 50L,
  close_alignment_score_margin = 50,
  preferred_identity_margin = 0.02,
  preferred_query_coverage_margin = 0.20,
  preferred_aligned_bases_margin = 100L,
  preferred_alignment_score_margin = 100
)

safe_delta <- function(mt, nuclear) ifelse(is.na(mt) | is.na(nuclear), NA_real_, mt - nuclear)

classify_identity <- function(x, parameters = numt_default_parameters()) {
  if (x$trimmed_length < parameters$minimum_informative_length) return("too_short_to_interpret")
  if (isTRUE(x$complex_alignment)) return("complex_alignment")
  if (!isTRUE(x$mtdna_mapped) && !isTRUE(x$nuclear_mapped)) return("unmapped_both")
  if (isTRUE(x$mtdna_mapped) && !isTRUE(x$nuclear_mapped)) return("mt_only_detected")
  if (!isTRUE(x$mtdna_mapped) && isTRUE(x$nuclear_mapped)) return("nuclear_only_detected")
  if (!isTRUE(x$mtdna_mapped) || !isTRUE(x$nuclear_mapped)) return("uncertain")
  d_id <- safe_delta(x$mtdna_identity, x$nuclear_identity)
  d_cov <- safe_delta(x$mtdna_query_coverage, x$nuclear_query_coverage)
  d_len <- safe_delta(x$mtdna_aligned_query_bases, x$nuclear_aligned_query_bases)
  d_score <- safe_delta(x$mtdna_alignment_score, x$nuclear_alignment_score)
  close <- abs(d_id) <= parameters$close_identity_margin &&
    abs(d_cov) <= parameters$close_query_coverage_margin &&
    abs(d_len) <= parameters$close_aligned_bases_margin &&
    (is.na(d_score) || abs(d_score) <= parameters$close_alignment_score_margin)
  if (close) return("competitive_mt_nuclear")
  mt_better <- (d_id >= parameters$preferred_identity_margin && d_cov >= -parameters$close_query_coverage_margin) ||
    (d_cov >= parameters$preferred_query_coverage_margin && d_id >= -parameters$close_identity_margin) ||
    (d_len >= parameters$preferred_aligned_bases_margin && d_id >= -parameters$close_identity_margin) ||
    (!is.na(d_score) && d_score >= parameters$preferred_alignment_score_margin && d_id >= -parameters$close_identity_margin)
  nuclear_better <- (d_id <= -parameters$preferred_identity_margin && d_cov <= parameters$close_query_coverage_margin) ||
    (d_cov <= -parameters$preferred_query_coverage_margin && d_id <= parameters$close_identity_margin) ||
    (d_len <= -parameters$preferred_aligned_bases_margin && d_id <= parameters$close_identity_margin) ||
    (!is.na(d_score) && d_score <= -parameters$preferred_alignment_score_margin && d_id <= parameters$close_identity_margin)
  if (mt_better && !nuclear_better) return("mitochondrial_preferred")
  if (nuclear_better && !mt_better) return("nuclear_preferred")
  "uncertain"
}

subject_identity_status <- function(classes) {
  classes <- as.character(classes)
  informative <- classes[!classes %in% c("too_short_to_interpret", "unmapped_both", "uncertain")]
  if (!length(informative)) return("insufficient_information")
  nuclear <- informative %in% c("nuclear_preferred", "nuclear_only_detected", "competitive_mt_nuclear")
  mitochondrial <- informative %in% c("mitochondrial_preferred", "mt_only_detected")
  if (all(mitochondrial)) return("consistent_mitochondrial_support")
  if (any(nuclear) && any(mitochondrial)) return("mixed_read_evidence")
  if (any(nuclear)) return("nuclear_signal_present")
  "uncertain"
}
