# Pure helpers for subject-by-locus analytical eligibility.

parse_yaml_scalar <- function(x) {
  x <- trimws(x)
  if (x %in% c("true", "false")) return(x == "true")
  if (grepl("^-?[0-9]+(?:\\.[0-9]+)?$", x)) return(as.numeric(x))
  if ((startsWith(x, '"') && endsWith(x, '"')) || (startsWith(x, "'") && endsWith(x, "'"))) return(substr(x, 2, nchar(x)-1))
  if (!nzchar(x)) return(list())
  x
}

read_simple_yaml <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^[[:space:]]*(#|$)", lines)]
  root <- list(); paths <- list(character())
  set_nested <- function(obj, keys, value) {
    if (length(keys) == 1L) { obj[[keys]] <- value; return(obj) }
    head <- keys[1]; child <- obj[[head]]; if (is.null(child)) child <- list()
    obj[[head]] <- set_nested(child, keys[-1], value); obj
  }
  for (line in lines) {
    indent <- nchar(sub("^( *)[^ ].*$", "\\1", line))
    if (indent %% 2L) stop("YAML indentation must use multiples of two spaces")
    level <- indent %/% 2L
    text <- trimws(line)
    if (!grepl("^[A-Za-z0-9_]+:", text)) stop("Unsupported YAML syntax: ", text)
    key <- sub(":.*$", "", text); raw <- sub("^[^:]+:[[:space:]]*", "", text)
    parent <- if (level == 0L) character() else paths[[level + 1L]]
    keys <- c(parent, key); root <- set_nested(root, keys, parse_yaml_scalar(raw))
    paths[[level + 2L]] <- keys
  }
  root
}

is_present <- function(x) !is.na(x) && is.finite(x)

evaluate_read_evidence <- function(read, locus_parameters, nuclear_parameters) {
  informative <- is_present(read$trimmed_length) && read$trimmed_length >= locus_parameters$informative_trimmed_length
  locus_consistent <- is.null(read$expected_locus_overlap) || is.na(read$expected_locus_overlap) || isTRUE(read$expected_locus_overlap)
  mt_supported <- informative && locus_consistent && isTRUE(read$mtdna_mapped) &&
    is_present(read$mtdna_aligned_query_bases) && read$mtdna_aligned_query_bases >= locus_parameters$mtdna_aligned_bases &&
    is_present(read$mtdna_identity) && read$mtdna_identity >= locus_parameters$mtdna_identity &&
    is_present(read$mtdna_query_coverage) && read$mtdna_query_coverage >= locus_parameters$mtdna_query_coverage
  nuclear_credible <- informative && isTRUE(read$nuclear_mapped) &&
    is_present(read$nuclear_identity) && read$nuclear_identity >= nuclear_parameters$minimum_nuclear_identity &&
    is_present(read$nuclear_aligned_query_bases) && read$nuclear_aligned_query_bases >= nuclear_parameters$minimum_nuclear_aligned_bases
  nuclear_only_strong <- nuclear_credible && !isTRUE(read$mtdna_mapped)
  nuclear_better <- nuclear_credible && isTRUE(read$mtdna_mapped) && (
    isTRUE(!is.na(read$delta_identity) && read$delta_identity <= -nuclear_parameters$nuclear_minus_mt_identity_margin) ||
    isTRUE(!is.na(read$delta_query_coverage) && read$delta_query_coverage <= -nuclear_parameters$nuclear_minus_mt_coverage_margin) ||
    isTRUE(!is.na(read$delta_aligned_query_bases) && read$delta_aligned_query_bases <= -nuclear_parameters$nuclear_minus_mt_aligned_bases_margin))
  mt_preferred_over_nuclear <- mt_supported && (!nuclear_credible ||
    isTRUE(!is.na(read$delta_identity) && read$delta_identity >= nuclear_parameters$mt_minus_nuclear_identity_margin) ||
    isTRUE(!is.na(read$delta_query_coverage) && read$delta_query_coverage >= nuclear_parameters$mt_minus_nuclear_coverage_margin) ||
    isTRUE(!is.na(read$delta_aligned_query_bases) && read$delta_aligned_query_bases >= nuclear_parameters$mt_minus_nuclear_aligned_bases_margin))
  nuclear_supported <- nuclear_only_strong || nuclear_better
  evidence <- if (isTRUE(read$complex_alignment)) "complex" else if (!isTRUE(informative)) "uninformative" else if (isTRUE(nuclear_supported)) "nuclear" else if (isTRUE(mt_preferred_over_nuclear) || isTRUE(mt_supported && !nuclear_credible)) "mt" else if (!isTRUE(read$mtdna_mapped) && !isTRUE(read$nuclear_mapped)) "unmapped" else "uncertain"
  list(informative = informative, mt_supported = mt_supported, nuclear_supported = nuclear_supported,
       nuclear_only_strong = nuclear_only_strong, nuclear_better = nuclear_better,
       mt_preferred_over_nuclear = mt_preferred_over_nuclear, evidence = evidence)
}

evaluate_subject_eligibility <- function(reads, scenario_parameters, nuclear_parameters, multiple_parameters) {
  locus <- unique(reads$locus); if (length(locus) != 1L) stop("Subject evaluation requires one locus")
  lp <- scenario_parameters$loci[[locus]]; if (is.null(lp)) stop("No locus parameters for ", locus)
  evidence <- lapply(seq_len(nrow(reads)), function(i) evaluate_read_evidence(as.list(reads[i,]), lp, nuclear_parameters))
  ev <- vapply(evidence, `[[`, character(1), "evidence")
  informative <- vapply(evidence, function(x) as.logical(x[["informative"]]), logical(1))
  mt <- vapply(evidence, function(x) as.logical(x[["mt_supported"]]), logical(1))
  nuclear <- vapply(evidence, function(x) as.logical(x[["nuclear_supported"]]), logical(1))
  complex <- reads$complex_alignment %in% TRUE
  conflicting <- nrow(reads) > 1L && any(ev == "mt") && any(ev == "nuclear")
  if (!any(informative)) { status <- "insufficient_information"; reason <- "no_informative_read" }
  else if (conflicting && isTRUE(multiple_parameters$exclude_conflicting_mt_and_nuclear)) { status <- "excluded_conflicting_reads"; reason <- "multiple_reads_with_conflicting_origin" }
  else if (any(complex) && isTRUE(scenario_parameters$exclude_complex_alignment)) { status <- "excluded_complex_alignment"; reason <- "complex_opposite_or_multiple_alignment" }
  else if (any(nuclear)) { status <- "excluded_nuclear_signal"; reason <- if(any(vapply(evidence,function(x)as.logical(x[["nuclear_only_strong"]]),logical(1)))) "nuclear_only_high_confidence" else "nuclear_alignment_substantially_better" }
  else if (any(mt)) { status <- "eligible_mtDNA"; reason <- if(nrow(reads)>1L) "at_least_one_robust_mt_no_incompatible_nuclear" else "robust_mt_support" }
  else if (any(reads$mtdna_mapped %in% TRUE)) { status <- "excluded_low_mt_support"; reason <- "mt_alignment_below_scenario_threshold" }
  else { status <- "insufficient_information"; reason <- "no_usable_mt_alignment" }
  explanation <- switch(reason,
    no_informative_read = "No read reaches the scenario minimum informative length",
    multiple_reads_with_conflicting_origin = "Separate reads provide robust mitochondrial and incompatible nuclear evidence",
    complex_opposite_or_multiple_alignment = "At least one read has a complex multiple/opposite-strand alignment excluded by this scenario",
    nuclear_only_high_confidence = "An informative read has a strong nuclear alignment without a usable mitochondrial alignment",
    nuclear_alignment_substantially_better = "Nuclear alignment exceeds mitochondrial evidence by a configured margin",
    robust_mt_support = "The read meets all mitochondrial support thresholds without incompatible nuclear evidence",
    at_least_one_robust_mt_no_incompatible_nuclear = "At least one read is robustly mitochondrial and no other read provides incompatible strong nuclear evidence",
    mt_alignment_below_scenario_threshold = "Mitochondrial alignment exists but misses at least one scenario threshold",
    no_usable_mt_alignment = "No usable mitochondrial alignment supports this subject-locus unit")
  best_index <- function(values) if(all(is.na(values))) NA_integer_ else which.max(replace(values,is.na(values),-Inf))
  bmi <- best_index(reads$mtdna_alignment_score); bni <- best_index(reads$nuclear_alignment_score)
  data.frame(number_reads=nrow(reads), number_reads_informative=sum(informative), number_mt_supported=sum(mt),
    number_nuclear_supported=sum(nuclear), number_complex=sum(complex), evidence_pattern=paste(sort(ev),collapse="_plus_"),
    analytical_status=status, analytical_reason=reason, analytical_explanation=explanation,
    best_mt_read=if(is.na(bmi))NA_character_ else reads$filename[bmi], best_mt_identity=if(is.na(bmi))NA_real_ else reads$mtdna_identity[bmi],
    best_mt_query_coverage=if(is.na(bmi))NA_real_ else reads$mtdna_query_coverage[bmi], best_mt_aligned_bases=if(is.na(bmi))NA_real_ else reads$mtdna_aligned_query_bases[bmi],
    best_nuclear_read=if(is.na(bni))NA_character_ else reads$filename[bni], best_nuclear_identity=if(is.na(bni))NA_real_ else reads$nuclear_identity[bni],
    best_nuclear_query_coverage=if(is.na(bni))NA_real_ else reads$nuclear_query_coverage[bni], best_nuclear_aligned_bases=if(is.na(bni))NA_real_ else reads$nuclear_aligned_query_bases[bni],
    has_complex_alignment=any(complex), has_nuclear_only_read=any(vapply(evidence,function(x)as.logical(x[["nuclear_only_strong"]]),logical(1))),
    has_nuclear_preferred_read=any(vapply(evidence,function(x)as.logical(x[["nuclear_better"]]),logical(1))), has_conflicting_reads=conflicting)
}
