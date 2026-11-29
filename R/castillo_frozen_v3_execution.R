# B4c dataset adapter and locked Frozen v3 execution helpers.
#
# The adapter verifies and parses Castillo AB1 files, aligns PBAS calls to the
# locked rCRS reference, and projects called-base indices. Candidate and
# high-confidence calls are delegated unchanged to the historical Frozen v3
# metric and detection functions sourced by the execution script.

castillo_b4c_sha256 <- function(path) {
  if (!file.exists(path)) stop("Missing locked artifact: ", path)
  out <- system2("sha256sum", path, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!length(out) || (!is.null(status) && status != 0L)) stop("sha256sum failed: ", path)
  sub("[[:space:]].*$", "", out[[1L]])
}

castillo_b4c_write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

castillo_b4c_host_provenance <- function(expected_b4b_lock_sha, expected_branch = "benchmark") {
  b4b_lock_sha <- trimws(Sys.getenv("B4B_LOCK_COMMIT_SHA", unset = ""))
  b4c_execution_sha <- trimws(Sys.getenv("B4C_EXECUTION_COMMIT_SHA", unset = ""))
  branch <- trimws(Sys.getenv("B4C_EXECUTION_BRANCH", unset = ""))
  if (!nzchar(b4b_lock_sha)) stop("B4B_LOCK_COMMIT_SHA is required before any AB1 read")
  if (!grepl("^[0-9a-f]{40}$", b4b_lock_sha))
    stop("B4B_LOCK_COMMIT_SHA must be a full lowercase hexadecimal Git SHA")
  if (!identical(b4b_lock_sha, expected_b4b_lock_sha))
    stop("Transmitted B4B_LOCK_COMMIT_SHA does not match the reviewed B4b lock commit")
  if (!nzchar(b4c_execution_sha)) stop("B4C_EXECUTION_COMMIT_SHA is required before any AB1 read")
  if (!grepl("^[0-9a-f]{40}$", b4c_execution_sha))
    stop("B4C_EXECUTION_COMMIT_SHA must be a full lowercase hexadecimal Git SHA")
  if (nzchar(branch) && !identical(branch, expected_branch))
    stop("Transmitted B4C_EXECUTION_BRANCH does not match the reviewed provenance branch")
  list(b4b_lock_commit_sha = b4b_lock_sha,
    b4c_execution_commit_sha = b4c_execution_sha,
    b4c_execution_branch = if (nzchar(branch)) branch else NA_character_)
}

castillo_b4c_verify_locks <- function(root) {
  base <- file.path(root, "benchmark/external/castillo")
  lock_path <- file.path(base, "castillo_b4b_hash_lock.tsv")
  sidecar_path <- paste0(lock_path, ".sha256")
  lock <- read.delim(lock_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("B4A_DATASET_MANIFEST", "B4A_SOURCE_MANIFEST", "B4A_AB1_INVENTORY",
    "B4A_TARGET_SITES", "EXPECTED_EVENT_MAP", "PUBLISHED_EDITING_EVIDENCE",
    "VALIDATION_PROTOCOL", "LOCKED_CONFIG", "ENDPOINT_MANIFEST")
  if (!setequal(lock$artifact, required) || anyDuplicated(lock$artifact))
    stop("B4b hash-lock artifact set is invalid")
  observed <- vapply(lock$relative_path, function(p) castillo_b4c_sha256(file.path(root, p)), character(1))
  verification <- data.frame(
    artifact = lock$artifact,
    expected_sha256 = lock$sha256,
    observed_sha256 = observed,
    match = observed == lock$sha256,
    stringsAsFactors = FALSE
  )
  sidecar <- scan(sidecar_path, what = character(), quiet = TRUE)
  if (!length(sidecar) || sidecar[[1L]] != castillo_b4c_sha256(lock_path))
    stop("B4b hash-lock sidecar mismatch")
  frozen_path <- file.path(root, "benchmark/config/heteroplasmy_screen_frozen_v3.yml")
  frozen_expected <- "84050f7d8e1405d4043986b95ee0abc0ee5f2bf1469140c1e896b6c8603efee5"
  frozen_observed <- castillo_b4c_sha256(frozen_path)
  verification <- rbind(verification, data.frame(
    artifact = "FROZEN_V3",
    expected_sha256 = frozen_expected,
    observed_sha256 = frozen_observed,
    match = frozen_observed == frozen_expected,
    stringsAsFactors = FALSE
  ))
  if (!all(verification$match)) stop("Critical B4b/Frozen v3 pre-execution hash mismatch")
  verification
}

castillo_b4c_verify_reference <- function(reference_path) {
  lines <- readLines(reference_path, warn = FALSE)
  sequence <- toupper(paste(lines[!startsWith(lines, ">")], collapse = ""))
  if (nchar(sequence) != 16569L) stop("NC_012920.1 length is not 16,569 bp")
  expected <- c(`8592` = "G", `8595` = "C", `8599` = "C")
  observed <- substring(sequence, as.integer(names(expected)), as.integer(names(expected)))
  if (!identical(unname(observed), unname(expected))) stop("rCRS target-site base mismatch")
  list(sequence = sequence, expected = expected)
}

castillo_b4c_verify_raw_inventory <- function(root, inventory, design, abif_qc) {
  base <- file.path(root, "benchmark/external/castillo")
  required <- c("filename", "relative_path", "sha256", "size_bytes", "replicate",
    "condition_label", "condition_family")
  if (length(setdiff(required, names(inventory)))) stop("Castillo AB1 inventory schema mismatch")
  if (nrow(inventory) != 102L || anyDuplicated(inventory$filename) || anyDuplicated(inventory$sha256))
    stop("Castillo AB1 inventory count/uniqueness mismatch")
  paths <- file.path(base, inventory$relative_path)
  if (!all(file.exists(paths))) stop("One or more locked Castillo AB1 files are absent")
  sizes <- as.numeric(file.info(paths)$size)
  hashes <- vapply(paths, castillo_b4c_sha256, character(1))
  if (!all(sizes == as.numeric(inventory$size_bytes)) || !all(hashes == inventory$sha256))
    stop("One or more Castillo AB1 size/hash locks differ")
  if (nrow(design) != 102L || anyDuplicated(design$ab1_filename) ||
      !setequal(design$ab1_filename, inventory$filename))
    stop("Castillo experimental-design mapping mismatch")
  mapped <- match(inventory$filename, design$ab1_filename)
  if (!all(as.integer(inventory$replicate) == as.integer(design$replicate[mapped])) ||
      !all(inventory$condition_family == design$condition_family[mapped]))
    stop("Castillo condition/replicate metadata mismatch")
  if (nrow(abif_qc) != 102L || anyDuplicated(abif_qc$filename) ||
      !setequal(abif_qc$filename, inventory$filename) || !all(abif_qc$abif_parseable))
    stop("B4a ABIF parseability lock mismatch")
  data.frame(
    filename = inventory$filename,
    expected_sha256 = inventory$sha256,
    observed_sha256 = hashes,
    expected_size_bytes = as.numeric(inventory$size_bytes),
    observed_size_bytes = sizes,
    hash_match = hashes == inventory$sha256,
    size_match = sizes == as.numeric(inventory$size_bytes),
    metadata_match = TRUE,
    abif_parseable_b4a = abif_qc$abif_parseable[match(inventory$filename, abif_qc$filename)],
    stringsAsFactors = FALSE
  )
}

castillo_b4c_fasta_lines <- function(ids, sequences) {
  unlist(Map(function(id, sequence) c(paste0(">", id), sequence), ids, sequences), use.names = FALSE)
}

castillo_b4c_parse_paf <- function(lines) {
  if (!length(lines)) return(data.frame())
  rows <- lapply(lines, function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(fields) < 12L) stop("Malformed minimap2 PAF record")
    tags <- fields[-seq_len(12L)]
    data.frame(
      query_id = fields[[1L]], query_length = as.integer(fields[[2L]]),
      query_start0 = as.integer(fields[[3L]]), query_end0 = as.integer(fields[[4L]]),
      orientation = fields[[5L]], reference_name = fields[[6L]],
      reference_length = as.integer(fields[[7L]]), reference_start0 = as.integer(fields[[8L]]),
      reference_end0 = as.integer(fields[[9L]]), n_matches = as.integer(fields[[10L]]),
      alignment_block_length = as.integer(fields[[11L]]), mapq = as.integer(fields[[12L]]),
      cigar = get_paf_tag(tags, "cg", "Z"), alignment_type = get_paf_tag(tags, "tp", "A"),
      alignment_score = suppressWarnings(as.numeric(get_paf_tag(tags, "AS", "i"))),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

castillo_b4c_select_alignment <- function(paf, query_id) {
  x <- paf[paf$query_id == query_id, , drop = FALSE]
  if (!nrow(x)) return(list(status = "NOT_ALIGNED", row = NULL))
  primary <- x[is.na(x$alignment_type) | x$alignment_type == "P", , drop = FALSE]
  if (nrow(primary) != 1L) return(list(status = "AMBIGUOUS", row = NULL))
  if (primary$reference_name[[1L]] != "NC_012920.1" || primary$reference_length[[1L]] != 16569L ||
      is.na(primary$cigar[[1L]]) || !nzchar(primary$cigar[[1L]]))
    return(list(status = "INVALID_ALIGNMENT", row = NULL))
  list(status = "ALIGNED", row = primary[1L, , drop = FALSE])
}

castillo_b4c_projection_from_paf <- function(alignment) {
  strand <- alignment$orientation[[1L]]
  qlen <- alignment$query_length[[1L]]
  qstart <- alignment$query_start0[[1L]]
  qend <- alignment$query_end0[[1L]]
  oriented_start0 <- if (strand == "+") qstart else qlen - qend
  states <- cigar_position_states(alignment$cigar[[1L]], oriented_start0,
    alignment$reference_start0[[1L]])
  states <- states[states$base_covered, , drop = FALSE]
  called_index <- if (strand == "+") states$aligned_query_position else
    qlen - states$aligned_query_position + 1L
  data.frame(
    reference_position = as.integer(states$reference_position),
    called_base_index = as.integer(called_index),
    orientation = strand,
    stringsAsFactors = FALSE
  )
}

castillo_b4c_complement <- function(base) {
  map <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
  out <- unname(map[toupper(as.character(base))])
  out[is.na(out)] <- NA_character_
  out
}

castillo_b4c_canonical_base <- function(base, orientation) {
  ifelse(orientation == "-", castillo_b4c_complement(base), as.character(base))
}

castillo_b4c_extract_events <- function(trace_data, projection, reference, frozen, metadata) {
  if (!nrow(projection)) return(data.frame())
  projection <- projection[projection$called_base_index >= 1L &
    projection$called_base_index <= length(trace_data$called_bases), , drop = FALSE]
  if (!nrow(projection) || anyDuplicated(projection$reference_position))
    stop("Projection is empty or not one-to-one in reference coordinates")
  lo <- min(projection$called_base_index)
  hi <- max(projection$called_base_index)
  projection$distance_from_analysis_edge <- pmin(projection$called_base_index - lo,
    hi - projection$called_base_index)
  read_mean <- mean(trace_data$qualities[unique(projection$called_base_index)], na.rm = TRUE)
  rows <- lapply(seq_len(nrow(projection)), function(j) {
    index <- projection$called_base_index[[j]]
    signal <- peak_signal_metrics(trace_data$trace, trace_data$peak_locations[[index]],
      trace_data$called_bases[[index]], frozen$neighborhood_QC$window_points,
      frozen$background_QC$window_points, frozen$background_QC$exclusion_points)
    quality <- flank_quality_metrics(trace_data$qualities, index, 5L)
    flank_indices <- setdiff(max(1L, index - 5L):min(length(trace_data$qualities), index + 5L), index)
    repeat_info <- detect_repeat_context(reference, projection$reference_position[[j]], 10L, 4L, 3L)
    cbind(data.frame(
      filename = metadata$filename, condition_id = metadata$condition_id,
      condition_family = metadata$condition_family, replicate = as.integer(metadata$replicate),
      orientation = projection$orientation[[j]], reference_position = projection$reference_position[[j]],
      called_base_index = index, base_quality = trace_data$qualities[[index]],
      local_median_quality = quality$local_median_quality,
      flanking_median_quality = median(trace_data$qualities[flank_indices], na.rm = TRUE),
      read_analysis_region_mean_quality = read_mean,
      distance_from_analysis_edge = projection$distance_from_analysis_edge[[j]],
      projected = TRUE, repeat_context = repeat_info$repeat_context,
      is_repeat_region = repeat_info$is_repeat_region,
      stringsAsFactors = FALSE
    ), signal)
  })
  do.call(rbind, rows)
}

castillo_b4c_apply_frozen <- function(events, frozen) {
  if (!all(c("projected", "filename", "reference_position") %in% names(events)))
    stop("Castillo event schema is incomplete before Frozen v3 classification")
  event_key <- paste(events$filename, events$reference_position, sep = "\t")
  if (anyDuplicated(event_key))
    stop("Castillo projected event coordinates are not one-to-one within AB1 files")
  analysis_scope <- events$projected %in% TRUE
  detection <- frozen_v3_detection_scoped(events, frozen, analysis_scope)
  events$callable <- detection$callable
  events$candidate <- detection$candidate
  events$high_confidence <- detection$high
  events$classification <- ifelse(!events$callable, "NOT_EVALUABLE",
    ifelse(events$candidate, "CANDIDATE_CHROMATOGRAPHIC_SIGNAL", "NON_CANDIDATE"))
  events$confidence_class <- ifelse(events$high_confidence, "HIGH_CONFIDENCE",
    ifelse(events$candidate, "CANDIDATE", "NONE"))
  events
}

castillo_b4c_non_evaluable_reason <- function(event, frozen) {
  reasons <- character()
  if (!is.finite(event$local_median_quality) ||
      event$local_median_quality < frozen$candidate$minimum_local_median_quality)
    reasons <- c(reasons, "LOCAL_MEDIAN_QUALITY")
  if (!is.finite(event$read_analysis_region_mean_quality) ||
      event$read_analysis_region_mean_quality < frozen$candidate$minimum_read_analysis_region_mean_quality)
    reasons <- c(reasons, "READ_MEAN_QUALITY")
  if (!is.finite(event$distance_from_analysis_edge) ||
      event$distance_from_analysis_edge < frozen$candidate$minimum_distance_from_analysis_edge)
    reasons <- c(reasons, "ANALYSIS_EDGE")
  if (!length(reasons)) "FROZEN_CLASSIFICATION_UNAVAILABLE" else paste(reasons, collapse = ";")
}

castillo_b4c_wilson <- function(successes, trials, conf.level = 0.95) {
  if (!trials) return(c(fraction = NA_real_, CI_low = NA_real_, CI_high = NA_real_))
  z <- qnorm(1 - (1 - conf.level) / 2)
  p <- successes / trials
  denominator <- 1 + z^2 / trials
  center <- (p + z^2 / (2 * trials)) / denominator
  half <- z * sqrt(p * (1 - p) / trials + z^2 / (4 * trials^2)) / denominator
  c(fraction = p, CI_low = max(0, center - half), CI_high = min(1, center + half))
}

castillo_b4c_site_status <- function(n_evaluable, n_candidate) {
  if (n_evaluable != 3L) return("NOT_PRIMARY_EVALUABLE")
  if (n_candidate >= 2L) "REPRODUCED_SITE" else if (n_candidate == 1L) "PARTIAL_SITE" else "NOT_REPRODUCED_SITE"
}

castillo_b4c_safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L)
    return(data.frame(n = sum(ok), rho = NA_real_, p_value = NA_real_))
  test <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(n = sum(ok), rho = unname(test$estimate), p_value = test$p.value)
}
