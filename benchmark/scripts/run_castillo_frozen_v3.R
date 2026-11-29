#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) stop("B4c accepts no runtime parameter or alternative configuration")
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]
root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), "../.."))

source(file.path(root, "R/abif_trace.R"))
source(file.path(root, "R/variant_validation.R"))
source(file.path(root, "R/heteroplasmy_screen.R"))
source(file.path(root, "R/alignment.R"))
source(file.path(root, "R/post_alignment_qc.R"))
source(file.path(root, "R/phfinder_calibration.R"))
source(file.path(root, "R/phfinder_calibration_v2.R"))
source(file.path(root, "R/heteroplasmy_final_freeze.R"))
source(file.path(root, "R/phfinder_locked_evaluation.R"))
source(file.path(root, "R/frozen_v3_portable_detection.R"))
source(file.path(root, "R/castillo_frozen_v3_execution.R"))

base <- file.path(root, "benchmark/external/castillo")
results <- file.path(root, "benchmark/results/castillo")
figures <- file.path(root, "benchmark/figures/castillo")
report_path <- file.path(root, "benchmark/reports/castillo_b4c_frozen_v3_execution_report.md")
dir.create(results, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, recursive = TRUE, showWarnings = FALSE)

rd <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
frozen_path <- file.path(root, "benchmark/config/heteroplasmy_screen_frozen_v3.yml")
lock_path <- file.path(base, "castillo_b4b_hash_lock.tsv")
host_provenance_path <- file.path(root, "benchmark/config/castillo_b4c_host_provenance.tsv")
host_provenance_lock <- rd(host_provenance_path)
if (nrow(host_provenance_lock) != 1L) stop("Invalid B4c host-provenance lock")
host_provenance <- castillo_b4c_host_provenance(host_provenance_lock$b4b_lock_commit_sha,
  host_provenance_lock$b4b_lock_branch)
b4b_lock_commit_sha <- host_provenance$b4b_lock_commit_sha
b4c_execution_commit_sha <- host_provenance$b4c_execution_commit_sha
current_branch <- host_provenance$b4c_execution_branch

# Mandatory pre-execution verification. Nothing below reads an AB1 until this
# table is complete and every match is TRUE.
preflight <- castillo_b4c_verify_locks(root)
preflight_path <- file.path(results, "castillo_b4c_preexecution_verification.tsv")
castillo_b4c_write_tsv(preflight, preflight_path)
if (!all(preflight$match)) stop("Pre-execution verification failed")
frozen_sha_before <- castillo_b4c_sha256(frozen_path)
assert_final_frozen_config(frozen_path, root, frozen_sha_before, "V2_154")

reference_path <- file.path(root, "assets/reference/NC_012920.1.fasta")
reference_lock <- scan(paste0(reference_path, ".sha256"), what = character(), quiet = TRUE)[1L]
if (castillo_b4c_sha256(reference_path) != reference_lock) stop("NC_012920.1 reference hash mismatch")
reference_info <- castillo_b4c_verify_reference(reference_path)
reference <- reference_info$sequence

inventory <- rd(file.path(base, "castillo_ab1_inventory.tsv"))
design <- rd(file.path(base, "castillo_experimental_design.tsv"))
abif_qc <- rd(file.path(base, "castillo_abif_qc.tsv"))
raw_verification <- castillo_b4c_verify_raw_inventory(root, inventory, design, abif_qc)
raw_verification_path <- file.path(results, "castillo_b4c_ab1_verification.tsv")
castillo_b4c_write_tsv(raw_verification, raw_verification_path)
if (!all(raw_verification$hash_match & raw_verification$size_match & raw_verification$metadata_match))
  stop("Castillo AB1 verification failed")

frozen <- read_yaml_portable(frozen_path)
target_sites <- rd(file.path(base, "castillo_target_sites.tsv"))
if (!identical(sort(as.integer(target_sites$rCRS_position)), c(8592L, 8595L, 8599L)))
  stop("B4c accepts exactly the three B4b target sites")
minimap2_version <- trimws(system2("minimap2", "--version", stdout = TRUE))
if (!identical(minimap2_version, "2.31-r1302")) stop("Pinned minimap2 version mismatch")

# DATASET ADAPTER: read PBAS/PLOC/PCON/DATA, build PBAS FASTA, align, project.
# No signal metric or classifier is evaluated in this block.
trace_cache <- vector("list", nrow(inventory))
sequences <- character(nrow(inventory))
query_ids <- sprintf("CASTILLO_Q%03d", seq_len(nrow(inventory)))
names(query_ids) <- inventory$filename
for (i in seq_len(nrow(inventory))) {
  path <- file.path(base, inventory$relative_path[[i]])
  trace_cache[[i]] <- extract_abif_trace(path)
  sequences[[i]] <- paste(trace_cache[[i]]$called_bases, collapse = "")
}
tmp <- tempfile("castillo_b4c_")
dir.create(tmp)
fasta_path <- file.path(tmp, "called_bases.fasta")
paf_path <- file.path(tmp, "alignment.paf")
align_log <- file.path(tmp, "minimap2.log")
writeLines(castillo_b4c_fasta_lines(query_ids, sequences), fasta_path, useBytes = TRUE)
alignment_status <- system2("minimap2",
  c("-x", "sr", "-c", "--cs=short", "--secondary=yes", "-N", "20", reference_path, fasta_path),
  stdout = paf_path, stderr = align_log)
if (!identical(alignment_status, 0L)) stop("Pinned minimap2 alignment failed")
paf <- castillo_b4c_parse_paf(readLines(paf_path, warn = FALSE))

event_parts <- vector("list", nrow(inventory))
projection_parts <- vector("list", nrow(inventory))
alignment_summary <- vector("list", nrow(inventory))
for (i in seq_len(nrow(inventory))) {
  filename <- inventory$filename[[i]]
  d <- design[match(filename, design$ab1_filename), , drop = FALSE]
  selected <- castillo_b4c_select_alignment(paf, query_ids[[filename]])
  if (selected$status == "ALIGNED") {
    projection <- castillo_b4c_projection_from_paf(selected$row)
    if (anyDuplicated(projection$reference_position) || anyDuplicated(projection$called_base_index))
      stop("Non-unique Castillo coordinate projection: ", filename)
    projection_parts[[i]] <- transform(projection, filename = filename,
      condition_id = d$condition_id, replicate = as.integer(d$replicate))
    event_parts[[i]] <- castillo_b4c_extract_events(trace_cache[[i]], projection, reference, frozen,
      data.frame(filename = filename, condition_id = d$condition_id,
        condition_family = d$condition_family, replicate = d$replicate))
    alignment_summary[[i]] <- data.frame(filename = filename, condition_id = d$condition_id,
      replicate = as.integer(d$replicate), alignment_status = "ALIGNED",
      orientation = selected$row$orientation, reference_start = selected$row$reference_start0 + 1L,
      reference_end = selected$row$reference_end0, mapq = selected$row$mapq,
      aligned_reference_bases = nrow(projection), stringsAsFactors = FALSE)
  } else {
    projection_parts[[i]] <- data.frame()
    event_parts[[i]] <- data.frame()
    alignment_summary[[i]] <- data.frame(filename = filename, condition_id = d$condition_id,
      replicate = as.integer(d$replicate), alignment_status = selected$status,
      orientation = NA_character_, reference_start = NA_integer_, reference_end = NA_integer_,
      mapq = NA_integer_, aligned_reference_bases = 0L, stringsAsFactors = FALSE)
  }
}
alignment_summary <- do.call(rbind, alignment_summary)
projection <- do.call(rbind, projection_parts[vapply(projection_parts, nrow, integer(1)) > 0L])
events <- do.call(rbind, event_parts[vapply(event_parts, nrow, integer(1)) > 0L])
if (!nrow(events)) stop("No Castillo positions were projected")

# FROZEN V3 CLASSIFIER: historical exact-PLOC metrics are already present in
# events; v2_detection() applies only the locked Frozen v3 specification.
events <- castillo_b4c_apply_frozen(events, frozen)
events$raw_trace_major_base <- events$major_base
events$raw_trace_minor_base <- events$minor_base
events$canonical_major_base <- castillo_b4c_canonical_base(events$major_base, events$orientation)
events$canonical_minor_base <- castillo_b4c_canonical_base(events$minor_base, events$orientation)
all_positions_path <- file.path(results, "castillo_b4c_all_position_results.tsv")
castillo_b4c_write_tsv(events, all_positions_path)

# Build all 102 x 3 projection/target records. Expected edited alleles are not
# joined until after the complete blinded classification above.
target_grid <- merge(design, target_sites, by = NULL)
target_grid <- target_grid[order(target_grid$condition_id, target_grid$replicate,
  target_grid$rCRS_position), , drop = FALSE]
if (!all(c("filename", "reference_position") %in% names(events)))
  stop("Castillo event schema lacks filename or reference_position")
event_key <- paste(events$filename, events$reference_position, sep = "\t")
target_key <- paste(target_grid$ab1_filename, target_grid$rCRS_position, sep = "\t")
hit <- match(target_key, event_key)
projection_key <- paste(projection$filename, projection$reference_position, sep = "\t")
if (!identical(!is.na(hit), target_key %in% projection_key))
  stop("Target-event matching is inconsistent with the independent coordinate projection")
projection_rows <- data.frame(
  filename = target_grid$ab1_filename, condition_id = target_grid$condition_id,
  replicate = as.integer(target_grid$replicate),
  orientation = ifelse(is.na(hit), alignment_summary$orientation[match(target_grid$ab1_filename, alignment_summary$filename)], events$orientation[hit]),
  alignment_status = alignment_summary$alignment_status[match(target_grid$ab1_filename, alignment_summary$filename)],
  rCRS_position = as.integer(target_grid$rCRS_position),
  trace_base_index = events$called_base_index[hit], reference_base = target_grid$reference_base,
  projected_called_base = events$called_base[hit],
  projection_status = ifelse(is.na(hit),
    ifelse(alignment_summary$alignment_status[match(target_grid$ab1_filename, alignment_summary$filename)] == "AMBIGUOUS", "AMBIGUOUS", "NOT_PROJECTED"),
    "PROJECTED"),
  stringsAsFactors = FALSE
)
projection_path <- file.path(results, "castillo_b4c_coordinate_projection.tsv")
castillo_b4c_write_tsv(projection_rows, projection_path)

target_results <- data.frame(
  filename = target_grid$ab1_filename, condition_id = target_grid$condition_id,
  condition_family = target_grid$condition_family, replicate = as.integer(target_grid$replicate),
  target_id = target_grid$target_id, rCRS_position = as.integer(target_grid$rCRS_position),
  reference_base = target_grid$reference_base,
  evaluability_status = ifelse(!is.na(hit) & events$callable[hit], "EVALUABLE", "NOT_EVALUABLE"),
  non_evaluable_reason = NA_character_, candidate = as.logical(NA), high_confidence = as.logical(NA),
  main_ratio = events$exact_PLOC_minor_to_major_ratio[hit],
  minor_peak_fraction = events$exact_PLOC_minor_peak_fraction[hit],
  local_median_quality = events$local_median_quality[hit],
  read_mean_quality = events$read_analysis_region_mean_quality[hit],
  raw_trace_major_base = events$raw_trace_major_base[hit],
  raw_trace_minor_base = events$raw_trace_minor_base[hit],
  canonical_major_base = events$canonical_major_base[hit],
  canonical_minor_base = events$canonical_minor_base[hit],
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(target_results))) {
  if (target_results$evaluability_status[[i]] == "EVALUABLE") {
    target_results$candidate[[i]] <- events$candidate[[hit[[i]]]]
    target_results$high_confidence[[i]] <- events$high_confidence[[hit[[i]]]]
  } else if (is.na(hit[[i]])) {
    target_results$non_evaluable_reason[[i]] <- projection_rows$projection_status[[i]]
  } else {
    target_results$non_evaluable_reason[[i]] <- castillo_b4c_non_evaluable_reason(events[hit[[i]], ], frozen)
  }
}
event_map <- rd(file.path(base, "castillo_expected_event_map.tsv"))
map_key <- paste(event_map$condition_id, event_map$rCRS_position, sep = "\t")
target_map_hit <- match(paste(target_results$condition_id, target_results$rCRS_position, sep = "\t"), map_key)
if (anyNA(target_map_hit)) stop("Expected-event map join failed after classification")
target_results$external_expectation_class <- event_map$external_expectation_class[target_map_hit]
target_results$expected_edited_base <- event_map$expected_edited_base[target_map_hit]
target_results$analysis_role <- event_map$analysis_role[target_map_hit]
target_path <- file.path(results, "castillo_b4c_target_site_results.tsv")
castillo_b4c_write_tsv(target_results, target_path)

condition_site <- do.call(rbind, lapply(split(target_results,
  interaction(target_results$condition_id, target_results$target_id, drop = TRUE)), function(x) {
  n_evaluable <- sum(x$evaluability_status == "EVALUABLE")
  n_candidate <- sum(x$candidate %in% TRUE, na.rm = TRUE)
  n_high <- sum(x$high_confidence %in% TRUE, na.rm = TRUE)
  data.frame(condition_id = x$condition_id[[1L]], condition_family = x$condition_family[[1L]],
    target_id = x$target_id[[1L]], rCRS_position = x$rCRS_position[[1L]],
    external_expectation_class = x$external_expectation_class[[1L]], analysis_role = x$analysis_role[[1L]],
    n_evaluable_replicates = n_evaluable, n_candidate_replicates = n_candidate,
    n_high_confidence_replicates = n_high,
    candidate_replication_status = castillo_b4c_site_status(n_evaluable, n_candidate),
    high_confidence_reproduced_site = n_evaluable == 3L && n_high >= 2L,
    stringsAsFactors = FALSE)
}))
condition_site <- condition_site[order(condition_site$condition_id, condition_site$rCRS_position), ]
rownames(condition_site) <- NULL
condition_site_path <- file.path(results, "castillo_b4c_condition_site_results.tsv")
castillo_b4c_write_tsv(condition_site, condition_site_path)

editor_ids <- sort(unique(event_map$condition_id[event_map$condition_primary_eligible]))
condition_results <- do.call(rbind, lapply(editor_ids, function(id) {
  x <- condition_site[condition_site$condition_id == id, , drop = FALSE]
  primary_evaluable <- nrow(x) == 3L && all(x$n_evaluable_replicates == 3L)
  n_reproduced <- sum(x$candidate_replication_status == "REPRODUCED_SITE")
  n_high <- sum(x$high_confidence_reproduced_site)
  data.frame(condition_id = id, condition_family = x$condition_family[[1L]],
    primary_evaluable = primary_evaluable, n_reproduced_sites = n_reproduced,
    condition_recovery_status = if (!primary_evaluable) "NOT_PRIMARY_EVALUABLE" else
      if (n_reproduced >= 1L) "CONDITION_RECOVERED" else "CONDITION_NOT_RECOVERED",
    n_high_confidence_reproduced_sites = n_high,
    condition_has_high_confidence_reproduced_site = n_high >= 1L,
    lower_bound_recovery_status = if (n_reproduced >= 1L) "CONDITION_RECOVERED" else "CONDITION_NOT_RECOVERED",
    stringsAsFactors = FALSE)
}))
condition_results_path <- file.path(results, "castillo_b4c_condition_results.tsv")
castillo_b4c_write_tsv(condition_results, condition_results_path)

n_primary_evaluable <- sum(condition_results$primary_evaluable)
n_recovered <- sum(condition_results$condition_recovery_status == "CONDITION_RECOVERED")
ci <- castillo_b4c_wilson(n_recovered, n_primary_evaluable)
lower_n <- sum(condition_results$lower_bound_recovery_status == "CONDITION_RECOVERED")
lower_ci <- castillo_b4c_wilson(lower_n, nrow(condition_results))
primary <- data.frame(
  analysis = c("PRIMARY_COMPLETE_EVALUABLE", "LOWER_BOUND_ROBUSTNESS"),
  n_editor_conditions = 32L,
  denominator = c(n_primary_evaluable, nrow(condition_results)),
  n_recovered = c(n_recovered, lower_n),
  n_not_recovered = c(n_primary_evaluable - n_recovered, nrow(condition_results) - lower_n),
  fraction = c(ci[["fraction"]], lower_ci[["fraction"]]),
  Wilson_CI_low = c(ci[["CI_low"]], lower_ci[["CI_low"]]),
  Wilson_CI_high = c(ci[["CI_high"]], lower_ci[["CI_high"]]),
  interpretation = c("condition-level target-region recovery fraction",
    "technical non-evaluability treated as absence of recovery in a labeled lower bound"),
  stringsAsFactors = FALSE
)
primary_path <- file.path(results, "castillo_b4c_primary_endpoint.tsv")
castillo_b4c_write_tsv(primary, primary_path)

editor_site <- condition_site[condition_site$external_expectation_class ==
  "EDITOR_CONDITION_PRESPECIFIED_TARGET_SITE", , drop = FALSE]
site_specific <- do.call(rbind, lapply(split(editor_site,
  interaction(editor_site$condition_family, editor_site$target_id, drop = TRUE)), function(x) {
  data.frame(condition_family = x$condition_family[[1L]], target_id = x$target_id[[1L]],
    rCRS_position = x$rCRS_position[[1L]], n_condition_sites = nrow(x),
    n_evaluable_condition_sites = sum(x$n_evaluable_replicates == 3L),
    n_0_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 0L),
    n_1_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 1L),
    n_2_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 2L),
    n_3_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 3L),
    n_reproduced_site = sum(x$candidate_replication_status == "REPRODUCED_SITE"),
    n_partial_site = sum(x$candidate_replication_status == "PARTIAL_SITE"),
    n_not_reproduced_site = sum(x$candidate_replication_status == "NOT_REPRODUCED_SITE"),
    n_not_primary_evaluable = sum(x$candidate_replication_status == "NOT_PRIMARY_EVALUABLE"),
    stringsAsFactors = FALSE)
}))
site_specific <- site_specific[order(site_specific$rCRS_position, site_specific$condition_family), ]
site_specific_path <- file.path(results, "castillo_b4c_site_specific_summary.tsv")
castillo_b4c_write_tsv(site_specific, site_specific_path)

candidate_events <- sum(target_results$external_expectation_class ==
  "EDITOR_CONDITION_PRESPECIFIED_TARGET_SITE" & target_results$candidate %in% TRUE, na.rm = TRUE)
high_events <- sum(target_results$external_expectation_class ==
  "EDITOR_CONDITION_PRESPECIFIED_TARGET_SITE" & target_results$high_confidence %in% TRUE, na.rm = TRUE)
high_summary <- data.frame(candidate_events = candidate_events, high_confidence_events = high_events,
  high_confidence_fraction_among_candidates = if (candidate_events) high_events / candidate_events else NA_real_,
  conditions_0_high_confidence_reproduced_sites = sum(condition_results$n_high_confidence_reproduced_sites == 0L),
  conditions_1_high_confidence_reproduced_sites = sum(condition_results$n_high_confidence_reproduced_sites == 1L),
  conditions_2_high_confidence_reproduced_sites = sum(condition_results$n_high_confidence_reproduced_sites == 2L),
  conditions_3_high_confidence_reproduced_sites = sum(condition_results$n_high_confidence_reproduced_sites == 3L),
  stringsAsFactors = FALSE)
high_path <- file.path(results, "castillo_b4c_high_confidence_summary.tsv")
castillo_b4c_write_tsv(high_summary, high_path)

controls <- condition_site[condition_site$external_expectation_class == "EXPERIMENTAL_CONTROL_SITE", ]
control_summary <- do.call(rbind, lapply(split(controls, controls$condition_family), function(x) {
  trace_x <- target_results[target_results$condition_family == x$condition_family, ]
  n_eval <- sum(trace_x$evaluability_status == "EVALUABLE")
  data.frame(condition_family = x$condition_family[[1L]], interpretation = "EXPERIMENTAL_CONTROL_ONLY",
    n_trace_sites = nrow(trace_x), n_evaluable = n_eval,
    n_candidate = sum(trace_x$candidate %in% TRUE, na.rm = TRUE),
    n_high_confidence = sum(trace_x$high_confidence %in% TRUE, na.rm = TRUE),
    experimental_control_candidate_rate = if (n_eval) sum(trace_x$candidate %in% TRUE, na.rm = TRUE) / n_eval else NA_real_,
    n_0_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 0L),
    n_1_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 1L),
    n_2_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 2L),
    n_3_of_3 = sum(x$n_evaluable_replicates == 3L & x$n_candidate_replicates == 3L),
    stringsAsFactors = FALSE)
}))
control_path <- file.path(results, "castillo_b4c_experimental_control_summary.tsv")
castillo_b4c_write_tsv(control_summary, control_path)

target_positions <- c(8592L, 8595L, 8599L)
background <- events[!events$reference_position %in% target_positions, , drop = FALSE]
burden_row <- function(label, x) {
  callable <- sum(x$callable)
  candidates <- sum(x$candidate)
  high <- sum(x$high_confidence)
  data.frame(scope = label, callable_positions = callable, candidate_signals = candidates,
    high_confidence_signals = high,
    candidate_burden_per_1000_callable_positions = if (callable) 1000 * candidates / callable else NA_real_,
    high_confidence_burden_per_1000_callable_positions = if (callable) 1000 * high / callable else NA_real_,
    stringsAsFactors = FALSE)
}
background_burden <- burden_row("GLOBAL", background)
for (family in c("DDCBE", "ALPHA_DDCBE", "UNTREATED_CONTROL", "TALE_FREE_SDDDATOX_CONTROL"))
  background_burden <- rbind(background_burden, burden_row(family,
    background[background$condition_family == family, , drop = FALSE]))
background_path <- file.path(results, "castillo_b4c_background_burden.tsv")
castillo_b4c_write_tsv(background_burden, background_path)

evidence <- rd(file.path(base, "castillo_published_editing_evidence.tsv"))
target_evaluable <- target_results[target_results$evaluability_status == "EVALUABLE", ]
if (!nrow(target_evaluable)) {
  condition_median <- data.frame(condition_id = character(),
    condition_target_region_median_main_ratio = numeric(), stringsAsFactors = FALSE)
} else {
  condition_median <- aggregate(main_ratio ~ condition_id, target_evaluable, median)
  names(condition_median)[[2L]] <- "condition_target_region_median_main_ratio"
}
editr <- merge(evidence, condition_results, by = "condition_id", all.x = TRUE)
editr <- merge(editr, condition_median, by = "condition_id", all.x = TRUE)
cor_sites <- castillo_b4c_safe_spearman(editr$published_value, editr$n_reproduced_sites)
cor_ratio <- castillo_b4c_safe_spearman(editr$published_value, editr$condition_target_region_median_main_ratio)
editr_cor <- rbind(
  data.frame(analysis = "PUBLISHED_CONDITION_MEAN_VS_N_REPRODUCED_SITES", cor_sites),
  data.frame(analysis = "PUBLISHED_CONDITION_MEAN_VS_CONDITION_TARGET_REGION_MEDIAN_MAIN_RATIO", cor_ratio)
)
editr_cor_path <- file.path(results, "castillo_b4c_published_editr_correlations.tsv")
castillo_b4c_write_tsv(editr_cor, editr_cor_path)
editr_descriptive <- do.call(rbind, lapply(split(editr, editr$condition_recovery_status), function(x)
  data.frame(condition_recovery_status = x$condition_recovery_status[[1L]], n = nrow(x),
    published_EditR_mean = mean(x$published_value), published_EditR_median = median(x$published_value),
    stringsAsFactors = FALSE)))
editr_descriptive_path <- file.path(results, "castillo_b4c_published_editr_by_recovery.tsv")
castillo_b4c_write_tsv(editr_descriptive, editr_descriptive_path)

# Publication figures are generated only from completed output tables.
heat <- editor_site
heat$replication <- ifelse(heat$n_evaluable_replicates == 3L,
  paste0(heat$n_candidate_replicates, "/3"), "NOT_EVALUABLE")
heat$replication <- factor(heat$replication, levels = c("0/3", "1/3", "2/3", "3/3", "NOT_EVALUABLE"))
heat$target_label <- factor(heat$target_id, levels = c("ATP6_C7", "ATP6_C10", "ATP6_C14"),
  labels = c("C7 / m.8592", "C10 / m.8595", "C14 / m.8599"))
heat$condition_id <- factor(heat$condition_id, levels = rev(sort(unique(heat$condition_id))))
palette <- c("0/3" = "#E5E5E5", "1/3" = "#F0E442", "2/3" = "#56B4E9",
  "3/3" = "#0072B2", "NOT_EVALUABLE" = "#CC79A7")
p1 <- ggplot2::ggplot(heat, ggplot2::aes(.data$target_label, .data$condition_id, fill = .data$replication)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.25) +
  ggplot2::geom_text(ggplot2::aes(label = .data$replication), size = 2.2) +
  ggplot2::scale_fill_manual(values = palette, drop = FALSE) +
  ggplot2::labs(x = "Prespecified MT-ATP6 site", y = "Editor-treated condition",
    fill = "Candidate replicates", title = "Castillo target-site candidate replication",
    subtitle = "A reproduced site requires candidate signal in ≥2 of 3 replicates") +
  ggplot2::theme_bw(base_size = 10) + ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom")
ggplot2::ggsave(file.path(figures, "figure_b4c_1_condition_target_recovery_heatmap.png"), p1,
  width = 7.5, height = 10, dpi = 300)
ggplot2::ggsave(file.path(figures, "figure_b4c_1_condition_target_recovery_heatmap.pdf"), p1,
  width = 7.5, height = 10)

rho_ratio <- editr_cor$rho[editr_cor$analysis ==
  "PUBLISHED_CONDITION_MEAN_VS_CONDITION_TARGET_REGION_MEDIAN_MAIN_RATIO"]
p2 <- ggplot2::ggplot(editr, ggplot2::aes(.data$published_value,
  .data$condition_target_region_median_main_ratio, color = .data$condition_family)) +
  ggplot2::geom_point(size = 2.4, alpha = 0.85) +
  ggplot2::scale_color_manual(values = c(DDCBE = "#0072B2", ALPHA_DDCBE = "#D55E00")) +
  ggplot2::labs(x = "Published condition-mean Sanger/EditR editing (%)",
    y = "Condition target-region median Main Ratio", color = "Condition family",
    title = "Published chromatographic estimate and Frozen v3 signal",
    subtitle = sprintf("Spearman rho = %s; same-domain secondary comparison",
      ifelse(is.finite(rho_ratio), sprintf("%.3f", rho_ratio), "not estimable"))) +
  ggplot2::theme_bw(base_size = 11) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom")
ggplot2::ggsave(file.path(figures, "figure_b4c_2_editr_vs_main_ratio.png"), p2,
  width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(figures, "figure_b4c_2_editr_vs_main_ratio.pdf"), p2,
  width = 7, height = 5)

not_evaluable <- target_results[target_results$evaluability_status == "NOT_EVALUABLE",
  c("filename", "condition_id", "replicate", "target_id", "rCRS_position", "non_evaluable_reason")]
not_evaluable_path <- file.path(results, "castillo_b4c_not_evaluable_trace_sites.tsv")
castillo_b4c_write_tsv(not_evaluable, not_evaluable_path)

primary_row <- primary[primary$analysis == "PRIMARY_COMPLETE_EVALUABLE", ]
report <- c(
  "# Castillo B4c Frozen v3 execution report", "",
  "## 1. Pre-execution integrity verification", "",
  sprintf("All %d B4b/Frozen v3 SHA256 checks matched before any AB1 was opened.", nrow(preflight)),
  sprintf("B4b protocol-lock commit: `%s`. B4c execution-code commit: `%s` on branch `%s`.",
    b4b_lock_commit_sha, b4c_execution_commit_sha, current_branch), "",
  "## 2. Dataset", "",
  sprintf("The locked inventory contained %d AB1 files; all %d file hashes, sizes, condition assignments, replicate labels, and B4a ABIF statuses matched.", nrow(inventory), nrow(inventory)), "",
  "## 3. Frozen v3 lock", "",
  sprintf("Frozen v3 SHA256 before execution was `%s`. No alternative configuration was evaluated.", frozen_sha_before), "",
  "## 4. Dataset adapter", "",
  "The dataset adapter parsed PBAS/PLOC/PCON/DATA, aligned called sequences with the project's pinned minimap2 command, inferred orientation, and projected rCRS coordinates. It did not define signal thresholds or classifications. Exact-PLOC metrics and candidate/high-confidence calls were produced by the existing historical functions under Frozen v3.", "",
  "## 5. Coordinate projection", "",
  sprintf("Of %d prespecified trace-sites, %d were projected, %d were not projected, and %d were ambiguous.", nrow(projection_rows), sum(projection_rows$projection_status == "PROJECTED"), sum(projection_rows$projection_status == "NOT_PROJECTED"), sum(projection_rows$projection_status == "AMBIGUOUS")), "",
  "## 6. Evaluability", "",
  sprintf("There were %d evaluable and %d technically non-evaluable trace-sites. Technical non-evaluability is not a biological classification.", sum(target_results$evaluability_status == "EVALUABLE"), sum(target_results$evaluability_status == "NOT_EVALUABLE")), "",
  "## 7. Target-site Frozen v3 classifications", "",
  sprintf("Across evaluable prespecified trace-sites, %d candidate chromatographic signals and %d high-confidence signals were recorded.", sum(target_results$candidate %in% TRUE, na.rm = TRUE), sum(target_results$high_confidence %in% TRUE, na.rm = TRUE)), "",
  "## 8. Replicate consistency", "",
  "All 96 editor condition-sites retain their exact 0/3, 1/3, 2/3, or 3/3 candidate-replicate counts. A reproduced target site requires candidate signal in at least two of three replicates.", "",
  "## 9. Primary condition-level endpoint", "",
  sprintf("The primary complete-evaluable analysis included %d of 32 editor-treated conditions. %d were CONDITION_RECOVERED and %d were CONDITION_NOT_RECOVERED. The condition-level target-region recovery fraction was %.6f (Wilson 95%% CI %.6f–%.6f).", primary_row$denominator, primary_row$n_recovered, primary_row$n_not_recovered, primary_row$fraction, primary_row$Wilson_CI_low, primary_row$Wilson_CI_high), "",
  "## 10. Site-specific secondary results", "",
  "C7/m.8592, C10/m.8595, and C14/m.8599 results are reported separately by DdCBE family in `castillo_b4c_site_specific_summary.tsv`. These are secondary technical summaries; site-level positive truth is unavailable.", "",
  "## 11. High-confidence tier", "",
  sprintf("Among %d editor target-site candidate events, %d met the unchanged high-confidence definition (fraction %.6f).", candidate_events, high_events, high_summary$high_confidence_fraction_among_candidates), "",
  "## 12. Experimental controls", "",
  "UC and SC are reported only as experimental controls. Candidate counts and experimental-control candidate rates are descriptive.", "",
  "## 13. Background candidate burden", "",
  sprintf("Outside the three prespecified sites, the global candidate burden was %.6f per 1,000 callable positions and the high-confidence burden was %.6f per 1,000 callable positions.", background_burden$candidate_burden_per_1000_callable_positions[1], background_burden$high_confidence_burden_per_1000_callable_positions[1]), "",
  "## 14. Published EditR secondary concordance", "",
  sprintf("The locked condition-mean EditR comparison with n_reproduced_sites had Spearman rho %s (n=%d); comparison with condition target-region median Main Ratio had rho %s (n=%d). Both are same-domain chromatographic comparisons.", ifelse(is.finite(cor_sites$rho), sprintf("%.6f", cor_sites$rho), "not estimable"), cor_sites$n, ifelse(is.finite(cor_ratio$rho), sprintf("%.6f", cor_ratio$rho), "not estimable"), cor_ratio$n), "",
  "## 15. Lower-bound robustness if needed", "",
  sprintf("The labeled lower-bound robustness result was %d/%d (%.6f); technical non-evaluability was treated only as absence of recovery for this bound.", lower_n, nrow(condition_results), lower_ci[["fraction"]]), "",
  "## 16. Limitations", "",
  "The published EditR evidence is condition-level and chromatographic, not independent site-resolved molecular evidence. UC/SC are experimental controls. Trace-sites within conditions are dependent, and technical non-evaluability cannot establish absence of editing.", "",
  "## 17. Locked claims", "",
  "This execution supports reporting of candidate chromatographic signal, prespecified target-site recovery, condition-level target-region recovery, reproduced target sites, replicate consistency, high-confidence chromatographic support, and external technical replication. No threshold, endpoint, or Frozen v3 rule was changed.", "",
  "## 18. What is deferred to B4d", "",
  "NGS comparison is deferred to B4d and was not used for classification, evaluability, endpoint construction, or exclusion in B4c."
)
dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)
writeLines(report, report_path, useBytes = TRUE)

frozen_sha_after <- castillo_b4c_sha256(frozen_path)
if (frozen_sha_after != frozen_sha_before) stop("Frozen v3 changed during B4c")
postflight <- castillo_b4c_verify_locks(root)
if (!all(postflight$match) || !identical(postflight, preflight))
  stop("A B4b/Frozen v3 content lock changed during B4c")

output_paths <- c(
  preexecution_verification = preflight_path, ab1_verification = raw_verification_path,
  coordinate_projection = projection_path, all_position_results = all_positions_path,
  target_site_results = target_path, condition_site_results = condition_site_path,
  condition_results = condition_results_path, primary_endpoint = primary_path,
  site_specific_summary = site_specific_path, high_confidence_summary = high_path,
  experimental_control_summary = control_path, background_burden = background_path,
  published_editr_correlations = editr_cor_path, published_editr_by_recovery = editr_descriptive_path,
  not_evaluable_trace_sites = not_evaluable_path, execution_report = report_path,
  figure_1_png = file.path(figures, "figure_b4c_1_condition_target_recovery_heatmap.png"),
  figure_1_pdf = file.path(figures, "figure_b4c_1_condition_target_recovery_heatmap.pdf"),
  figure_2_png = file.path(figures, "figure_b4c_2_editr_vs_main_ratio.png"),
  figure_2_pdf = file.path(figures, "figure_b4c_2_editr_vs_main_ratio.pdf")
)
output_hashes <- data.frame(output = names(output_paths), relative_path = sub(paste0("^", root, "/"), "", output_paths),
  sha256 = vapply(output_paths, castillo_b4c_sha256, character(1)), stringsAsFactors = FALSE)
output_hash_path <- file.path(results, "castillo_b4c_output_hashes.tsv")
castillo_b4c_write_tsv(output_hashes, output_hash_path)

manifest <- data.frame(
  stage = "B4c", b4b_lock_commit_sha = b4b_lock_commit_sha,
  b4c_execution_commit_sha = b4c_execution_commit_sha, current_branch = current_branch,
  execution_date = "2026-09-02",
  dataset_repository_commit_sha = "382b2d34ab9f078575cb6c560546207e0b45e26b",
  dataset_tree_sha = "1745a1961d6643f8116c42f30d521fab72ea8d6a",
  n_expected_ab1 = 102L, n_observed_ab1 = nrow(inventory), n_ab1_hash_matches = sum(raw_verification$hash_match),
  frozen_v3_sha256_before = frozen_sha_before, frozen_v3_sha256_after = frozen_sha_after,
  b4b_hash_lock_sha256 = castillo_b4c_sha256(lock_path),
  reference_sha256 = castillo_b4c_sha256(reference_path), output_hash_manifest_sha256 = castillo_b4c_sha256(output_hash_path),
  minimap2_version = minimap2_version,
  container_image_sha256 = castillo_b4c_sha256(file.path(root, "mtdna-sanger.sif")),
  adapter_code_sha256 = castillo_b4c_sha256(file.path(root, "R/castillo_frozen_v3_execution.R")),
  portable_detection_code_sha256 = castillo_b4c_sha256(file.path(root, "R/frozen_v3_portable_detection.R")),
  portability_repair_lock_sha256 = castillo_b4c_sha256(file.path(root, "benchmark/config/castillo_b4c_portability_repair_lock.yml")),
  execution_script_sha256 = castillo_b4c_sha256(file.path(root, "benchmark/scripts/run_castillo_frozen_v3.R")),
  historical_metric_code_sha256 = castillo_b4c_sha256(file.path(root, "R/heteroplasmy_screen.R")),
  historical_detection_code_sha256 = castillo_b4c_sha256(file.path(root, "R/phfinder_calibration_v2.R")),
  pipeline_screen_executed = TRUE, retuning_performed = FALSE, thresholds_modified = FALSE,
  frozen_v3_modified = FALSE, endpoints_modified_after_results = FALSE,
  dataset_adapter_only = TRUE, b4b_lock_files_modified = FALSE,
  published_editr_used_for_classification = FALSE, ngs_used_for_classification = FALSE,
  stringsAsFactors = FALSE
)
manifest_path <- file.path(results, "castillo_b4c_execution_manifest.tsv")
castillo_b4c_write_tsv(manifest, manifest_path)

cat(sprintf("B4c locked execution complete: %d/%d primary conditions recovered; Frozen v3 unchanged.\n",
  n_recovered, n_primary_evaluable))
