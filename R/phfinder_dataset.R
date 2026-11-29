deterministic_phfinder_split <- function(features, calibration_fraction, seed) {
  required <- c("sample_id", "truth_positive_sample", "known_sites", "number_AB1",
                "has_forward_reverse", "known_heteroplasmy_events")
  if (!all(required %in% names(features))) {
    stop("PHFinder split features are missing required columns")
  }
  if (anyDuplicated(features$sample_id)) stop("PHFinder split requires one row per sample")
  if (!is.numeric(calibration_fraction) || length(calibration_fraction) != 1L ||
      calibration_fraction <= 0 || calibration_fraction >= 1) {
    stop("calibration_fraction must be strictly between zero and one")
  }

  features <- features[order(features$sample_id), , drop = FALSE]
  set.seed(as.integer(seed))
  features$random_key <- runif(nrow(features))
  features$stratum <- ifelse(
    features$truth_positive_sample,
    paste0("positive_site_", features$known_sites),
    paste0("no_known_", pmin(features$number_AB1, 3L),
           "reads_FR", features$has_forward_reverse)
  )
  calibration <- logical(nrow(features))
  for (stratum in unique(features$stratum)) {
    indices <- which(features$stratum == stratum)
    take <- round(length(indices) * calibration_fraction)
    if (length(indices) > 1L) take <- max(1L, min(length(indices) - 1L, take))
    if (take > 0L) {
      selected <- order(features$random_key[indices])[seq_len(take)]
      calibration[indices[selected]] <- TRUE
    }
  }

  target <- round(nrow(features) * calibration_fraction)
  if (sum(calibration) > target) {
    indices <- which(calibration)
    remove <- order(features$random_key[indices], decreasing = TRUE)[seq_len(sum(calibration) - target)]
    calibration[indices[remove]] <- FALSE
  } else if (sum(calibration) < target) {
    indices <- which(!calibration)
    add <- order(features$random_key[indices])[seq_len(target - sum(calibration))]
    calibration[indices[add]] <- TRUE
  }
  features$partition <- ifelse(calibration, "calibration", "locked_test")
  features[c("random_key", "stratum")] <- NULL
  rownames(features) <- NULL
  features
}
