phfinder_species <- function() "Megaptera novaeangliae"

exact_binomial_interval <- function(successes, trials, conf.level=0.95) {
  if (trials == 0L) return(c(estimate=NA_real_, lower=NA_real_, upper=NA_real_))
  test <- stats::binom.test(successes, trials, conf.level=conf.level)
  c(estimate=successes/trials, lower=unname(test$conf.int[1]), upper=unname(test$conf.int[2]))
}

assert_locked_partition <- function(locked, calibration, selected_map, truth) {
  if (nrow(locked) != 60L || anyDuplicated(locked$sample_id) ||
      !all(locked$partition == "locked_test")) stop("Locked partition integrity failure")
  if (length(intersect(locked$sample_id, calibration$sample_id))) stop("Calibration sample in locked test")
  if (nrow(selected_map) != 115L || !all(selected_map$sample_id %in% locked$sample_id))
    stop("Locked AB1 inventory mismatch")
  if (sum(locked$truth_positive_sample) != 18L || length(unique(truth$sample_id)) != 18L ||
      nrow(truth) != 28L || !all(truth$sample_id %in% locked$sample_id))
    stop("Locked positive-truth counts mismatch")
  invisible(TRUE)
}

frozen_v3_detection_spec <- function(config) {
  stopifnot(config$version == 3, config$selected_source_config_id == "V2_154")
  none <- function(x) if (identical(as.character(x), "none")) NULL else as.numeric(x)
  list(
    config=data.frame(config_id=config$selected_source_config_id,
      quality_model=as.character(config$candidate$quality_model),
      exact_PLOC_minor_fraction_threshold=as.numeric(config$candidate$exact_PLOC_minor_fraction_threshold),
      maximum_background_to_exact_minor_ratio=as.numeric(config$candidate$maximum_background_to_exact_minor_ratio),
      minimum_distance_from_analysis_edge=as.numeric(config$candidate$minimum_distance_from_analysis_edge),
      stringsAsFactors=FALSE),
    grid=list(
      quality_models=setNames(list(list(
        minimum_local_median_quality=as.numeric(config$candidate$minimum_local_median_quality),
        minimum_read_analysis_region_mean_quality=as.numeric(config$candidate$minimum_read_analysis_region_mean_quality),
        candidate_minimum_base_quality=none(config$candidate$candidate_minimum_base_quality),
        high_confidence_minimum_base_quality=none(config$high_confidence$high_confidence_minimum_base_quality)
      )), as.character(config$candidate$quality_model)),
      fixed=list(maximum_exact_PLOC_minor_fraction=as.numeric(config$candidate$maximum_exact_PLOC_minor_fraction)),
      high_confidence=list(
        minimum_exact_PLOC_minor_fraction=as.numeric(config$high_confidence$minimum_exact_PLOC_minor_fraction),
        minimum_local_median_quality=as.numeric(config$high_confidence$minimum_local_median_quality),
        minimum_read_analysis_region_mean_quality=as.numeric(config$high_confidence$minimum_read_analysis_region_mean_quality),
        repeats_allowed=isTRUE(config$high_confidence$repeats_allowed))))
}

locked_event_status <- function(events, truth_qc, detection) {
  event_keys <- truth_keys(events); published_keys <- truth_keys(truth_qc, TRUE)
  truth_qc$evaluable <- truth_qc$positive_event_evaluability == "evaluable"
  truth_qc$detected_candidate <- published_keys %in% event_keys[detection$candidate]
  truth_qc$detected_high_confidence <- published_keys %in% event_keys[detection$high]
  truth_qc
}

locked_sample_detection <- function(status) {
  positives <- unique(status$sample_id)
  do.call(rbind, lapply(positives, function(id) {
    x <- status[status$sample_id == id,,drop=FALSE]
    data.frame(sample_id=id, published_events=nrow(x), evaluable_events=sum(x$evaluable),
      detected_candidate=any(x$evaluable & x$detected_candidate),
      detected_high_confidence=any(x$evaluable & x$detected_high_confidence))
  }))
}

locked_candidate_burden <- function(events, detection, published_keys) {
  keys <- truth_keys(events); unmatched <- detection$candidate & !keys %in% published_keys
  make <- function(scope, id, ix) {
    callable <- sum(detection$callable[ix]); count <- sum(unmatched[ix])
    data.frame(scope=scope, identifier=id, callable_bases=callable, unmatched_candidates=count,
      unmatched_candidates_per_1000_callable_bases=if (callable) 1000*count/callable else NA_real_)
  }
  out <- list(make("global", "all_locked_test", rep(TRUE,nrow(events))))
  for (id in unique(events$sample_id)) out[[length(out)+1L]] <- make("sample",id,events$sample_id==id)
  read_id <- paste(events$sample_id,events$ab1_filename,sep="/")
  for (id in unique(read_id)) out[[length(out)+1L]] <- make("AB1",id,read_id==id)
  do.call(rbind,out)
}

bootstrap_locked_sensitivity <- function(status, replicates=1000L, seed=20260810L) {
  samples <- unique(status$sample_id); set.seed(seed)
  values <- replicate(replicates, {
    draw <- sample(samples,length(samples),replace=TRUE)
    z <- do.call(rbind,lapply(draw,function(id) status[status$sample_id==id,,drop=FALSE]))
    den <- sum(z$evaluable); c(candidate=if(den)sum(z$evaluable&z$detected_candidate)/den else NA_real_,
      high_confidence=if(den)sum(z$evaluable&z$detected_high_confidence)/den else NA_real_)
  })
  do.call(rbind,lapply(rownames(values),function(tier) data.frame(tier=tier,
    median=median(values[tier,],na.rm=TRUE),CI_2.5=unname(quantile(values[tier,],.025,na.rm=TRUE)),
    CI_97.5=unname(quantile(values[tier,],.975,na.rm=TRUE)),replicates=replicates,
    resampling_unit="biological_sample",seed=seed)))
}
