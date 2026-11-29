yaml_scalar <- function(x) {
  x <- trimws(x)
  if (x %in% c("true","false")) return(x=="true")
  if (x %in% c("null","~")) return(NULL)
  if (grepl("^-?[0-9]+(?:[.][0-9]+)?$",x)) return(as.numeric(x))
  if (startsWith(x,"[")&&endsWith(x,"]")) return(lapply(strsplit(substr(x,2,nchar(x)-1),",",fixed=TRUE)[[1]],yaml_scalar))
  if ((startsWith(x,"\"")&&endsWith(x,"\""))||(startsWith(x,"'")&&endsWith(x,"'"))) return(substr(x,2,nchar(x)-1))
  x
}

read_yaml_portable <- function(path) {
  if(requireNamespace("yaml",quietly=TRUE)) return(yaml::read_yaml(path))
  lines<-readLines(path,warn=FALSE);lines<-lines[!grepl("^[[:space:]]*(#|$)",lines)]
  root<-list();paths<-list(character())
  get_nested<-function(obj,keys){for(k in keys)obj<-obj[[k]];obj}
  set_nested<-function(obj,keys,value){if(length(keys)==1L){obj[[keys]]<-value;return(obj)};head<-keys[1];child<-obj[[head]];if(is.null(child))child<-list();obj[[head]]<-set_nested(child,keys[-1],value);obj}
  for(line in lines){indent<-nchar(sub("^( *)[^ ].*$","\\1",line));if(indent%%2L)stop("YAML indentation must use multiples of two spaces");level<-indent%/%2L;text<-trimws(line)
    if(startsWith(text,"- ")){parent<-paths[[level+1L]];current<-get_nested(root,parent);current[[length(current)+1L]]<-yaml_scalar(sub("^- +","",text));root<-set_nested(root,parent,current);next}
    if(!grepl("^[A-Za-z0-9_]+:",text))stop("Unsupported YAML syntax: ",text);key<-sub(":.*$","",text);raw<-sub("^[^:]+:[[:space:]]*","",text);parent<-if(level==0L)character()else paths[[level+1L]];keys<-c(parent,key);root<-set_nested(root,keys,if(nzchar(raw))yaml_scalar(raw)else list());paths[[level+2L]]<-keys
  };root
}

write_yaml_portable <- function(x,path) {
  scalar<-function(v){if(is.logical(v))tolower(as.character(v))else if(is.numeric(v))format(v,scientific=FALSE,trim=TRUE,digits=15)else paste0('"',gsub('"','\\\\"',as.character(v),fixed=TRUE),'"')}
  emit<-function(obj,indent=0L){out<-character();prefix<-strrep(" ",indent);for(key in names(obj)){value<-obj[[key]];if((is.list(value)&&is.null(names(value)))||(!is.list(value)&&length(value)>1L)){out<-c(out,paste0(prefix,key,":"),vapply(as.list(value),function(v)paste0(prefix,"  - ",scalar(v)),character(1)))}else if(is.list(value)){out<-c(out,paste0(prefix,key,":"),emit(value,indent+2L))}else out<-c(out,paste0(prefix,key,": ",scalar(value)))};out}
  writeLines(emit(x),path)
}

assert_calibration_only <- function(calibration, selected_map, selected_truth, complete_map) {
  required <- c("sample_id", "ab1_filename")
  if (!"sample_id" %in% names(calibration) || !all(required %in% names(selected_map)) ||
      !all(c("sample_id", "ab1_filename_if_explicitly_reported") %in% names(selected_truth))) {
    stop("Calibration guard received an invalid schema")
  }
  allowed_samples <- unique(calibration$sample_id)
  allowed_reads <- complete_map$ab1_filename[complete_map$sample_id %in% allowed_samples]
  forbidden_samples <- setdiff(unique(complete_map$sample_id), allowed_samples)
  forbidden_reads <- setdiff(unique(complete_map$ab1_filename), allowed_reads)
  violations <- selected_map$sample_id %in% forbidden_samples |
    selected_map$ab1_filename %in% forbidden_reads |
    !selected_map$sample_id %in% allowed_samples
  truth_violations <- selected_truth$sample_id %in% forbidden_samples |
    selected_truth$ab1_filename_if_explicitly_reported %in% forbidden_reads |
    !selected_truth$sample_id %in% allowed_samples
  if (any(violations) || any(truth_violations)) stop("Blinding violation: non-calibration record detected")
  if (anyDuplicated(calibration$sample_id)) stop("Calibration manifest has duplicate sample IDs")
  invisible(TRUE)
}

calibration_grid_phase1 <- function(grid) {
  x <- expand.grid(
    minimum_candidate_phred=unlist(grid$phase_1$minimum_candidate_phred),
    minor_peak_minimum_fraction=unlist(grid$phase_1$minor_peak_minimum_fraction),
    maximum_secondary_peak_offset=unlist(grid$phase_1$maximum_secondary_peak_offset),
    maximum_local_noise_ratio=unlist(grid$phase_1$maximum_local_noise_ratio),
    minimum_distance_from_trimmed_edge=unlist(grid$phase_1$minimum_distance_from_trimmed_edge),
    KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  x$phase <- 1L; x$config_id <- sprintf("P1_%03d", seq_len(nrow(x)))
  x[,c("config_id","phase",setdiff(names(x),c("config_id","phase")))]
}

configuration_order <- function(results) {
  order(-results$minimum_candidate_phred, -results$minor_peak_minimum_fraction,
        results$maximum_secondary_peak_offset, results$maximum_local_noise_ratio,
        -results$minimum_distance_from_trimmed_edge, results$config_id)
}

select_calibration_configuration <- function(results, minimum_sensitivity=0.85) {
  eligible <- results[is.finite(results$published_event_candidate_sensitivity) &
                        results$published_event_candidate_sensitivity >= minimum_sensitivity,,drop=FALSE]
  target_met <- nrow(eligible)>0L
  if (target_met) {
    best_burden <- min(eligible$unmatched_candidates_per_1000_callable_bases, na.rm=TRUE)
    eligible <- eligible[eligible$unmatched_candidates_per_1000_callable_bases == best_burden,,drop=FALSE]
  } else {
    best_sensitivity <- max(results$published_event_candidate_sensitivity, na.rm=TRUE)
    eligible <- results[results$published_event_candidate_sensitivity == best_sensitivity,,drop=FALSE]
    best_burden <- min(eligible$unmatched_candidates_per_1000_callable_bases, na.rm=TRUE)
    eligible <- eligible[eligible$unmatched_candidates_per_1000_callable_bases == best_burden,,drop=FALSE]
  }
  selected <- eligible[configuration_order(eligible)[1L],,drop=FALSE]
  selected$target_met <- target_met
  selected
}

add_phase2_grid <- function(phase1, selected, grid) {
  core <- selected[rep(1L,length(unlist(grid$phase_2$minimum_distance_from_trimmed_edge))),
                   c("minimum_candidate_phred","minor_peak_minimum_fraction",
                     "maximum_secondary_peak_offset","maximum_local_noise_ratio",
                     "minimum_distance_from_trimmed_edge"),drop=FALSE]
  core$minimum_distance_from_trimmed_edge <- unlist(grid$phase_2$minimum_distance_from_trimmed_edge)
  core$phase <- 2L; core$config_id <- sprintf("P2_%02d",seq_len(nrow(core)))
  core <- core[,names(phase1)]
  unique(rbind(phase1,core))
}

configuration_detection <- function(events, config, fixed) {
  callable <- is.finite(events$base_quality) & events$base_quality >= config$minimum_candidate_phred &
    events$distance_from_edge >= config$minimum_distance_from_trimmed_edge &
    events$reference_position >= 15540L & events$reference_position <= 15815L
  candidate <- callable & is.finite(events$minor_peak_fraction) & is.finite(events$secondary_peak_offset) &
    is.finite(events$local_noise_ratio) & events$minor_peak_fraction >= config$minor_peak_minimum_fraction &
    events$minor_peak_fraction <= fixed$maximum_minor_peak_fraction &
    abs(events$secondary_peak_offset) <= config$maximum_secondary_peak_offset &
    events$local_noise_ratio <= config$maximum_local_noise_ratio &
    (is.na(events$neighboring_secondary_peak_fraction) |
       events$neighboring_secondary_peak_fraction <= fixed$maximum_neighboring_secondary_peak_fraction)
  high <- candidate & events$base_quality >= fixed$minimum_high_confidence_phred &
    events$minor_peak_fraction >= fixed$high_confidence_minimum_fraction &
    !events$is_repeat_region
  list(callable=callable,candidate=candidate,high=high)
}

truth_keys <- function(x, truth=FALSE) {
  read <- if(truth && "ab1_filename_if_explicitly_reported" %in% names(x)) x$ab1_filename_if_explicitly_reported else x$ab1_filename
  position <- if("reference_position" %in% names(x)) x$reference_position else x$published_position
  paste(x$sample_id,read,position,sep="\t")
}

evaluate_calibration_configuration <- function(events, truth_qc, config, fixed) {
  detection <- configuration_detection(events,config,fixed)
  event_keys <- truth_keys(events); published_keys <- truth_keys(truth_qc,TRUE)
  evaluable <- truth_qc$positive_event_evaluability == "evaluable"
  detected_candidate <- published_keys %in% event_keys[detection$candidate]
  detected_high <- published_keys %in% event_keys[detection$high]
  unmatched <- detection$candidate & !event_keys %in% published_keys
  callable_bases <- sum(detection$callable)
  data.frame(config_id=config$config_id,phase=config$phase,
    minimum_candidate_phred=config$minimum_candidate_phred,
    minor_peak_minimum_fraction=config$minor_peak_minimum_fraction,
    maximum_secondary_peak_offset=config$maximum_secondary_peak_offset,
    maximum_local_noise_ratio=config$maximum_local_noise_ratio,
    minimum_distance_from_trimmed_edge=config$minimum_distance_from_trimmed_edge,
    published_events=nrow(truth_qc),evaluable_published_events=sum(evaluable),
    detected_candidate_events=sum(detected_candidate&evaluable),
    detected_high_confidence_events=sum(detected_high&evaluable),
    published_event_candidate_sensitivity=if(sum(evaluable))sum(detected_candidate&evaluable)/sum(evaluable) else NA_real_,
    published_event_high_confidence_sensitivity=if(sum(evaluable))sum(detected_high&evaluable)/sum(evaluable) else NA_real_,
    overall_recovery_of_published_events=sum(detected_candidate)/nrow(truth_qc),
    callable_bases=callable_bases,unmatched_candidate_events=sum(unmatched),
    unmatched_candidates_per_1000_callable_bases=if(callable_bases)1000*sum(unmatched)/callable_bases else NA_real_)
}

pareto_front <- function(results) {
  dominated <- vapply(seq_len(nrow(results)),function(i)any(
    results$published_event_candidate_sensitivity >= results$published_event_candidate_sensitivity[i] &
    results$unmatched_candidates_per_1000_callable_bases <= results$unmatched_candidates_per_1000_callable_bases[i] &
    (results$published_event_candidate_sensitivity > results$published_event_candidate_sensitivity[i] |
     results$unmatched_candidates_per_1000_callable_bases < results$unmatched_candidates_per_1000_callable_bases[i])),logical(1))
  results[!dominated,,drop=FALSE]
}

bootstrap_sample_sensitivity <- function(truth_status, replicates, seed) {
  samples <- unique(truth_status$sample_id); set.seed(seed)
  values <- replicate(replicates,{draw<-sample(samples,length(samples),replace=TRUE);z<-do.call(rbind,lapply(draw,function(s)truth_status[truth_status$sample_id==s,,drop=FALSE]));den<-sum(z$evaluable);if(den)sum(z$detected_candidate&z$evaluable)/den else NA_real_})
  data.frame(candidate_sensitivity_bootstrap_median=median(values,na.rm=TRUE),CI_2.5=unname(quantile(values,.025,na.rm=TRUE)),CI_97.5=unname(quantile(values,.975,na.rm=TRUE)),replicates=replicates,unit="biological_sample",seed=seed)
}

write_frozen_configuration <- function(path, provisional, selected, metadata) {
  frozen <- provisional
  frozen$threshold_status <- NULL; frozen$calibration <- NULL
  frozen$quality$minimum_candidate_phred <- as.numeric(selected$minimum_candidate_phred)
  frozen$minor_peak$minimum_fraction <- as.numeric(selected$minor_peak_minimum_fraction)
  frozen$peak_alignment$maximum_offset_points <- as.numeric(selected$maximum_secondary_peak_offset)
  frozen$noise$maximum_local_noise_ratio <- as.numeric(selected$maximum_local_noise_ratio)
  frozen$edge_distance$minimum_distance_from_trimmed_edge <- as.numeric(selected$minimum_distance_from_trimmed_edge)
  frozen$status <- "frozen_before_locked_test"
  frozen$calibration <- metadata
  frozen$locked_test_used_for_threshold_selection <- FALSE
  write_yaml_portable(frozen,path)
  invisible(frozen)
}
