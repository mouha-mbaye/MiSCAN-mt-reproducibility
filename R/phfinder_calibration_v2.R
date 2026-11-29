v2_calibration_grid <- function(grid) {
  x<-expand.grid(exact_PLOC_minor_fraction_threshold=unlist(grid$exact_PLOC_minor_fraction_threshold),quality_model=unlist(grid$quality_model),maximum_background_to_exact_minor_ratio=unlist(grid$maximum_background_to_exact_minor_ratio),minimum_distance_from_analysis_edge=unlist(grid$minimum_distance_from_analysis_edge),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  x$config_id<-sprintf("V2_%03d",seq_len(nrow(x)));x[,c("config_id",setdiff(names(x),"config_id"))]
}

v2_quality_model <- function(grid,name) {
  model<-grid$quality_models[[as.character(name)]];if(is.null(model))stop("Unknown v2 quality model: ",name);model
}

v2_detection <- function(events,config,grid) {
  model<-v2_quality_model(grid,config$quality_model)
  trace_quality<-is.finite(events$local_median_quality)&events$local_median_quality>=model$minimum_local_median_quality&is.finite(events$read_analysis_region_mean_quality)&events$read_analysis_region_mean_quality>=model$minimum_read_analysis_region_mean_quality
  base_gate<-rep(TRUE,nrow(events));if(!is.null(model$candidate_minimum_base_quality))base_gate<-is.finite(events$base_quality)&events$base_quality>=model$candidate_minimum_base_quality
  edge<-is.finite(events$distance_from_analysis_edge)&events$distance_from_analysis_edge>=config$minimum_distance_from_analysis_edge
  callable<-trace_quality&base_gate&edge&events$reference_position>=15540L&events$reference_position<=15815L
  candidate<-callable&is.finite(events$exact_PLOC_minor_peak_fraction)&events$exact_PLOC_minor_peak_fraction>=config$exact_PLOC_minor_fraction_threshold&events$exact_PLOC_minor_peak_fraction<=grid$fixed$maximum_exact_PLOC_minor_fraction&is.finite(events$background_to_exact_minor_ratio)&events$background_to_exact_minor_ratio<=config$maximum_background_to_exact_minor_ratio
  high_base<-rep(TRUE,nrow(events));if(!is.null(model$high_confidence_minimum_base_quality))high_base<-is.finite(events$base_quality)&events$base_quality>=model$high_confidence_minimum_base_quality
  high<-candidate&high_base&events$exact_PLOC_minor_peak_fraction>=grid$high_confidence$minimum_exact_PLOC_minor_fraction&events$local_median_quality>=grid$high_confidence$minimum_local_median_quality&events$read_analysis_region_mean_quality>=grid$high_confidence$minimum_read_analysis_region_mean_quality
  if(!isTRUE(grid$high_confidence$repeats_allowed))high<-high&!events$is_repeat_region
  list(callable=callable,candidate=candidate,high=high,trace_quality=trace_quality,base_gate=base_gate,edge=edge)
}

v2_evaluate <- function(events,truth,config,grid) {
  d<-v2_detection(events,config,grid);keys<-truth_keys(events);published<-truth_keys(truth,TRUE);evaluable<-truth$positive_event_evaluability=="evaluable";candidate_hit<-published%in%keys[d$candidate];high_hit<-published%in%keys[d$high];unmatched<-d$candidate&!keys%in%published;den<-sum(evaluable);callable<-sum(d$callable)
  data.frame(config_id=config$config_id,quality_model=config$quality_model,exact_PLOC_minor_fraction_threshold=config$exact_PLOC_minor_fraction_threshold,maximum_background_to_exact_minor_ratio=config$maximum_background_to_exact_minor_ratio,minimum_distance_from_analysis_edge=config$minimum_distance_from_analysis_edge,published_events=nrow(truth),evaluable_published_events=den,detected_candidate_events=sum(candidate_hit&evaluable),detected_high_confidence_events=sum(high_hit&evaluable),published_event_candidate_sensitivity=if(den)sum(candidate_hit&evaluable)/den else NA_real_,published_event_high_confidence_sensitivity=if(den)sum(high_hit&evaluable)/den else NA_real_,overall_recovery_of_published_events=sum(candidate_hit)/nrow(truth),callable_bases=callable,unmatched_candidate_events=sum(unmatched),unmatched_candidates_per_1000_callable_bases=if(callable)1000*sum(unmatched)/callable else NA_real_)
}

v2_configuration_order <- function(x) {
  quality_rank<-match(x$quality_model,c("QMODEL_C","QMODEL_B","QMODEL_A"));order(-x$exact_PLOC_minor_fraction_threshold,x$maximum_background_to_exact_minor_ratio,-x$minimum_distance_from_analysis_edge,quality_rank,x$config_id)
}

select_v2_configuration <- function(results,target=.85) {
  eligible<-results[is.finite(results$published_event_candidate_sensitivity)&results$published_event_candidate_sensitivity>=target,,drop=FALSE];met<-nrow(eligible)>0L
  if(met){burden<-min(eligible$unmatched_candidates_per_1000_callable_bases,na.rm=TRUE);eligible<-eligible[eligible$unmatched_candidates_per_1000_callable_bases==burden,,drop=FALSE]}else{sens<-max(results$published_event_candidate_sensitivity,na.rm=TRUE);eligible<-results[results$published_event_candidate_sensitivity==sens,,drop=FALSE];burden<-min(eligible$unmatched_candidates_per_1000_callable_bases,na.rm=TRUE);eligible<-eligible[eligible$unmatched_candidates_per_1000_callable_bases==burden,,drop=FALSE]}
  out<-eligible[v2_configuration_order(eligible)[1L],,drop=FALSE];out$target_met<-met;out
}

v2_failure_reasons <- function(event,config,grid) {
  model<-v2_quality_model(grid,config$quality_model);reasons<-character()
  if(!isTRUE(event$projected))return("projection_issue")
  if(!is.finite(event$local_median_quality)||event$local_median_quality<model$minimum_local_median_quality)reasons<-c(reasons,"local_trace_quality_too_low")
  if(!is.finite(event$read_analysis_region_mean_quality)||event$read_analysis_region_mean_quality<model$minimum_read_analysis_region_mean_quality)reasons<-c(reasons,"read_analysis_region_quality_too_low")
  if(!is.null(model$candidate_minimum_base_quality)&&(!is.finite(event$base_quality)||event$base_quality<model$candidate_minimum_base_quality))reasons<-c(reasons,"below_permissive_base_quality")
  if(!is.finite(event$exact_PLOC_minor_peak_fraction)||event$exact_PLOC_minor_peak_fraction<config$exact_PLOC_minor_fraction_threshold)reasons<-c(reasons,"below_exact_PLOC_minor_fraction_threshold")
  if(is.finite(event$exact_PLOC_minor_peak_fraction)&&event$exact_PLOC_minor_peak_fraction>grid$fixed$maximum_exact_PLOC_minor_fraction)reasons<-c(reasons,"above_exact_PLOC_minor_fraction_maximum")
  if(!is.finite(event$background_to_exact_minor_ratio)||event$background_to_exact_minor_ratio>config$maximum_background_to_exact_minor_ratio)reasons<-c(reasons,"background_secondary_signal_too_high")
  if(!is.finite(event$distance_from_analysis_edge)||event$distance_from_analysis_edge<config$minimum_distance_from_analysis_edge)reasons<-c(reasons,"edge_exclusion")
  if(!length(reasons))"none"else paste(reasons,collapse=";")
}

write_frozen_v2 <- function(path,selected,grid,metadata,nuclear_fixtures) {
  model<-v2_quality_model(grid,selected$quality_model)
  frozen<-list(version=2,status="frozen_before_locked_test",primary_signal="exact_PLOC",candidate=list(exact_PLOC_minor_fraction_threshold=as.numeric(selected$exact_PLOC_minor_fraction_threshold),maximum_exact_PLOC_minor_fraction=grid$fixed$maximum_exact_PLOC_minor_fraction,maximum_background_to_exact_minor_ratio=as.numeric(selected$maximum_background_to_exact_minor_ratio),minimum_distance_from_analysis_edge=as.numeric(selected$minimum_distance_from_analysis_edge),quality_model=as.character(selected$quality_model),minimum_local_median_quality=model$minimum_local_median_quality,minimum_read_analysis_region_mean_quality=model$minimum_read_analysis_region_mean_quality,candidate_minimum_base_quality=if(is.null(model$candidate_minimum_base_quality))"none"else model$candidate_minimum_base_quality),high_confidence=list(minimum_exact_PLOC_minor_fraction=grid$high_confidence$minimum_exact_PLOC_minor_fraction,minimum_local_median_quality=grid$high_confidence$minimum_local_median_quality,minimum_read_analysis_region_mean_quality=grid$high_confidence$minimum_read_analysis_region_mean_quality,high_confidence_minimum_base_quality=if(is.null(model$high_confidence_minimum_base_quality))"none"else model$high_confidence_minimum_base_quality,repeats_allowed=grid$high_confidence$repeats_allowed),neighborhood_QC=list(window_points=grid$fixed$neighborhood_window_points,defines_primary_minor_signal=FALSE),background_QC=list(window_points=grid$fixed$background_window_points,exclusion_points=grid$fixed$background_exclusion_points),nuclear_fixtures=nuclear_fixtures,calibration=metadata,locked_test_used_for_threshold_selection=FALSE)
  write_yaml_portable(frozen,path);invisible(frozen)
}
