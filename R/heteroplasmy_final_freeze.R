select_screening_operating_point <- function(pareto,minimum_sensitivity=.90) {
  required<-c("config_id","quality_model","exact_PLOC_minor_fraction_threshold","maximum_background_to_exact_minor_ratio","minimum_distance_from_analysis_edge","published_event_candidate_sensitivity","unmatched_candidates_per_1000_callable_bases")
  if(!all(required%in%names(pareto)))stop("Pareto table lacks required operating-point columns")
  eligible<-pareto[is.finite(pareto$published_event_candidate_sensitivity)&pareto$published_event_candidate_sensitivity>=minimum_sensitivity,,drop=FALSE]
  if(!nrow(eligible))stop("No existing Pareto configuration reaches the preferred sensitivity")
  burden<-min(eligible$unmatched_candidates_per_1000_callable_bases,na.rm=TRUE);eligible<-eligible[eligible$unmatched_candidates_per_1000_callable_bases==burden,,drop=FALSE]
  quality_rank<-match(eligible$quality_model,c("QMODEL_A","QMODEL_B","QMODEL_C"));ordering<-order(quality_rank,-eligible$exact_PLOC_minor_fraction_threshold,eligible$maximum_background_to_exact_minor_ratio,-eligible$minimum_distance_from_analysis_edge,eligible$config_id)
  eligible[ordering[1L],,drop=FALSE]
}

operating_point_candidates <- function(pareto) {
  out<-pareto[,c("config_id","quality_model","exact_PLOC_minor_fraction_threshold","maximum_background_to_exact_minor_ratio","minimum_distance_from_analysis_edge","published_event_candidate_sensitivity","detected_candidate_events","published_events","unmatched_candidate_events","callable_bases","unmatched_candidates_per_1000_callable_bases","published_event_high_confidence_sensitivity"),drop=FALSE]
  names(out)<-c("config_id","quality_model","exact_PLOC_minor_fraction_threshold","maximum_background_to_exact_minor_ratio","minimum_distance_from_analysis_edge","candidate_sensitivity","detected_events","published_events","unmatched_candidates","callable_bases","unmatched_candidates_per_1000_callable_bases","high_confidence_sensitivity");out
}

balanced_screening_comparison <- function(balanced,screening) {
  metrics<-c("published_event_candidate_sensitivity","detected_candidate_events","unmatched_candidate_events","unmatched_candidates_per_1000_callable_bases","published_event_high_confidence_sensitivity")
  labels<-c("candidate_sensitivity","detected_published_events","unmatched_candidates","unmatched_candidates_per_1000_callable_bases","high_confidence_sensitivity")
  a<-as.numeric(balanced[1,metrics]);b<-as.numeric(screening[1,metrics]);data.frame(metric=labels,balanced_v2=a,screening_operating_point=b,absolute_difference=b-a,relative_difference_if_meaningful=ifelse(a!=0,(b-a)/a,NA_real_))
}

screening_tradeoff <- function(balanced,screening) {
  burden_gain<-screening$unmatched_candidates_per_1000_callable_bases-balanced$unmatched_candidates_per_1000_callable_bases
  data.frame(additional_published_events_detected=screening$detected_candidate_events-balanced$detected_candidate_events,additional_unmatched_candidates=screening$unmatched_candidate_events-balanced$unmatched_candidate_events,absolute_sensitivity_gain=screening$published_event_candidate_sensitivity-balanced$published_event_candidate_sensitivity,absolute_burden_increase=burden_gain,relative_burden_increase=burden_gain/balanced$unmatched_candidates_per_1000_callable_bases)
}

write_frozen_v3 <- function(path,selected,grid_v2,frozen_v2,metadata) {
  model<-grid_v2$quality_models[[selected$quality_model]]
  config<-list(version=3,status="final_frozen_before_locked_test",intended_use="candidate_heteroplasmy_screening",selection_basis="existing_calibration_v2_pareto_front",selected_source_config_id=selected$config_id,new_parameter_search_performed=FALSE,locked_test_used_for_selection=FALSE,patient_data_used_for_selection=FALSE,posthoc_locked_test_tuning=FALSE,primary_signal="exact_PLOC",candidate=list(exact_PLOC_minor_fraction_threshold=selected$exact_PLOC_minor_fraction_threshold,maximum_exact_PLOC_minor_fraction=grid_v2$fixed$maximum_exact_PLOC_minor_fraction,maximum_background_to_exact_minor_ratio=selected$maximum_background_to_exact_minor_ratio,minimum_distance_from_analysis_edge=selected$minimum_distance_from_analysis_edge,quality_model=selected$quality_model,minimum_local_median_quality=model$minimum_local_median_quality,minimum_read_analysis_region_mean_quality=model$minimum_read_analysis_region_mean_quality,candidate_minimum_base_quality=if(is.null(model$candidate_minimum_base_quality))"none"else model$candidate_minimum_base_quality),high_confidence=list(minimum_exact_PLOC_minor_fraction=frozen_v2$high_confidence$minimum_exact_PLOC_minor_fraction,minimum_local_median_quality=frozen_v2$high_confidence$minimum_local_median_quality,minimum_read_analysis_region_mean_quality=frozen_v2$high_confidence$minimum_read_analysis_region_mean_quality,high_confidence_minimum_base_quality=if(is.null(model$high_confidence_minimum_base_quality))"none"else model$high_confidence_minimum_base_quality,repeats_allowed=frozen_v2$high_confidence$repeats_allowed),neighborhood_QC=frozen_v2$neighborhood_QC,background_QC=frozen_v2$background_QC,nuclear_fixtures=frozen_v2$nuclear_fixtures,freeze=metadata)
  write_yaml_portable(config,path);invisible(config)
}

assert_final_frozen_config <- function(path,root,expected_sha256=NULL,expected_config_id=NULL) {
  canonical<-normalizePath(file.path(root,"benchmark/config/heteroplasmy_screen_frozen_v3.yml"),mustWork=FALSE);provided<-normalizePath(path,mustWork=FALSE)
  if(!identical(provided,canonical))stop("Locked evaluation requires heteroplasmy_screen_frozen_v3.yml")
  if(!file.exists(provided))stop("Final frozen configuration does not exist")
  config<-read_yaml_portable(provided);if(config$version!=3||config$status!="final_frozen_before_locked_test")stop("Invalid final frozen configuration")
  if(!is.null(expected_config_id)&&config$selected_source_config_id!=expected_config_id)stop("Final frozen source-configuration mismatch")
  if(!is.null(expected_sha256)&&unname(tools::sha256sum(provided))!=expected_sha256)stop("Final frozen configuration hash mismatch")
  invisible(TRUE)
}
