#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
if (length(args) && !identical(args,c("--config","benchmark/config/heteroplasmy_screen_frozen_v3.yml")))
  stop("Only --config benchmark/config/heteroplasmy_screen_frozen_v3.yml is permitted")
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)[1]
root <- normalizePath(file.path(dirname(sub("^--file=","",script_arg)),"../.."))
source(file.path(root,"R/abif_trace.R")); source(file.path(root,"R/heteroplasmy_screen.R"))
trace_flank_quality_metrics <- flank_quality_metrics
source(file.path(root,"R/variant_validation.R")); source(file.path(root,"R/post_alignment_qc.R"))
source(file.path(root,"R/phfinder_calibration.R")); source(file.path(root,"R/phfinder_calibration_v2.R"))
source(file.path(root,"R/heteroplasmy_final_freeze.R")); source(file.path(root,"R/phfinder_locked_evaluation.R"))
rd <- function(path) read.delim(path,stringsAsFactors=FALSE,check.names=FALSE)
wr <- function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
sha <- function(path) unname(tools::sha256sum(path))
base <- file.path(root,"benchmark/external/phfinder"); reports <- file.path(root,"benchmark/reports")
results <- file.path(root,"benchmark/results/phfinder_locked_test"); figures <- file.path(results,"figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
paths <- list(frozen=file.path(root,"benchmark/config/heteroplasmy_screen_frozen_v3.yml"),
  locked=file.path(base,"splits/locked_test_samples.tsv"), truth=file.path(base,"truth/phfinder_positive_truth.tsv"),
  truth_scope=file.path(base,"truth/truth_scope.tsv"), reference=file.path(base,"reference/NC_006927.1.fasta"))
expected <- c(frozen="84050f7d8e1405d4043986b95ee0abc0ee5f2bf1469140c1e896b6c8603efee5",
  locked="55849f613c98a99ccfb8193f00cd2171d6472706b6e0209506789ddc176fb21b",
  truth="0e838497d22100c38fa7443dff13c3251c7a94618753f4b90f8e1d3e96a7345e",
  truth_scope="9c793e790c5adb78ec1a94b2a6a7360ecb8613e5409dba41ab5ee0b50b14bb46",
  reference="f64d31fa5f6ef0cb7ec559e0dd54a21fff6ccd26a30d8ccd20502d371aeff88b")
preflight <- data.frame(resource=names(paths),expected_sha256=expected[names(paths)],
  observed_sha256=vapply(paths,sha,character(1)),stringsAsFactors=FALSE)
preflight$match <- preflight$expected_sha256==preflight$observed_sha256
wr(preflight,file.path(reports,"locked_external_validation_preflight.tsv"))
if (!all(preflight$match)) stop("Critical locked-evaluation preflight hash mismatch")
assert_final_frozen_config(paths$frozen,root,expected["frozen"],"V2_154")
frozen <- read_yaml_portable(paths$frozen); spec <- frozen_v3_detection_spec(frozen)

locked <- rd(paths$locked); calibration <- rd(file.path(base,"splits/calibration_samples.tsv"))
map <- rd(file.path(base,"metadata/sample_read_map.tsv")); inventory <- rd(file.path(base,"audit/ab1_inventory.tsv"))
all_truth <- rd(paths$truth); selected_map <- map[map$sample_id %in% locked$sample_id,,drop=FALSE]
truth <- all_truth[all_truth$sample_id %in% locked$sample_id,,drop=FALSE]
assert_locked_partition(locked,calibration,selected_map,truth)
reference <- toupper(paste(readLines(paths$reference)[-1],collapse=""))

sam_projection <- function(sample,filename,n_bases) {
  path <- file.path(base,"raw/supplementary/sam",sample,sub("[.]ab1$",".sam",filename,ignore.case=TRUE))
  if (!file.exists(path)) return(data.frame()); lines <- readLines(path,warn=FALSE)
  lines <- lines[nzchar(lines)&!startsWith(lines,"@")]; if (!length(lines)) return(data.frame())
  fields <- strsplit(lines[1],"\t",fixed=TRUE)[[1]]; flag <- as.integer(fields[2])
  if (length(fields)<11L || bitwAnd(flag,4L)>0L || fields[6]=="*") return(data.frame())
  x <- cigar_covered_positions(fields[6],0L,as.integer(fields[4])-1L)
  if (bitwAnd(flag,16L)>0L) x$aligned_query_position <- n_bases-x$aligned_query_position+1L
  x$reference_position <- x$reference_position+15489L
  names(x)[names(x)=="aligned_query_position"] <- "called_base_index"; x
}
event_list <- list(); projection_rows <- list()
qcrow <- function(sample,filename,position,evaluable=FALSE,reason="other") data.frame(sample_id=sample,
  ab1_filename=filename,published_position=position,projected=evaluable,
  positive_event_evaluability=if(evaluable)"evaluable" else "not_evaluable",
  evaluability_reason=if(evaluable)"evaluable" else reason,stringsAsFactors=FALSE)
for (i in seq_len(nrow(selected_map))) {
  sample <- selected_map$sample_id[i]; filename <- selected_map$ab1_filename[i]
  published <- truth[truth$sample_id==sample&truth$ab1_filename_if_explicitly_reported==filename,,drop=FALSE]
  inv <- inventory[inventory$filename==filename,,drop=FALSE]
  if (!nrow(inv)||isTRUE(inv$empty_or_unusable)) { if(nrow(published)) for(p in published$reference_position) projection_rows[[length(projection_rows)+1L]]<-qcrow(sample,filename,p,FALSE,"AB1_unusable"); next }
  trace_data <- tryCatch(extract_abif_trace(file.path(base,"raw/ab1",sample,filename)),error=function(e)e)
  if(inherits(trace_data,"error")) { if(nrow(published)) for(p in published$reference_position) projection_rows[[length(projection_rows)+1L]]<-qcrow(sample,filename,p,FALSE,"AB1_unusable"); next }
  projection <- sam_projection(sample,filename,length(trace_data$called_bases))
  if(!nrow(projection)) { if(nrow(published)) for(p in published$reference_position) projection_rows[[length(projection_rows)+1L]]<-qcrow(sample,filename,p,FALSE,"projection_failed"); next }
  projection <- projection[projection$called_base_index>=1L&projection$called_base_index<=length(trace_data$called_bases),,drop=FALSE]
  if(nrow(published)) for(p in published$reference_position) {
    covered <- any(projection$reference_position==p); reason <- if(p<15540L||p>15815L)"outside_analysis_region" else if(!covered)"position_not_covered" else "evaluable"
    projection_rows[[length(projection_rows)+1L]] <- qcrow(sample,filename,p,covered&&reason=="evaluable",reason)
  }
  projection <- projection[projection$reference_position>=15540L&projection$reference_position<=15815L,,drop=FALSE]
  if(!nrow(projection)) next
  lo <- min(projection$called_base_index); hi <- max(projection$called_base_index)
  projection$distance_from_analysis_edge <- pmin(projection$called_base_index-lo,hi-projection$called_base_index)
  read_mean <- mean(trace_data$qualities[projection$called_base_index],na.rm=TRUE)
  z <- lapply(seq_len(nrow(projection)),function(j) {
    index <- projection$called_base_index[j]
    signal <- peak_signal_metrics(trace_data$trace,trace_data$peak_locations[index],trace_data$called_bases[index],
      frozen$neighborhood_QC$window_points,frozen$background_QC$window_points,frozen$background_QC$exclusion_points)
    quality <- trace_flank_quality_metrics(trace_data$qualities,index,5L)
    flank_indices <- setdiff(max(1L,index-5L):min(length(trace_data$qualities),index+5L),index)
    repeat_info <- detect_repeat_context(reference,projection$reference_position[j],10L,4L,3L)
    cbind(data.frame(sample_id=sample,ab1_filename=filename,strand=selected_map$alignment_inferred_strand[i],
      reference_position=projection$reference_position[j],called_base_index=index,base_quality=trace_data$qualities[index],
      local_median_quality=quality$local_median_quality,flanking_median_quality=median(trace_data$qualities[flank_indices],na.rm=TRUE),
      read_analysis_region_mean_quality=read_mean,distance_from_analysis_edge=projection$distance_from_analysis_edge[j],
      projected=TRUE,repeat_context=repeat_info$repeat_context,is_repeat_region=repeat_info$is_repeat_region,stringsAsFactors=FALSE),signal)
  })
  event_list[[length(event_list)+1L]] <- do.call(rbind,z)
}
events <- do.call(rbind,event_list); rownames(events)<-NULL; truth_qc <- do.call(rbind,projection_rows)
truth_order <- match(truth_keys(truth,TRUE),truth_keys(truth_qc,TRUE)); truth_qc <- truth_qc[truth_order,,drop=FALSE]
truth_qc$published_main_ratio <- truth$published_metric_if_any
stopifnot(nrow(events)>0L,nrow(truth_qc)==28L,!anyNA(truth_order))
detection <- v2_detection(events,spec$config,spec$grid)
status <- locked_event_status(events,truth_qc,detection)
event_keys <- truth_keys(events); published_keys <- truth_keys(status,TRUE)
event_match <- match(published_keys,event_keys)
wr(status[,c("sample_id","ab1_filename","published_position","positive_event_evaluability","evaluability_reason")],file.path(reports,"locked_test_positive_event_evaluability.tsv"))
sample_status <- locked_sample_detection(status); wr(sample_status,file.path(reports,"locked_test_positive_sample_detection.tsv"))

ratio_bin <- cut(status$published_main_ratio,breaks=c(-Inf,25,50,75,Inf),labels=c("<=25","26-50","51-75",">75"),right=TRUE)
by_ratio <- do.call(rbind,lapply(levels(ratio_bin),function(b) {x<-status[ratio_bin==b,,drop=FALSE];data.frame(ratio_bin=b,published_events=nrow(x),evaluable_events=sum(x$evaluable),candidate_detected=sum(x$evaluable&x$detected_candidate),high_confidence_detected=sum(x$evaluable&x$detected_high_confidence),candidate_sensitivity=if(sum(x$evaluable))sum(x$evaluable&x$detected_candidate)/sum(x$evaluable)else NA_real_,high_confidence_sensitivity=if(sum(x$evaluable))sum(x$evaluable&x$detected_high_confidence)/sum(x$evaluable)else NA_real_)}))
wr(by_ratio,file.path(reports,"locked_test_sensitivity_by_published_main_ratio.tsv"))
by_site <- do.call(rbind,lapply(sort(unique(status$published_position)),function(p){x<-status[status$published_position==p,,drop=FALSE];data.frame(reference_position=p,published_events=nrow(x),evaluable_events=sum(x$evaluable),candidate_detected=sum(x$evaluable&x$detected_candidate),candidate_sensitivity=if(sum(x$evaluable))sum(x$evaluable&x$detected_candidate)/sum(x$evaluable)else NA_real_)}))
wr(by_site,file.path(reports,"locked_test_sensitivity_by_site.tsv"))

ratio_events <- events[event_match,,drop=FALSE]
ratio_qc <- data.frame(sample_id=status$sample_id,ab1_filename=status$ab1_filename,reference_position=status$published_position,
  published_main_ratio=status$published_main_ratio,exact_PLOC_minor_to_major_ratio=ratio_events$exact_PLOC_minor_to_major_ratio,
  exact_PLOC_minor_peak_fraction=ratio_events$exact_PLOC_minor_peak_fraction)
ok <- status$evaluable&complete.cases(ratio_qc[,c("published_main_ratio","exact_PLOC_minor_to_major_ratio")])
ratio_qc$pearson <- NA_real_; ratio_qc$spearman <- NA_real_; ratio_qc$mean_absolute_error <- NA_real_; ratio_qc$median_absolute_difference <- NA_real_
ratio_qc$pearson[1] <- cor(ratio_qc$published_main_ratio[ok]/100,ratio_qc$exact_PLOC_minor_to_major_ratio[ok])
ratio_qc$spearman[1] <- cor(ratio_qc$published_main_ratio[ok]/100,ratio_qc$exact_PLOC_minor_to_major_ratio[ok],method="spearman")
ad <- abs(ratio_qc$published_main_ratio[ok]/100-ratio_qc$exact_PLOC_minor_to_major_ratio[ok])
ratio_qc$mean_absolute_error[1] <- mean(ad); ratio_qc$median_absolute_difference[1] <- median(ad)
wr(ratio_qc,file.path(reports,"locked_test_main_ratio_qc.tsv"))

unmatched_ix <- detection$candidate & !event_keys%in%published_keys
unmatched <- events[unmatched_ix,c("sample_id","ab1_filename","reference_position","major_base","minor_base","exact_PLOC_minor_peak_fraction","exact_PLOC_minor_to_major_ratio","base_quality","local_median_quality","read_analysis_region_mean_quality","background_to_exact_minor_ratio","distance_from_analysis_edge","repeat_context"),drop=FALSE]
unmatched$confidence_class <- ifelse(detection$high[unmatched_ix],"high_confidence","candidate")
wr(unmatched,file.path(reports,"locked_test_unmatched_candidates.tsv"))
burden <- locked_candidate_burden(events,detection,published_keys); wr(burden,file.path(reports,"locked_test_candidate_burden.tsv"))

missed_ix <- status$evaluable & !status$detected_candidate
missed_status <- status[missed_ix,,drop=FALSE]; missed_events <- events[event_match[missed_ix],,drop=FALSE]
missed <- data.frame(sample_id=missed_status$sample_id,ab1_filename=missed_status$ab1_filename,reference_position=missed_status$published_position,published_main_ratio=missed_status$published_main_ratio,
  exact_PLOC_minor_peak_fraction=missed_events$exact_PLOC_minor_peak_fraction,exact_PLOC_minor_to_major_ratio=missed_events$exact_PLOC_minor_to_major_ratio,
  local_quality=missed_events$local_median_quality,read_quality=missed_events$read_analysis_region_mean_quality,base_quality=missed_events$base_quality,
  background_ratio=missed_events$background_to_exact_minor_ratio,edge_distance=missed_events$distance_from_analysis_edge,repeat_context=missed_events$repeat_context,
  failure_reason=vapply(seq_len(nrow(missed_events)),function(i)v2_failure_reasons(missed_events[i,],spec$config,spec$grid),character(1)))
wr(missed,file.path(reports,"locked_test_missed_positive_events.tsv"))

event_den <- sum(status$evaluable); cand_tp <- sum(status$evaluable&status$detected_candidate); high_tp <- sum(status$evaluable&status$detected_high_confidence)
candidate_ci <- exact_binomial_interval(cand_tp,event_den); sample_ci <- exact_binomial_interval(sum(sample_status$detected_candidate),nrow(sample_status))
high_ci <- exact_binomial_interval(high_tp,event_den); high_sample_ci <- exact_binomial_interval(sum(sample_status$detected_high_confidence),nrow(sample_status))
bootstrap <- bootstrap_locked_sensitivity(status,1000L,20260810L); wr(bootstrap,file.path(reports,"locked_test_bootstrap_sensitivity.tsv"))
global_burden <- burden[burden$scope=="global",]
apparent_precision <- cand_tp/(cand_tp+nrow(unmatched)); apparent_f1 <- 2*apparent_precision*candidate_ci["estimate"]/(apparent_precision+candidate_ci["estimate"])
summary <- data.frame(dataset="PHFinder",species=phfinder_species(),partition="locked_test",biological_samples=nrow(locked),AB1_files=nrow(selected_map),positive_samples=nrow(sample_status),published_positive_events=nrow(status),evaluable_positive_events=event_den,candidate_TP=cand_tp,candidate_FN=event_den-cand_tp,candidate_sensitivity=candidate_ci["estimate"],candidate_CI_low=candidate_ci["lower"],candidate_CI_high=candidate_ci["upper"],detected_positive_samples=sum(sample_status$detected_candidate),sample_level_sensitivity=sample_ci["estimate"],sample_CI_low=sample_ci["lower"],sample_CI_high=sample_ci["upper"],high_confidence_TP=high_tp,high_confidence_FN=event_den-high_tp,high_confidence_sensitivity=high_ci["estimate"],callable_bases=global_burden$callable_bases,unmatched_candidates=global_burden$unmatched_candidates,unmatched_candidates_per_1000_callable_bases=global_burden$unmatched_candidates_per_1000_callable_bases,specificity="NOT_ESTIMABLE",negative_truth_complete=FALSE,apparent_precision_against_published_truth=apparent_precision,frozen_config_version="Frozen_v3",frozen_config_sha256=sha(paths$frozen),posthoc_threshold_tuning_performed=FALSE,patient_data_used=FALSE)
wr(summary,file.path(reports,"locked_phfinder_external_validation_summary.tsv"))
cal <- rd(file.path(reports,"v2_pareto_front.tsv")); cal <- cal[cal$config_id=="V2_154",]
comparison <- data.frame(metric=c("candidate_sensitivity","high_confidence_sensitivity","candidate_burden"),calibration=c(cal$published_event_candidate_sensitivity,cal$published_event_high_confidence_sensitivity,cal$unmatched_candidates_per_1000_callable_bases),locked=c(candidate_ci["estimate"],high_ci["estimate"],global_burden$unmatched_candidates_per_1000_callable_bases))
comparison$absolute_difference <- comparison$locked-comparison$calibration; wr(comparison,file.path(reports,"calibration_vs_locked_external_validation.tsv"))

plot_save <- function(stem,plot) {ggplot2::ggsave(file.path(figures,paste0(stem,".png")),plot,width=8,height=5,dpi=300);ggplot2::ggsave(file.path(figures,paste0(stem,".pdf")),plot,width=8,height=5)}
theme <- ggplot2::theme_bw()+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),legend.position="bottom")
by_ratio$ratio_bin <- factor(by_ratio$ratio_bin,levels=c("<=25","26-50","51-75",">75"))
plot_save("locked_test_sensitivity_by_main_ratio",ggplot2::ggplot(by_ratio,ggplot2::aes(.data$ratio_bin,.data$candidate_sensitivity))+ggplot2::geom_col(fill="#377EB8",width=.7)+ggplot2::geom_point(ggplot2::aes(y=.data$high_confidence_sensitivity),color="#E41A1C",size=2.5)+ggplot2::coord_cartesian(ylim=c(0,1))+ggplot2::labs(x="Published Main Ratio",y="Sensitivity",subtitle="Bars: candidate; points: high-confidence")+theme)
plot_save("locked_test_sensitivity_by_site",ggplot2::ggplot(by_site,ggplot2::aes(factor(.data$reference_position),.data$candidate_sensitivity))+ggplot2::geom_col(fill="#377EB8",width=.7)+ggplot2::coord_cartesian(ylim=c(0,1))+ggplot2::labs(x="Reference position",y="Candidate sensitivity")+theme)
sens_comp <- comparison[comparison$metric!="candidate_burden",]; sens_long<-rbind(data.frame(metric=sens_comp$metric,dataset="Calibration",value=sens_comp$calibration),data.frame(metric=sens_comp$metric,dataset="Locked test",value=sens_comp$locked))
plot_save("calibration_vs_locked_sensitivity",ggplot2::ggplot(sens_long,ggplot2::aes(.data$metric,.data$value,fill=.data$dataset))+ggplot2::geom_col(position="dodge")+ggplot2::coord_cartesian(ylim=c(0,1))+ggplot2::scale_fill_manual(values=c("Calibration"="#999999","Locked test"="#377EB8"))+ggplot2::labs(x=NULL,y="Sensitivity",fill=NULL)+theme)
sample_burden <- burden[burden$scope=="sample",]
plot_save("locked_test_candidate_burden",ggplot2::ggplot(sample_burden,ggplot2::aes(reorder(.data$identifier,.data$unmatched_candidates_per_1000_callable_bases),.data$unmatched_candidates_per_1000_callable_bases))+ggplot2::geom_col(fill="#377EB8")+ggplot2::coord_flip()+ggplot2::labs(x="Biological sample",y="Unmatched candidates per 1000 callable bases")+theme)

git_head <- function(){head<-trimws(readLines(file.path(root,".git/HEAD"),n=1));if(grepl("^[0-9a-f]{40}$",head))return(head);ref<-sub("^ref: ","",head);p<-file.path(root,".git",ref);if(file.exists(p))trimws(readLines(p,n=1))else NA_character_}
manifest <- data.frame(dataset="PHFinder",dataset_version="PeerJ_2023_Zenodo_v1.0.0",species=phfinder_species(),frozen_config_version="Frozen_v3",frozen_config_sha256=sha(paths$frozen),locked_split_sha256=sha(paths$locked),truth_sha256=sha(paths$truth),reference_sha256=sha(paths$reference),evaluation_parent_commit=git_head(),evaluation_date=as.character(Sys.Date()),patient_data_used=FALSE,posthoc_threshold_tuning_performed=FALSE)
wr(manifest,file.path(reports,"external_validation_manifest.tsv"))
report <- c("# PHFinder locked external validation","","## 1. Dataset and locked design",sprintf("The single locked evaluation used %d biological samples and %d AB1 files. It contained %d published positive AB1 events in %d positive samples.",nrow(locked),nrow(selected_map),nrow(status),nrow(sample_status)),"Multiple AB1 files can belong to one sample and multiple events share a site; the 28 events are not 28 fully independent biological contexts.","","## 2. Frozen v3 operating point",sprintf("Only Frozen v3 / V2_154 was run (SHA256 `%s`). No grid, alternative threshold, or alternative quality model was evaluated.",sha(paths$frozen)),"","## 3. Event-level sensitivity",sprintf("Candidate sensitivity was %.3f (%d/%d; exact 95%% CI %.3f–%.3f). The exact event-level CI does not model clustering by sample or site.",candidate_ci["estimate"],cand_tp,event_den,candidate_ci["lower"],candidate_ci["upper"]),"","## 4. Subject-level sensitivity",sprintf("At least one published event was detected in %d/%d positive samples (%.3f; exact 95%% CI %.3f–%.3f).",sum(sample_status$detected_candidate),nrow(sample_status),sample_ci["estimate"],sample_ci["lower"],sample_ci["upper"]),"","## 5. High-confidence tier",sprintf("High-confidence event sensitivity was %.3f (%d/%d; exact 95%% CI %.3f–%.3f); high-confidence sample sensitivity was %.3f (%d/%d; exact 95%% CI %.3f–%.3f). Candidate sensitivity remains primary for screening.",high_ci["estimate"],high_tp,event_den,high_ci["lower"],high_ci["upper"],high_sample_ci["estimate"],sum(sample_status$detected_high_confidence),nrow(sample_status),high_sample_ci["lower"],high_sample_ci["upper"]),"","## 6. Main Ratio stratification","Results use the prespecified <=25, 26–50, 51–75, and >75 bins. Main Ratio QC is secondary and was not used to alter the operating point.","","## 7. Site-level results","Several published events share reference sites; site-level results are descriptive.","","## 8. Candidate burden",sprintf("There were %d unmatched candidates across %d callable bases (%.3f per 1000 callable bases). These are not false positives because negative truth is incomplete.",nrow(unmatched),global_burden$callable_bases,global_burden$unmatched_candidates_per_1000_callable_bases),sprintf("Specificity is NOT_ESTIMABLE. Apparent precision against published truth was %.3f and apparent F1 was %.3f; both are supplemental and biased by incomplete negative truth.",apparent_precision,apparent_f1),"","## 9. Missed published events",sprintf("The locked evaluation missed %d evaluable published events. Failure annotations document limitations only and cannot motivate changes on this dataset.",event_den-cand_tp),"","## 10. Calibration vs locked performance","Only candidate sensitivity, high-confidence sensitivity, and candidate burden were compared; no statistical selection test was performed.","","## 11. Comparator if available","A published PHFinder comparator was not created because performance on exactly the same locked truth could not be reconstructed without ambiguity.","","## 12. Limitations","The publication provides positive-event truth but not exhaustive negative truth. Events are clustered within samples and sites. Exact event-level intervals should therefore not be overinterpreted; the biological-sample bootstrap is secondary.","","## 13. No post-hoc tuning statement","posthoc_threshold_tuning_performed = FALSE. patient_data_used = FALSE. PHFinder locked test is now evaluation-only and cannot be reused for development; future algorithmic improvement requires a new independent dataset.")
writeLines(report,file.path(reports,"phfinder_locked_external_validation_report.md"))
# Qualitative adjudication after the single locked run. No post-hoc numerical
# success boundary is introduced: the report records the observed evidence and
# its limitations, while Frozen v3 remains unchanged.
decision <- "PROMISING_BUT_LIMITED"
decision_text <- c("# Heteroplasmy module validation decision","",paste0("Decision: **",decision,"**"),"",sprintf("The qualitative decision reflects locked event sensitivity (%.3f), positive-sample sensitivity (%.3f), unmatched burden (%.3f/1000 callable bases), calibration-to-locked candidate-sensitivity change (%+.3f), and high-confidence sensitivity (%.3f).",candidate_ci["estimate"],sample_ci["estimate"],global_burden$unmatched_candidates_per_1000_callable_bases,comparison$absolute_difference[comparison$metric=="candidate_sensitivity"],high_ci["estimate"]),"","PHFinder negative truth is incomplete, events cluster within samples and sites, and high-confidence performance is a secondary tier. The decision uses no newly defined numeric success threshold and does not alter Frozen v3.","","posthoc_threshold_tuning_performed = FALSE. patient_data_used = FALSE. Future improvement requires a new independent dataset.")
writeLines(decision_text,file.path(reports,"heteroplasmy_module_validation_decision.md"))
stopifnot(sha(paths$frozen)==expected["frozen"],!manifest$posthoc_threshold_tuning_performed,!manifest$patient_data_used)
cat("Locked PHFinder external validation complete with Frozen v3 only.\n")
