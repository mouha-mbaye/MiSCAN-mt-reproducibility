safe_ratio <- function(a,b) ifelse(is.finite(a)&is.finite(b)&b>0,a/b,NA_real_)

peak_signal_metrics <- function(trace, peak_location, called_base, alignment_window=5L,
                                noise_window=20L, exclusion_window=3L) {
  if(!is.matrix(trace)||!all(c("A","C","G","T")%in%colnames(trace)))stop("Trace must contain A/C/G/T channels")
  p<-as.integer(peak_location);if(p<1L||p>nrow(trace))stop("Invalid peak location")
  center<-as.numeric(trace[p,c("A","C","G","T")]);names(center)<-c("A","C","G","T")
  ranked<-order(center,decreasing=TRUE);major<-names(center)[ranked[1L]];minor<-names(center)[ranked[2L]]
  major_height<-center[[major]];minor_height<-center[[minor]]
  candidates<-setdiff(names(center),major);lo<-max(1L,p-alignment_window);hi<-min(nrow(trace),p+alignment_window)
  maxima<-vapply(candidates,function(b)max(trace[lo:hi,b],na.rm=TRUE),numeric(1));neighbor_base<-names(which.max(maxima));neighbor_height<-maxima[[neighbor_base]];neighbor_at<-which.max(trace[lo:hi,neighbor_base])+lo-1L
  nlo<-max(1L,p-noise_window);nhi<-min(nrow(trace),p+noise_window);outside<-setdiff(nlo:nhi,max(1L,p-exclusion_window):min(nrow(trace),p+exclusion_window));secondary<-setdiff(c("A","C","G","T"),major)
  background<-if(length(outside))median(as.numeric(trace[outside,secondary,drop=FALSE]),na.rm=TRUE)else NA_real_
  local_signal<-median(rowSums(trace[nlo:nhi,c("A","C","G","T"),drop=FALSE]),na.rm=TRUE)
  data.frame(called_base=called_base,major_base=major,minor_base=minor,major_peak_height=major_height,minor_peak_height=minor_height,minor_peak_fraction=safe_ratio(minor_height,major_height+minor_height),minor_to_major_ratio=safe_ratio(minor_height,major_height),exact_PLOC_minor_peak_fraction=safe_ratio(minor_height,major_height+minor_height),exact_PLOC_minor_to_major_ratio=safe_ratio(minor_height,major_height),peak_location=p,neighbor_peak_base=neighbor_base,neighbor_peak_maximum=neighbor_height,neighbor_peak_offset=neighbor_at-p,neighbor_to_major_ratio=safe_ratio(neighbor_height,major_height),local_peak_displacement_warning=neighbor_at!=p,secondary_peak_offset=neighbor_at-p,local_signal_median=local_signal,local_secondary_background=background,local_noise_ratio=safe_ratio(background,major_height),background_to_exact_minor_ratio=safe_ratio(background,minor_height),stringsAsFactors=FALSE)
}

flank_quality_metrics <- function(quality,index,flank=5L) {
  take<-function(ix)if(length(ix))median(quality[ix],na.rm=TRUE)else NA_real_;n<-length(quality)
  left<-if(index>1L)seq.int(max(1L,index-flank),index-1L)else integer();right<-if(index<n)seq.int(index+1L,min(n,index+flank))else integer()
  local<-max(1L,index-flank):min(n,index+flank)
  data.frame(base_quality=quality[index],left_flank_quality=take(left),right_flank_quality=take(right),local_median_quality=take(local))
}

homopolymer_length_at <- function(reference,position) {
  if(is.null(reference)||is.na(position)||position<1L||position>nchar(reference))return(NA_integer_);b<-substring(reference,position,position);l<-position;while(l>1L&&substring(reference,l-1L,l-1L)==b)l<-l-1L;r<-position;while(r<nchar(reference)&&substring(reference,r+1L,r+1L)==b)r<-r+1L;r-l+1L
}

classify_trace_event <- function(event,cfg) {
  required<-c("base_quality","minor_peak_fraction","secondary_peak_offset","local_noise_ratio","distance_from_trimmed_start","distance_from_trimmed_end","is_repeat_region","nuclear_competition_warning")
  if(any(!required%in%names(event)))stop("Incomplete trace event")
  if(!is.finite(event$minor_peak_fraction)||!is.finite(event$base_quality))return(c(trace_class="insufficient_trace_quality",confidence_class=NA_character_))
  candidate<-event$minor_peak_fraction>=cfg$minor_peak$minimum_fraction&&event$minor_peak_fraction<=cfg$minor_peak$maximum_fraction
  if(!candidate)return(c(trace_class=if(event$base_quality>=cfg$quality$minimum_candidate_phred)"homoplasmic_trace"else"insufficient_trace_quality",confidence_class=NA_character_))
  aligned<-abs(event$secondary_peak_offset)<=cfg$peak_alignment$maximum_offset_points
  clean<-event$local_noise_ratio<=cfg$noise$maximum_local_noise_ratio&&(!"neighboring_secondary_peak_fraction"%in%names(event)||is.na(event$neighboring_secondary_peak_fraction)||event$neighboring_secondary_peak_fraction<=cfg$noise$maximum_neighboring_secondary_peak_fraction)
  if(!aligned||!clean)return(c(trace_class="ambiguous_trace",confidence_class=NA_character_))
  edge<-min(event$distance_from_trimmed_start,event$distance_from_trimmed_end)<cfg$edge_distance$minimum_distance_from_trimmed_edge
  strand_ok<-!isTRUE(cfg$strand_support$high_confidence_requires_bidirectional)||("bidirectional_supported"%in%names(event)&&isTRUE(event$bidirectional_supported))
  high<-event$base_quality>=cfg$quality$minimum_high_confidence_phred&&event$minor_peak_fraction>=cfg$minor_peak$high_confidence_minimum_fraction&&!edge&&!isTRUE(event$is_repeat_region)&&!isTRUE(event$nuclear_competition_warning)&&strand_ok
  c(trace_class="candidate_heteroplasmy",confidence_class=if(high)"candidate_heteroplasmy_high_confidence"else"candidate_heteroplasmy_low_confidence")
}

screen_trace <- function(trace_data,cfg,reference=NULL,projection=NULL,identity_class=NA_character_,trim_start=1L,trim_end=length(trace_data$called_bases)) {
  n<-length(trace_data$called_bases);if(trim_end>n)trim_end<-n;disqualifying<-unlist(cfg$nuclear_competition$disqualifying_identity_classes);out<-vector("list",n)
  for(i in seq_len(n)){m<-peak_signal_metrics(trace_data$trace,trace_data$peak_locations[i],trace_data$called_bases[i],cfg$peak_alignment$search_window_points,cfg$noise$local_window_points,cfg$noise$exclusion_window_points);q<-flank_quality_metrics(trace_data$qualities,i,cfg$quality$flank_bases);rp<-if(is.null(projection))NA_integer_ else projection$reference_position[match(i,projection$called_base_index)];rb<-if(is.null(reference)||is.na(rp))NA_character_ else substring(reference,rp,rp);rep<-if(is.null(reference)||is.na(rp))data.frame(repeat_context=NA_character_,is_repeat_region=FALSE)else detect_repeat_context(reference,rp,cfg$repeat_context$window_bases,cfg$repeat_context$maximum_motif_length,cfg$repeat_context$minimum_repeat_units)[c("repeat_context","is_repeat_region")];out[[i]]<-cbind(m,q,distance_from_trimmed_start=i-trim_start,distance_from_trimmed_end=trim_end-i,neighboring_secondary_peak_fraction=NA_real_,reference_position=rp,reference_base=rb,repeat_context=rep$repeat_context,homopolymer_length=homopolymer_length_at(reference,rp),is_repeat_region=rep$is_repeat_region,identity_class=identity_class,nuclear_competition_warning=identity_class%in%disqualifying)}
  z<-do.call(rbind,out);z$edge_warning<-pmin(z$distance_from_trimmed_start,z$distance_from_trimmed_end)<cfg$edge_distance$minimum_distance_from_trimmed_edge;for(i in seq_len(n)){neighbors<-intersect(c(i-1L,i+1L),seq_len(n));z$neighboring_secondary_peak_fraction[i]<-if(length(neighbors))max(z$minor_peak_fraction[neighbors],na.rm=TRUE)else NA_real_};classes<-lapply(seq_len(n),function(i)classify_trace_event(z[i,],cfg));z$trace_class<-vapply(classes,`[[`,character(1),"trace_class");z$confidence_class<-vapply(classes,function(x){y<-x[["confidence_class"]];if(is.na(y))NA_character_ else y},character(1));z
}

summarize_subject_candidates <- function(events) {
  z<-events[events$trace_class=="candidate_heteroplasmy"&!is.na(events$reference_position),,drop=FALSE];if(!nrow(z))return(data.frame())
  z$allele_pair<-vapply(seq_len(nrow(z)),function(i)paste(sort(c(z$major_base[i],z$minor_base[i])),collapse="/"),character(1));key<-interaction(z$candidate_subject_id,z$locus,z$reference_position,z$allele_pair,drop=TRUE,sep="\t")
  do.call(rbind,lapply(split(z,key),function(x){bidir<-any(x$strand=="+")&&any(x$strand=="-");data.frame(candidate_subject_id=x$candidate_subject_id[1],locus=x$locus[1],reference_position=x$reference_position[1],major_minor_allele_pair=x$allele_pair[1],number_supporting_reads=length(unique(x$filename)),number_forward_reads=length(unique(x$filename[x$strand=="+"])),number_reverse_reads=length(unique(x$filename[x$strand=="-"])),bidirectional_support=bidir,median_minor_peak_fraction=median(x$minor_peak_fraction),minimum_minor_peak_fraction=min(x$minor_peak_fraction),maximum_minor_peak_fraction=max(x$minor_peak_fraction),subject_trace_status=if(bidir)"bidirectional_candidate"else"single_strand_candidate",bidirectional_supported=bidir,metric_definition_note="minor_peak_fraction is a relative chromatographic signal metric, not molecular VAF",stringsAsFactors=FALSE)}))
}
