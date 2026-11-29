parse_validation_config <- function(path) {
  if (!exists("read_simple_yaml",mode="function")) stop("read_simple_yaml() must be loaded")
  x<-read_simple_yaml(path)
  x$snv$phred_thresholds<-as.integer(strsplit(as.character(x$snv$phred_thresholds),",",fixed=TRUE)[[1]])
  if(!identical(x$snv$phred_thresholds,c(20L,25L,30L))) stop("Expected configured Phred thresholds 20,25,30")
  if(x$indel$flank_window<1||x$indel$repeat_window<1||x$indel$minimum_flank_phred<0)stop("Invalid validation threshold")
  x
}

circular_position <- function(x,n=16569L) ((as.integer(x)-1L)%%n)+1L
circular_positions <- function(center,left,right,n=16569L)circular_position(seq.int(center-left,center+right),n)
circular_subsequence <- function(reference,positions)paste0(substring(reference,positions,positions),collapse="")

detect_repeat_context <- function(reference,position,window=10L,max_motif_length=3L,min_repeat_units=3L) {
  pos<-circular_positions(position,window,window,nchar(reference));s<-circular_subsequence(reference,pos)
  best_motif<-NA_character_;best_bases<-0L;best_units<-0L
  for(m in seq_len(max_motif_length)) for(start in seq_len(nchar(s)-m+1L)){
    motif<-substr(s,start,start+m-1L);units<-0L;j<-start
    while(j+m-1L<=nchar(s)&&substr(s,j,j+m-1L)==motif){units<-units+1L;j<-j+m}
    bases<-units*m
    if(units>=min_repeat_units&&(bases>best_bases||(bases==best_bases&&m<nchar(best_motif)))){
      best_motif<-motif;best_bases<-bases;best_units<-units
    }
  }
  data.frame(repeat_context=s,repeat_motif=best_motif,repeat_length=best_bases,
    is_repeat_region=!is.na(best_motif)&&best_units>=min_repeat_units,stringsAsFactors=FALSE)
}

normalize_indel <- function(position,ref,alt,reference) {
  n<-nchar(reference);position<-as.integer(position);ref<-toupper(ref);alt<-toupper(alt)
  if(alt=="-"){
    anchor<-circular_position(position-1L,n);a<-substring(reference,anchor,anchor)
    position<-anchor;ref<-paste0(a,ref);alt<-a
  }
  if(nchar(ref)==nchar(alt))stop("Not an indel")
  # Minimal anchored alleles, retaining one common anchor base.
  while(nchar(ref)>1L&&nchar(alt)>1L&&substr(ref,nchar(ref),nchar(ref))==substr(alt,nchar(alt),nchar(alt))){ref<-substr(ref,1,nchar(ref)-1L);alt<-substr(alt,1,nchar(alt)-1L)}
  while(nchar(ref)>1L&&nchar(alt)>1L&&substr(ref,1,1)==substr(alt,1,1)){ref<-substr(ref,2,nchar(ref));alt<-substr(alt,2,nchar(alt));position<-circular_position(position+1L,n)}
  original_position<-position;shift<-0L
  repeat{
    prev<-circular_position(position-1L,n);b<-substring(reference,prev,prev)
    long<-if(nchar(ref)>nchar(alt))ref else alt
    if(substr(long,nchar(long),nchar(long))!=b||shift>=n)break
    drop_last<-function(x)if(nchar(x)>1L)substr(x,1,nchar(x)-1L)else ""
    ref<-paste0(b,drop_last(ref));alt<-paste0(b,drop_last(alt))
    position<-prev;shift<-shift+1L
    if(position==original_position)break
  }
  type<-if(nchar(ref)>nchar(alt))"del" else "ins"
  label<-sprintf("m.%d%s>%s",position,ref,alt)
  data.frame(normalized_position=position,normalized_ref=ref,normalized_alt=alt,
    normalized_label=label,normalization_shift=shift,normalized_type=type,stringsAsFactors=FALSE)
}

flank_quality_metrics <- function(read_positions,event_position,window=5L,genome_length=16569L,event_end=event_position,minimum_phred=20) {
  left<-circular_position(seq.int(event_position-window,event_position-1L),genome_length)
  right<-circular_position(seq.int(event_end+1L,event_end+window),genome_length)
  lq<-read_positions$base_quality[match(left,read_positions$reference_position)]
  rq<-read_positions$base_quality[match(right,read_positions$reference_position)]
  allq<-c(lq,rq);finite<-allq[is.finite(allq)]
  data.frame(left_flank_min_quality=if(any(is.finite(lq)))min(lq,na.rm=TRUE)else NA_real_,
    right_flank_min_quality=if(any(is.finite(rq)))min(rq,na.rm=TRUE)else NA_real_,
    flank_median_quality=if(length(finite))median(finite)else NA_real_,
    flank_low_quality_fraction=if(length(allq))sum(is.na(allq)|allq<minimum_phred)/length(allq)else NA_real_)
}

indels_from_aligned_strings <- function(aligned_query,aligned_reference,reference_positions,reference) {
  q<-strsplit(aligned_query,"",fixed=TRUE)[[1]];r<-strsplit(aligned_reference,"",fixed=TRUE)[[1]]
  if(length(q)!=length(r))stop("Aligned strings differ in length")
  out<-list();ref_index<-cumsum(r!="-")
  add_runs<-function(mask,type){
    rr<-rle(mask);ends<-cumsum(rr$lengths);starts<-ends-rr$lengths+1L
    which_runs<-which(rr$values)
    for(k in which_runs){idx<-starts[k]:ends[k]
      if(type=="deletion"){
        pos<-reference_positions[ref_index[idx[1]]]
        z<-normalize_indel(pos,paste0(r[idx],collapse=""),"-",reference)
      }else{
        anchor_i<-max(1L,ref_index[idx[1]]);pos<-reference_positions[anchor_i];a<-substring(reference,pos,pos)
        z<-normalize_indel(pos,a,paste0(a,paste0(q[idx],collapse="")),reference)
      }
      out[[length(out)+1L]]<<-z
    }
  }
  add_runs(q=="-"&r!="-","deletion");add_runs(r=="-"&q!="-","insertion")
  if(length(out))do.call(rbind,out)else data.frame(normalized_position=integer(),normalized_ref=character(),normalized_alt=character(),normalized_label=character(),normalization_shift=integer(),normalized_type=character())
}

reconcile_snv_at_threshold <- function(x,threshold) {
  x<-x[!duplicated(x$filename),,drop=FALSE]
  good<-x$observed_base%in%c("A","C","G","T")&is.finite(x$base_quality)&x$base_quality>=threshold
  alleles<-unique(x$observed_base[good]);ref<-x$reference_base[1]
  definitive<-length(alleles)==1L&&alleles!=ref
  data.frame(definitive_SNV=definitive,alternate_base=if(definitive)alleles else NA_character_,
    number_reads_supporting=if(definitive)sum(good&x$observed_base==alleles)else 0L,
    number_reads_callable=sum(good),base_quality=if(definitive)max(x$base_quality[good&x$observed_base==alleles])else NA_real_)
}

classify_indel <- function(is_repeat,low_flank,alignment_sensitive,local_support,stronger_support=FALSE) {
  if(isTRUE(is_repeat))"candidate_indel_repeat_region" else if(isTRUE(low_flank))"candidate_indel_low_flank_quality" else if(isTRUE(alignment_sensitive))"candidate_indel_alignment_sensitive" else if(isTRUE(local_support)||isTRUE(stronger_support))"candidate_indel_supported" else "candidate_indel_uncertain"
}

reconcile_indel_reads <- function(normalized_labels,read_ids,available_reads=length(unique(read_ids))) {
  if(length(normalized_labels)!=length(read_ids))stop("Indel label/read lengths differ")
  counts<-table(normalized_labels)
  data.frame(stronger_support=any(counts>1L),
    manual_review_required=available_reads>1L&&length(unique(normalized_labels))>1L,
    number_distinct_normalized_indels=length(unique(normalized_labels)))
}
