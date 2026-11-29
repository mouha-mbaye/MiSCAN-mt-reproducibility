#!/usr/bin/env Rscript
required <- c("dplyr","readr","tidyr","ggplot2")
missing <- required[!vapply(required, requireNamespace, quietly=TRUE, FUN.VALUE=logical(1))]
if(length(missing)) stop("Missing packages: ",paste(missing,collapse=", "))
cmd <- commandArgs(FALSE); fa <- grep("^--file=",cmd,value=TRUE)
script <- if(length(fa)) sub("^--file=","",fa[1]) else "bin/call_variants.R"
root <- normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"R","analytical_eligibility.R"))
source(file.path(root,"R","alignment.R"))
source(file.path(root,"R","variant_calling.R"))
args <- commandArgs(TRUE)
if(length(args)!=9L) stop(paste("Usage: call_variants.R <variant_config.yml> <eligibility_config.yml>",
  "<trimmed_metrics.tsv> <mtdna.paf> <nuclear.paf> <analytical_subjects.tsv>",
  "<reference.fasta> <targets.tsv> <output_dir>"))
names(args)<-c("config","eligibility_config","metrics","mt_paf","nuc_paf","eligibility","reference","targets","out")
for(p in args[-9]) if(!file.exists(p)) stop("Missing input: ",p)
cfg <- parse_variant_config(args["config"]); ecfg <- read_simple_yaml(args["eligibility_config"])
rd <- function(p) readr::read_tsv(p,show_col_types=FALSE,progress=FALSE,na=c("","NA"))
metrics <- readr::read_tsv(args["metrics"],col_types=readr::cols(.default=readr::col_character()),progress=FALSE,na=c("","NA")) |>
  dplyr::mutate(cutoff=as.numeric(.data$cutoff),trimmed_length=as.integer(.data$trimmed_length))
eligible_all <- rd(args["eligibility"]); targets <- rd(args["targets"])
if(any(abs(metrics$cutoff-cfg$analysis$mott_cutoff)>1e-9,na.rm=TRUE)) stop("Trimmed metrics do not match configured Mott cutoff")
if(anyDuplicated(metrics$filename)) stop("Duplicate filename in trimmed metrics")

ref_lines <- readLines(args["reference"],warn=FALSE)
reference <- paste0(ref_lines[!grepl("^>",ref_lines)],collapse="") |> toupper()
if(nchar(reference)!=cfg$reference$genome_length) stop("Reference length differs from configuration")
checksum <- unname(tools::md5sum(args["reference"]))
sha256_actual <- trimws(strsplit(system2("sha256sum",args["reference"],stdout=TRUE)," ",fixed=TRUE)[[1]][1])
if(sha256_actual!=cfg$reference$sha256) stop("Reference SHA-256 differs from configuration")

parse_paf <- function(path) {
  z <- readLines(path,warn=FALSE); if(!length(z)) return(data.frame())
  dplyr::bind_rows(lapply(z,function(s){
    f<-strsplit(s,"\t",fixed=TRUE)[[1]]; tags<-f[-seq_len(12)]
    data.frame(read_id=sub("\\|.*$","",f[1]),filename=paste0(sub("\\|.*$","",f[1]),".ab1"),
      qlength=as.integer(f[2]),qstart=as.integer(f[3]),qend=as.integer(f[4]),strand=f[5],
      reference_name=f[6],rstart=as.integer(f[8]),rend=as.integer(f[9]),matches=as.integer(f[10]),
      block=as.integer(f[11]),mapq=as.integer(f[12]),score=suppressWarnings(as.numeric(get_paf_tag(tags,"AS","i"))),
      type=get_paf_tag(tags,"tp","A"),cigar=get_paf_tag(tags,"cg","Z"),stringsAsFactors=FALSE)
  }))
}
mt <- parse_paf(args["mt_paf"]); nuc <- parse_paf(args["nuc_paf"])
mt <- mt[is.na(mt$type)|mt$type=="P",,drop=FALSE]; nuc <- nuc[is.na(nuc$type)|nuc$type=="P",,drop=FALSE]
if(anyNA(mt$cigar)) stop("Mitochondrial PAF must contain cg:Z CIGAR tags")
if(any(!mt$filename%in%metrics$filename)) stop("Unlinked mitochondrial PAF query")

# Reconstruct the same direct read-level evidence used by Step 7, then permit
# only mt-compatible reads within the exact eligible subject-locus population.
bestrow <- function(x) x[order(-replace(x$score,is.na(x$score),-Inf),-x$mapq),,drop=FALSE][1,]
read_evidence <- dplyr::bind_rows(lapply(seq_len(nrow(metrics)),function(i){
  m<-metrics[i,]; a<-mt[mt$filename==m$filename,,drop=FALSE]; n<-nuc[nuc$filename==m$filename,,drop=FALSE]
  circ<-nrow(a)>1L&&m$locus=="DLOOP"&&length(unique(a$strand))==1L&&any(a$rstart<576L)&&any(a$rend>16024L)
  complex<-nrow(a)>1L&&!circ||nrow(n)>1L; bn<-if(nrow(n))bestrow(n) else NULL
  al<-if(nrow(a))min(m$trimmed_length,sum(vapply(split(a,seq_len(nrow(a))),function(z) parse_cigar_counts(z$cigar)[["query"]],numeric(1)))) else NA_real_
  ni<-if(nrow(n))bn$matches/bn$block else NA_real_; nal<-if(nrow(n))parse_cigar_counts(bn$cigar)[["query"]] else NA_real_
  row<-data.frame(filename=m$filename,candidate_subject_id=m$candidate_subject_id,group=m$group,locus=m$locus,
    trimmed_length=m$trimmed_length,mtdna_mapped=nrow(a)>0,mtdna_aligned_query_bases=al,
    mtdna_query_coverage=if(nrow(a))al/m$trimmed_length else NA_real_,
    mtdna_identity=if(nrow(a))sum(a$matches)/sum(a$block) else NA_real_,
    mtdna_alignment_score=if(nrow(a))sum(a$score,na.rm=TRUE) else NA_real_,
    nuclear_mapped=nrow(n)>0,nuclear_identity=ni,nuclear_aligned_query_bases=nal,
    nuclear_query_coverage=if(nrow(n))nal/m$trimmed_length else NA_real_,nuclear_alignment_score=if(nrow(n))bn$score else NA_real_,
    complex_alignment=complex,expected_locus_overlap=nrow(a)>0,stringsAsFactors=FALSE)
  row$delta_identity<-row$mtdna_identity-row$nuclear_identity
  row$delta_query_coverage<-row$mtdna_query_coverage-row$nuclear_query_coverage
  row$delta_aligned_query_bases<-row$mtdna_aligned_query_bases-row$nuclear_aligned_query_bases
  locus_parameters <- ecfg$scenarios[[cfg$analysis$analytical_scenario]]$loci[[m$locus]]
  if(is.null(locus_parameters)) stop("No eligibility parameters for locus ",m$locus)
  ev<-evaluate_read_evidence(as.list(row),locus_parameters,ecfg$nuclear_competition)
  row$read_analytical_evidence<-ev[["evidence"]];row
}))
eligible <- eligible_all |>
  dplyr::filter(abs(.data$cutoff-cfg$analysis$mott_cutoff)<1e-9,
    .data$scenario==cfg$analysis$analytical_scenario,.data$analytical_status=="eligible_mtDNA") |>
  dplyr::distinct(.data$candidate_subject_id,.data$group,.data$locus)
if(!nrow(eligible)) stop("No eligible subject-locus units found")
if(anyDuplicated(paste(eligible$candidate_subject_id,eligible$locus))) stop("Duplicate eligible subject-locus")
contributing <- read_evidence |>
  dplyr::inner_join(eligible,by=c("candidate_subject_id","group","locus")) |>
  dplyr::filter(.data$read_analytical_evidence=="mt")
missing_contributors <- !paste(eligible$candidate_subject_id,eligible$locus)%in%paste(contributing$candidate_subject_id,contributing$locus)
if(any(missing_contributors))
  stop("Eligible subject-locus without mt-compatible contributing read: ",
       paste(paste(eligible$candidate_subject_id[missing_contributors],eligible$locus[missing_contributors],sep="/"),collapse=", "),
       "; reconstructed evidence examples: ",
       paste(utils::head(paste(read_evidence$filename,read_evidence$read_analytical_evidence,sep="="),10),collapse=", "))

# Convert primary alignment CIGARs to quality-aware observations.
pos_reads<-list();ins_reads<-list();j<-0L;k<-0L
for(i in seq_len(nrow(contributing))){
  m<-metrics[match(contributing$filename[i],metrics$filename),]
  seq<-m$trimmed_sequence;qual<-split_integer_csv(m$trimmed_quality_scores)
  aa<-mt[mt$filename==m$filename,,drop=FALSE]
  for(s in seq_len(nrow(aa))){
    z<-alignment_to_observations(as.list(aa[s,]),seq,qual,reference,cfg$base_calling$minimum_phred,cfg$reference$genome_length)
    if(nrow(z$position)){j<-j+1L;z$position$read_id<-m$filename;z$position$filename<-m$filename;z$position$candidate_subject_id<-m$candidate_subject_id;z$position$group<-m$group;z$position$locus<-m$locus;pos_reads[[j]]<-z$position}
    if(nrow(z$insertion)){k<-k+1L;z$insertion$read_id<-m$filename;z$insertion$filename<-m$filename;z$insertion$candidate_subject_id<-m$candidate_subject_id;z$insertion$group<-m$group;z$insertion$locus<-m$locus;ins_reads[[k]]<-z$insertion}
  }
}
read_positions<-dplyr::bind_rows(pos_reads);read_insertions<-dplyr::bind_rows(ins_reads)
validate_reference_bases(read_positions,reference)

# Collapse technical alignment segments within reads, then reconcile biological subjects.
read_positions <- read_positions |>
  dplyr::group_by(.data$filename,.data$candidate_subject_id,.data$group,.data$locus,.data$reference_position) |>
  dplyr::slice_max(dplyr::if_else(.data$call_status%in%c("reference","variant","deletion"),2L,1L),n=1,with_ties=FALSE) |>
  dplyr::ungroup()
subject_obs <- dplyr::bind_rows(lapply(split(read_positions,paste(read_positions$candidate_subject_id,read_positions$locus,read_positions$reference_position,sep="\t")),function(x){
  z<-reconcile_position(x);z$candidate_subject_id<-x$candidate_subject_id[1];z$group<-x$group[1];z$locus<-x$locus[1];z
}))
domain <- function(l){r<-targets[targets$locus==l,];if(!nrow(r))stop("Missing target for ",l);if(r$start<=r$end)seq(r$start,r$end) else c(seq(r$start,cfg$reference$genome_length),seq_len(r$end))}
grid <- dplyr::bind_rows(lapply(seq_len(nrow(eligible)),function(i)data.frame(candidate_subject_id=eligible$candidate_subject_id[i],group=eligible$group[i],locus=eligible$locus[i],reference_position=domain(eligible$locus[i]))))
calls <- grid |> dplyr::left_join(subject_obs,by=c("candidate_subject_id","group","locus","reference_position")) |>
  dplyr::mutate(reference_base=substring(reference,.data$reference_position,.data$reference_position),
    call_status=dplyr::coalesce(.data$call_status,"not_callable"),variant_type=dplyr::coalesce(.data$variant_type,"none"),
    read_support=dplyr::coalesce(.data$read_support,""),number_reads_supporting=dplyr::coalesce(.data$number_reads_supporting,0L),
    number_reads_callable=dplyr::coalesce(.data$number_reads_callable,0L),strand=dplyr::coalesce(.data$strand,""),
    analytical_scenario=cfg$analysis$analytical_scenario,mott_cutoff=cfg$analysis$mott_cutoff)
validate_reference_bases(calls,reference)
if(anyDuplicated(paste(calls$candidate_subject_id,calls$locus,calls$reference_position))) stop("Duplicate subject-locus-position calls")

# Definitive substitutions/deletions; a multi-base deletion is one event by label.
substitutions <- calls |> dplyr::filter(.data$call_status=="variant") |>
  dplyr::transmute(candidate_subject_id=.data$candidate_subject_id,group=.data$group,locus=.data$locus,
    reference_position=.data$reference_position,reference_base=.data$reference_base,alternate_base=.data$subject_base,
    variant_type=.data$variant_type,variant_label=.data$variant_label,base_quality=.data$base_quality,
    read_support=.data$read_support,analytical_scenario=.data$analytical_scenario,mott_cutoff=.data$mott_cutoff) |>
  dplyr::distinct(.data$candidate_subject_id,.data$locus,.data$variant_label,.keep_all=TRUE)
deletions <- calls |> dplyr::filter(.data$call_status=="deletion") |>
  dplyr::arrange(.data$candidate_subject_id,.data$locus,.data$variant_label,.data$reference_position) |>
  dplyr::group_by(.data$candidate_subject_id,.data$group,.data$locus,.data$variant_label) |>
  dplyr::summarise(reference_position=min(.data$reference_position),reference_base=paste0(.data$reference_base,collapse=""),
    alternate_base="-",variant_type="deletion",base_quality=NA_real_,
    read_support=paste(sort(unique(unlist(strsplit(.data$read_support,";",fixed=TRUE)))),collapse=";"),
    analytical_scenario=dplyr::first(.data$analytical_scenario),mott_cutoff=dplyr::first(.data$mott_cutoff),.groups="drop") |>
  dplyr::select(dplyr::all_of(names(substitutions)))
variants <- dplyr::bind_rows(substitutions,deletions)

# Reconcile insertions against all reads callable across their boundary.
subject_insertions<-list()
if(nrow(read_insertions)) for(key in unique(paste(read_insertions$candidate_subject_id,read_insertions$locus,read_insertions$reference_position,sep="\t"))){
  x<-read_insertions[paste(read_insertions$candidate_subject_id,read_insertions$locus,read_insertions$reference_position,sep="\t")==key,,drop=FALSE]
  hi<-x[x$call_status=="variant",,drop=FALSE]; anchor<-x$reference_position[1]; nxt<-if(anchor==cfg$reference$genome_length)1L else anchor+1L
  rp<-read_positions[read_positions$candidate_subject_id==x$candidate_subject_id[1]&read_positions$locus==x$locus[1]&read_positions$reference_position%in%c(anchor,nxt)&read_positions$call_status%in%c("reference","variant","deletion"),]
  boundary_reads<-intersect(unique(rp$filename[rp$reference_position==anchor]),unique(rp$filename[rp$reference_position==nxt]))
  labels<-unique(hi$variant_label); support<-unique(hi$filename)
  status<-if(length(labels)==1L&&setequal(boundary_reads,support))"variant" else "discordant"
  subject_insertions[[length(subject_insertions)+1L]]<-data.frame(candidate_subject_id=x$candidate_subject_id[1],group=x$group[1],locus=x$locus[1],reference_position=anchor,reference_base=x$reference_base[1],alternate_base=if(status=="variant")hi$alternate_base[1] else NA_character_,variant_type="insertion",variant_label=if(status=="variant")labels else NA_character_,base_quality=if(nrow(hi))max(hi$base_quality,na.rm=TRUE) else NA_real_,read_support=paste(sort(support),collapse=";"),analytical_scenario=cfg$analysis$analytical_scenario,mott_cutoff=cfg$analysis$mott_cutoff,insertion_status=status,number_reads_callable=length(boundary_reads),stringsAsFactors=FALSE)
}
subject_insertions<-dplyr::bind_rows(subject_insertions)
if(nrow(subject_insertions)) variants<-dplyr::bind_rows(variants,subject_insertions|>dplyr::filter(.data$insertion_status=="variant")|>dplyr::select(dplyr::all_of(names(variants))))

callable_status<-c("reference","variant","deletion")
callability <- calls |> dplyr::group_by(.data$group,.data$locus,.data$reference_position) |>
  dplyr::summarise(n_eligible_subjects=dplyr::n(),n_callable=sum(.data$call_status%in%callable_status),
    callable_fraction=.data$n_callable/.data$n_eligible_subjects,n_reference=sum(.data$call_status=="reference"),
    n_variant=sum(.data$call_status%in%c("variant","deletion")),n_ambiguous=sum(.data$call_status=="ambiguous"),
    n_low_quality=sum(.data$call_status=="low_quality"),n_discordant=sum(.data$call_status=="discordant"),
    n_not_callable=sum(.data$call_status=="not_callable"),.groups="drop")
summary <- variants |> dplyr::group_by(.data$locus,.data$reference_position,.data$reference_base,.data$alternate_base,.data$variant_label,.data$group) |>
  dplyr::summarise(n_variant=dplyr::n_distinct(.data$candidate_subject_id),.groups="drop") |>
  dplyr::left_join(callability|>dplyr::select(dplyr::all_of(c("locus","reference_position","group","n_callable"))),by=c("locus","reference_position","group")) |>
  dplyr::mutate(variant_frequency=.data$n_variant/.data$n_callable)

multi_ids <- read_evidence |> dplyr::count(.data$candidate_subject_id,.data$locus) |> dplyr::filter(.data$n>1) |>
  dplyr::semi_join(eligible,by=c("candidate_subject_id","locus"))
multi_position_review <- read_positions |> dplyr::semi_join(multi_ids,by=c("candidate_subject_id","locus")) |>
  dplyr::group_by(.data$candidate_subject_id,.data$group,.data$locus,.data$reference_position) |>
  dplyr::summarise(number_contributing_reads=dplyr::n_distinct(.data$filename),read_observations=paste(sort(unique(paste(.data$filename,.data$call_status,.data$observed_base,sep=":"))),collapse=";"),.groups="drop") |>
  dplyr::left_join(calls|>dplyr::select(dplyr::all_of(c("candidate_subject_id","locus","reference_position")),subject_call_status="call_status",subject_base="subject_base"),by=c("candidate_subject_id","locus","reference_position")) |>
  dplyr::mutate(review_level="position")
multi_selection_review <- read_evidence |> dplyr::semi_join(multi_ids,by=c("candidate_subject_id","locus")) |>
  dplyr::group_by(.data$candidate_subject_id,.data$group,.data$locus) |>
  dplyr::summarise(reference_position=NA_integer_,number_contributing_reads=sum(.data$read_analytical_evidence=="mt"),
    read_observations=paste(sort(paste(.data$filename,.data$read_analytical_evidence,sep=":")),collapse=";"),
    subject_call_status="read_selection",subject_base=NA_character_,review_level="read_selection",.groups="drop")
multi_review <- dplyr::bind_rows(multi_selection_review,multi_position_review) |>
  dplyr::arrange(.data$candidate_subject_id,.data$locus,.data$reference_position)

# Structural invariants.
if(any(summary$n_variant>summary$n_callable))stop("n_variant exceeds n_callable")
if(any(callability$n_reference+callability$n_variant>callability$n_callable))stop("Definitive calls exceed callable denominator")
if(any(variants$alternate_base==variants$reference_base))stop("Variant allele equals reference")
if(any(!paste(variants$candidate_subject_id,variants$locus)%in%paste(eligible$candidate_subject_id,eligible$locus)))stop("Excluded subject in variants")
if(any(calls$call_status%in%c("ambiguous","low_quality")&!is.na(calls$variant_label)))stop("Non-definitive base has variant label")

source(file.path(root, "R", "production_output_routing.R"))
routes <- production_output_routes(root, "variant_calling", args["out"])
out<-routes$work;fig<-file.path(out,"figures");pub<-routes$public
dir.create(fig,recursive=TRUE,showWarnings=FALSE);dir.create(pub,recursive=TRUE,showWarnings=FALSE)
write_private<-function(x,n) production_write_output(routes,x,n)
write_public<-function(x,n) production_write_output(routes,x,n)
write_private(calls,"subject_position_calls.tsv");write_private(variants,"subject_variants.tsv");write_private(multi_review,"multiread_variant_review.tsv")
write_private(read_positions,"read_position_observations.tsv");write_private(read_insertions,"read_insertion_observations.tsv")
write_public(summary,"position_variant_summary.tsv");write_public(callability,"position_callability_summary.tsv")
manifest<-data.frame(reference_accession=cfg$reference$accession,reference_sha256=sha256_actual,reference_md5=checksum,
  analytical_scenario=cfg$analysis$analytical_scenario,mott_cutoff=cfg$analysis$mott_cutoff,
  minimum_phred=cfg$base_calling$minimum_phred,indel_representation=cfg$indels$representation,
  R_version=R.version.string,minimap2_version=system2("minimap2","--version",stdout=TRUE)[1],
  dplyr_version=as.character(utils::packageVersion("dplyr")),
  ggplot2_version=as.character(utils::packageVersion("ggplot2")),analysis_date=format(Sys.Date(),"%Y-%m-%d"),stringsAsFactors=FALSE)
write_public(manifest,"variant_calling_manifest.tsv")

plot_domain<-function(l,p)if(l=="DLOOP")match(p,domain("DLOOP")) else p
callability$plot_position<-mapply(plot_domain,callability$locus,callability$reference_position)
burden<-variants|>dplyr::count(.data$candidate_subject_id,.data$group,.data$locus,name="definitive_variants")|>dplyr::right_join(eligible,by=c("candidate_subject_id","group","locus"))|>dplyr::mutate(definitive_variants=dplyr::coalesce(.data$definitive_variants,0L))
countpos<-variants|>dplyr::count(.data$group,.data$locus,.data$reference_position,name="subjects_with_variant")
countpos$plot_position<-mapply(plot_domain,countpos$locus,countpos$reference_position)
savep<-function(p,n,w=10,h=6){ggplot2::ggsave(file.path(fig,paste0(n,".png")),p,width=w,height=h,dpi=300);ggplot2::ggsave(file.path(fig,paste0(n,".pdf")),p,width=w,height=h)}
savep(ggplot2::ggplot(callability,ggplot2::aes(.data$plot_position,.data$callable_fraction,color=.data$group))+ggplot2::geom_line()+ggplot2::facet_wrap(~locus,scales="free_x")+ggplot2::labs(x="rCRS position (D-loop displayed 16024->16569->1->576)",y="Callable fraction")+ggplot2::theme_bw(),"callability_by_position")
savep(ggplot2::ggplot(countpos,ggplot2::aes(.data$plot_position,.data$subjects_with_variant,color=.data$group))+ggplot2::geom_point()+ggplot2::facet_wrap(~locus,scales="free_x")+ggplot2::labs(x="rCRS position",y="Subjects with definitive variant")+ggplot2::theme_bw(),"variant_count_by_position")
savep(ggplot2::ggplot(burden,ggplot2::aes(.data$group,.data$definitive_variants,fill=.data$group))+ggplot2::geom_boxplot(outlier.shape=NA)+ggplot2::geom_jitter(width=.15,alpha=.6)+ggplot2::facet_wrap(~locus,scales="free_y")+ggplot2::labs(x=NULL,y="Definitive variants per subject")+ggplot2::theme_bw()+ggplot2::theme(legend.position="none"),"subject_variant_burden")
cat(sprintf("Variant calling complete: %d eligible subject-locus units, %d definitive variant observations\n",nrow(eligible),nrow(variants)))
