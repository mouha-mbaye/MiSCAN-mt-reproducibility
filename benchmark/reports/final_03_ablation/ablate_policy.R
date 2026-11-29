# Isolate the two production routes without invoking either production CLI.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, getRversion()=='4.5.1', packageVersion('dplyr')=='1.1.4')
input <- args[1]; output <- args[2]
source('R/alignment.R')
source('R/analytical_eligibility.R')
source('R/variant_calling.R')
cfg <- parse_variant_config('config/variant_calling.yml')
ecfg <- read_simple_yaml('config/analytical_eligibility.yml')
stopifnot(cfg$analysis$analytical_scenario=='primary', cfg$analysis$mott_cutoff==0.02,
          cfg$base_calling$minimum_phred==20)
scenario <- ecfg$scenarios[[cfg$analysis$analytical_scenario]]
read <- function(p) read.delim(p, check.names=FALSE, quote='', na.strings=c('NA',''))
write <- function(d,p) write.table(d,file.path(output,p),sep='\t',quote=FALSE,row.names=FALSE,na='NA')

assignment <- function(code,name,index=1L) {
  hits <- Filter(function(x) is.call(x) && identical(x[[1L]],as.name('<-')) &&
                   identical(x[[2L]],as.name(name)),code)
  stopifnot(length(hits)>=index)
  hits[[index]]
}
install <- function(code,names,env) for(n in names) eval(assignment(code,n),env)
subject_code <- as.list(parse('bin/define_analytical_set.R',keep.source=FALSE))
caller_code <- as.list(parse('bin/call_variants.R',keep.source=FALSE))
subject <- new.env(); install(subject_code,c('parse_paf','best','read_table_from_pafs'),subject)
parse_subject <- subject$parse_paf
caller <- new.env(); install(caller_code,c('parse_paf','bestrow'),caller)

ref_path <- 'assets/reference/NC_012920.1.fasta'
stopifnot(strsplit(system2('sha256sum',ref_path,stdout=TRUE),' ',fixed=TRUE)[[1]][1]==cfg$reference$sha256)
ref <- paste0(readLines(ref_path)[-1],collapse='')
stopifnot(nchar(ref)==cfg$reference$genome_length)

# Feed a typed zero-row view into the nuclear branch only after validating both archives.
# The native expressions then evaluate their own mt-only complexity (each route has distinct bounds).
execute <- function(cohort) {
  src <- file.path(input,cohort)
  metrics <- read(file.path(src,'metrics.tsv'))
  stopifnot(!anyDuplicated(metrics$filename), setequal(unique(metrics$locus),names(scenario$loci)))
  mt_path <- file.path(src,'mt.paf'); nuc_path <- file.path(src,'nuclear.paf')
  stopifnot(file.size(mt_path)>0, file.size(nuc_path)>0)
  mt_subject <- parse_subject(mt_path); nuc_subject <- parse_subject(nuc_path)
  mt_caller <- caller$parse_paf(mt_path); nuc_caller <- caller$parse_paf(nuc_path)
  caller$metrics <- metrics; caller$cfg <- cfg; caller$ecfg <- ecfg
  outputs <- lapply(c('off','on'),function(arm) {
    subject$parse_paf <- function(path) {
      if (identical(path,mt_path)) return(mt_subject)
      stopifnot(identical(path,nuc_path))
      if (arm=='off') nuc_subject[FALSE, , drop=FALSE] else nuc_subject
    }
    subject_input <- subject$read_table_from_pafs(mt_path,nuc_path,metrics)
    cases <- split(subject_input,paste(subject_input$candidate_subject_id,subject_input$locus,sep='\t'))
    eligibility <- dplyr::bind_rows(lapply(cases,function(x) {
      d <- evaluate_subject_eligibility(x,scenario,ecfg$nuclear_competition,ecfg$multiple_reads)
      data.frame(candidate_subject_id=x$candidate_subject_id[1],group=x$group[1],locus=x$locus[1],
                 cutoff=cfg$analysis$mott_cutoff,scenario=cfg$analysis$analytical_scenario,
                 number_reads=nrow(x),analytical_status=d$analytical_status,analytical_reason=d$analytical_reason)
    }))
    caller$mt <- mt_caller
    caller$nuc <- if (arm=='off') nuc_caller[FALSE, , drop=FALSE] else nuc_caller
    eval(assignment(caller_code,'mt',2L),caller)
    eval(assignment(caller_code,'nuc',2L),caller)
    stopifnot(!anyNA(caller$mt$cigar))
    caller$eligible_all <- eligibility
    install(caller_code,c('read_evidence','eligible','contributing','missing_contributors'),caller)
    read_results <- caller$read_evidence
    read_results$subject_input_complex <- subject_input$complex_alignment[match(read_results$filename,subject_input$filename)]
    if (arm=='off') {
      stopifnot(!any(read_results$nuclear_mapped),!any(subject_input$nuclear_mapped),
                all(is.na(read_results$delta_identity)),all(is.na(subject_input$delta_identity)))
    }
    read_results$contributing <- read_results$filename %in% caller$contributing$filename
    stopifnot(!anyDuplicated(read_results$filename),nrow(read_results)==nrow(metrics))
    units <- eligibility
    key <- function(d) paste(d$candidate_subject_id,d$group,d$locus,sep='\t')
    tab <- table(key(caller$contributing))
    units$contributing_reads <- as.integer(tab[match(key(units),names(tab))])
    units$contributing_reads[is.na(units$contributing_reads)] <- 0L
    units$orphan <- key(units) %in% key(caller$eligible[caller$missing_contributors,,drop=FALSE])
    stopifnot(identical(units$orphan,units$analytical_status=='eligible_mtDNA' & units$contributing_reads==0L))
    guard <- if (!nrow(caller$eligible)) 'empty_selection' else if (any(caller$missing_contributors)) 'eligible_without_mt_contributor' else 'pass'
    write(data.frame(cohort=cohort,arm=arm,guard=guard,eligible=nrow(caller$eligible),
                     orphan=sum(units$orphan),contributors=nrow(caller$contributing)),paste0(cohort,'_',arm,'_guard.tsv'))
    write(units,paste0(cohort,'_',arm,'_units.tsv'))
    write(read_results,paste0(cohort,'_',arm,'_reads.tsv'))
    list(eligible=caller$eligible,contributing=caller$contributing,guard=guard)
  })
  names(outputs) <- c('off','on')
  if (cohort!='AB') return(invisible(NULL))

  # Deterministic sample of the archived projections, selected in Python by scenario before any outcomes.
  sample <- read(file.path(input,'replay.tsv'))$read_id
  tr <- read(file.path(src,'trimmed.tsv'))
  aa <- caller$mt[caller$mt$read_id %in% sample,,drop=FALSE]
  replay <- dplyr::bind_rows(lapply(seq_len(nrow(aa)),function(i) {
    a <- aa[i,]; t <- tr[match(a$read_id,tr$read_id),]
    alignment_to_observations(as.list(a),t$sequence,split_integer_csv(t$qualities),ref,
                              cfg$base_calling$minimum_phred,cfg$reference$genome_length)$position
  })) |>
    dplyr::group_by(.data$read_id,.data$reference_position) |>
    dplyr::slice_max(dplyr::if_else(.data$call_status %in% c('reference','variant','deletion'),2L,1L),n=1,with_ties=FALSE) |>
    dplyr::ungroup()
  write(as.data.frame(replay),'AB_replay.tsv')

  # Restrict to fixed positions only. No calls are generated in a stopped arm.
  p <- read(file.path(input,'positions_at_locked_sites.tsv'))
  sites <- read(file.path(input,'sites.tsv'))
  install(caller_code,c('domain','callable_status'),caller)
  caller$targets <- read('assets/regions/mtDNA_targets.tsv')
  stopifnot(all(vapply(seq_len(nrow(sites)),function(i) {
    s <- sites[i,]; s$reference_position %in% caller$domain(s$locus) &&
      substring(ref,s$reference_position,s$reference_position)==s$REF
  },logical(1))))
  for (arm in names(outputs)) {
    result <- outputs[[arm]]
    if (result$guard!='pass') next
    contributing_positions <- p[p$read_id %in% sub('\\.ab1$','',result$contributing$filename),]
    keep <- contributing_positions[c('candidate_subject_id','locus','reference_position')]
    context <- split(contributing_positions,do.call(paste,c(keep,sep='\t')))
    obs <- dplyr::bind_rows(lapply(context,function(x) {
      z <- reconcile_position(x); z$candidate_subject_id <- x$candidate_subject_id[1L]; z$locus <- x$locus[1L]; z
    }))
    grid <- dplyr::inner_join(result$eligible,unique(sites[c('locus','reference_position')]),by='locus',relationship='many-to-many')
    joined <- dplyr::left_join(grid,obs,by=c('candidate_subject_id','locus','reference_position'))
    joined$call_status[is.na(joined$call_status)] <- 'not_callable'
    joined$reference_base <- substring(ref,joined$reference_position,joined$reference_position)
    joined$callable <- joined$call_status %in% caller$callable_status
    write(joined,paste0('AB_',arm,'_site_calls.tsv'))
  }
}
execute('AB')
execute('C')
