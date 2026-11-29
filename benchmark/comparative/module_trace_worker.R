#!/usr/bin/env Rscript
# Single external trace; routing wrapper around unchanged locked functions.
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("One validated job TSV is required")
job <- read.delim(args[[1]], stringsAsFactors=FALSE, check.names=FALSE)
if (nrow(job) != 1L) stop("Exactly one external trace per worker")
root <- normalizePath(job$root, mustWork=TRUE)
out <- normalizePath(job$output_dir, mustWork=TRUE)
allowed <- paste0(normalizePath(file.path(root,"benchmark/comparative/runtime")),"/")
if (!startsWith(paste0(out,"/"), allowed)) stop("Output outside comparative runtime")
if (file.exists(file.path(out,"worker_status.tsv"))) stop("No overwrite")
sha <- function(path) sub("[[:space:]].*$","",system2("sha256sum",shQuote(path),stdout=TRUE)[[1]])
frozen_path <- file.path(root,"benchmark/config/heteroplasmy_screen_frozen_v3.yml")
stopifnot(sha(frozen_path)=="84050f7d8e1405d4043986b95ee0abc0ee5f2bf1469140c1e896b6c8603efee5",
          sha(job$input_path)==job$input_sha256, sha(job$reference)==job$reference_sha256)
if (!startsWith(normalizePath(job$input_path),paste0(root,"/benchmark/external/")))
  stop("Only external benchmark input is permitted")
wr <- function(x,name) write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
load_source <- function(name) source(file.path(root,"R",name),local=.GlobalEnv)
load_source("abif_trace.R")
if (job$dataset=="PHFinder") {
  load_source("heteroplasmy_screen.R")
  trace_flank_quality_metrics <- flank_quality_metrics
  load_source("variant_validation.R")
} else if (job$dataset=="Castillo") {
  load_source("variant_validation.R")
  load_source("heteroplasmy_screen.R")
} else stop("Unsupported external dataset")
for (s in c("alignment.R","post_alignment_qc.R","phfinder_calibration.R",
            "phfinder_calibration_v2.R","heteroplasmy_final_freeze.R",
            "phfinder_locked_evaluation.R","frozen_v3_portable_detection.R",
            "castillo_frozen_v3_execution.R")) load_source(s)
frozen <- read_yaml_portable(frozen_path)
reference <- toupper(paste(readLines(job$reference)[-1],collapse=""))
input_accepted <- FALSE
analysed <- FALSE
phase <- "INPUT_REJECTED"
failure <- "NA"
strand <- "NA"
events <- data.frame()
projection <- data.frame()
tryCatch({
  trace_data <- extract_abif_trace(job$input_path)
  input_accepted <- TRUE
  phase <- "EXECUTION_FAILED"
  if (job$dataset=="Castillo") {
    stopifnot(trimws(system2("minimap2","--version",stdout=TRUE))=="2.31-r1302")
    writeLines(castillo_b4c_fasta_lines(job$query_id,paste(trace_data$called_bases,collapse="")),
               file.path(out,"called_bases.fasta"),useBytes=TRUE)
    mm <- c("-x","sr","-c","--cs=short","--secondary=yes","-N","20",
            job$reference,file.path(out,"called_bases.fasta"))
    writeLines(paste(c("minimap2",mm),collapse="\t"),file.path(out,"alignment.command.tsv"))
    rc <- system2("/usr/bin/time",c("-f",shQuote("%e\t%M"),"-o",shQuote(file.path(out,"alignment.time.tsv")),
                                    "minimap2",vapply(mm,shQuote,character(1))),
                  stdout=file.path(out,"alignment.paf"),stderr=file.path(out,"alignment.stderr.log"))
    wr(data.frame(exit_code=rc),"alignment.exit.tsv")
    if (rc != 0L) stop("Native alignment process failed")
    paf <- castillo_b4c_parse_paf(readLines(file.path(out,"alignment.paf"),warn=FALSE))
    selected <- castillo_b4c_select_alignment(paf,job$query_id)
    if (selected$status != "ALIGNED") {
      phase <- "NOT_EVALUABLE"; stop(paste0("Native alignment: ",selected$status))
    }
    projection <- castillo_b4c_projection_from_paf(selected$row)
    strand <- selected$row$orientation[[1]]
    events <- castillo_b4c_extract_events(trace_data,projection,reference,frozen,
      data.frame(filename=job$filename,condition_id=job$key,condition_family=job$condition_family,
                 replicate=as.integer(job$replicate)))
    events <- castillo_b4c_apply_frozen(events,frozen)
  } else {
    # Evaluate ONLY two audited expressions from the historical runner. Never
    # source that runner: its top-level reporting writes historical results.
    original <- parse(file.path(root,"benchmark/scripts/evaluate_locked_phfinder_test.R"))
    is_assign <- function(x,name) is.call(x) && identical(x[[1]],as.name("<-")) && identical(x[[2]],as.name(name))
    fn <- Filter(function(x)is_assign(x,"sam_projection"),as.list(original))
    stopifnot(length(fn)==1L, identical(fn[[1]][[3]][[1]],as.name("function")))
    base <- file.path(root,"benchmark/external/phfinder")
    eval(fn[[1]],envir=.GlobalEnv)
    sample <- job$key; filename <- job$filename
    projection <- sam_projection(sample,filename,length(trace_data$called_bases))
    if (!nrow(projection)) {phase <- "NOT_EVALUABLE"; stop("Native projection unavailable")}
    projection <- projection[projection$called_base_index>=1L & projection$called_base_index<=length(trace_data$called_bases),,drop=FALSE]
    projection <- projection[projection$reference_position>=15540L & projection$reference_position<=15815L,,drop=FALSE]
    if (!nrow(projection)) {phase <- "NOT_EVALUABLE"; stop("No projected analysis region")}
    sam_path <- file.path(base,"raw/supplementary/sam",sample,sub("[.]ab1$",".sam",filename))
    sam_lines <- readLines(sam_path,warn=FALSE)
    sam_fields <- strsplit(sam_lines[nzchar(sam_lines)&!startsWith(sam_lines,"@")][[1]],"\t",fixed=TRUE)[[1]]
    strand <- if(bitwAnd(as.integer(sam_fields[[2]]),16L)>0L) "-" else "+"
    file.copy(sam_path,file.path(out,"source_alignment.sam"),overwrite=FALSE)
    map <- read.delim(file.path(base,"metadata/sample_read_map.tsv"),stringsAsFactors=FALSE)
    selected_map <- map[map$sample_id==sample & map$ab1_filename==filename,,drop=FALSE]
    stopifnot(nrow(selected_map)==1L,selected_map$alignment_inferred_strand==strand)
    i <- 1L
    lo <- min(projection$called_base_index); hi <- max(projection$called_base_index)
    projection$distance_from_analysis_edge <- pmin(projection$called_base_index-lo,hi-projection$called_base_index)
    read_mean <- mean(trace_data$qualities[projection$called_base_index],na.rm=TRUE)
    loops <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name("for"))&&identical(x[[2]],as.name("i")),as.list(original))
    expressions <- unlist(lapply(loops,function(x)as.list(x[[4]])[-1]),recursive=FALSE)
    metrics <- Filter(function(x)is_assign(x,"z"),expressions)
    stopifnot(length(metrics)==1L)
    eval(metrics[[1]],envir=.GlobalEnv)
    events <- do.call(rbind,z)
    spec <- frozen_v3_detection_spec(frozen)
    native <- v2_detection(events,spec$config,spec$grid)
    scoped <- frozen_v3_detection_scoped(events,frozen,events$reference_position>=15540L & events$reference_position<=15815L)
    stopifnot(identical(native,scoped))
    events$callable <- native$callable
    events$candidate <- native$candidate
    events$high_confidence <- native$high
  }
  if (!nrow(events) || anyDuplicated(events$reference_position)) stop("Invalid native event/projection schema")
  wr(projection,"projection.tsv")
  wr(events,"events.tsv")
  analysed <- TRUE
  phase <- "ANALYSED"
},error=function(e) { failure <<- conditionMessage(e) })
wr(data.frame(input_accepted=input_accepted,trace_analysed=analysed,native_status=phase,
              failure_reason=failure,strand=strand),"worker_status.tsv")
writeLines(c(R.version.string,paste("sangerseqR",packageVersion("sangerseqR")),
             paste("Biostrings",packageVersion("Biostrings"))),file.path(out,"environment.txt"))
if (phase %in% c("INPUT_REJECTED","EXECUTION_FAILED")) quit(status=2L)
