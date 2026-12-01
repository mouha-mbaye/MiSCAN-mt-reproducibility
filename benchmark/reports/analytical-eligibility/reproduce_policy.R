# Evaluate the production policy in isolation using only the synthetic benchmark.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, getRversion() == '4.5.1', packageVersion('dplyr') == '1.1.4')
native <- args[1]
source('R/alignment.R')
source('R/analytical_eligibility.R')

extract_assignments <- function(path, names, envir) {
  code <- as.list(parse(path, keep.source=FALSE))
  for (name in names) {
    hits <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name('<-')) &&
                     identical(x[[2L]], as.name(name)), code)
    stopifnot(length(hits) == 1L)
    eval(hits[[1L]], envir)
  }
}

read_tsv <- function(path) read.delim(path, check.names=FALSE, quote='', na.strings=c('NA',''))
write_tsv <- function(data, path) write.table(data, path, sep='\t', quote=FALSE, row.names=FALSE, na='NA')
cfg <- read_simple_yaml('config/analytical_eligibility.yml')
v <- read_simple_yaml('config/variant_calling.yml')
scenario <- v$analysis$analytical_scenario
stopifnot(identical(scenario,'primary'), v$analysis$mott_cutoff == 0.02)
sp <- cfg$scenarios[[scenario]]

# This is the cutoff-specific analytical set consumed by call_variants.R.
cutoff <- new.env()
extract_assignments('bin/define_analytical_set.R', c('parse_paf','best','read_table_from_pafs'), cutoff)
metrics <- read_tsv(file.path(native, 'trim/native/metrics.tsv'))
stopifnot(nrow(metrics) == 51L, !anyDuplicated(metrics$filename),
          !anyDuplicated(metrics[c('candidate_subject_id','locus')]))
mt_paf <- file.path(native, 'mt/native/mt.paf')
nuc_paf <- file.path(native, 'nuclear/native/nuclear.paf')
primary <- cutoff$read_table_from_pafs(mt_paf, nuc_paf, metrics)

# Verify the other production input route, which joins the post-alignment locus flag.
qc <- new.env()
extract_assignments('bin/summarize_alignment.R', c('parse_paf_line','target_segments','covered_target'), qc)
aln <- dplyr::bind_rows(lapply(readLines(mt_paf), qc$parse_paf_line))
qc$primary <- aln[is.na(aln$alignment_type) | aln$alignment_type != 'S', , drop=FALSE]
qc$targets <- read_tsv('assets/regions/mtDNA_targets.tsv')
generic <- read_tsv(file.path(native, 'classify/native/identity.tsv'))
stopifnot(setequal(generic$filename, primary$filename), !anyDuplicated(generic$filename))
mt_summary <- read_tsv(file.path(native, 'classify/native/alignment.tsv'))
stopifnot(setequal(mt_summary$filename, generic$filename), !anyDuplicated(mt_summary$filename))
generic$target_bases_covered <- vapply(seq_len(nrow(generic)), function(i) {
  qc$covered_target(generic$filename[i], generic$locus[i])[['covered']]
}, numeric(1))
flag_unexpected_locus <- mt_summary$alignment_status[match(generic$filename,mt_summary$filename)] != 'unmapped' &
  generic$target_bases_covered == 0
generic$expected_locus_overlap <- is.na(flag_unexpected_locus) | !flag_unexpected_locus
primary$target_bases_covered <- generic$target_bases_covered[match(primary$filename,generic$filename)]

reference <- read_tsv(args[2])
reference$expected_locus_overlap <- vapply(seq_len(nrow(reference)), function(i) {
  r <- reference[i, ]
  if (is.na(r$mtdna_mapped) || !r$mtdna_mapped) return(NA)
  t <- qc$targets[qc$targets$locus == r$locus,]
  stopifnot(nrow(t) == 1L, r$mt_tend > r$mt_t0, r$mt_tend-r$mt_t0 <= v$reference$genome_length)
  n <- v$reference$genome_length
  circular_overlap_length(r$mt_t0 %% n + 1L, (r$mt_tend - 1L) %% n + 1L,
                          t$start, t$end, n) > 0
}, logical(1))
# Both production routes give the same decision on the reference reconstructions.
evaluate <- function(table) dplyr::bind_rows(lapply(seq_len(nrow(table)), function(i) {
  x <- table[i, , drop=FALSE]
  ev <- evaluate_subject_eligibility(x, sp, cfg$nuclear_competition, cfg$multiple_reads)
  data.frame(x, ev[c('analytical_status','analytical_reason','evidence_pattern',
                     'number_reads_informative','number_mt_supported','number_nuclear_supported',
                     'has_nuclear_only_read','has_nuclear_preferred_read')], check.names=FALSE)
}))
reference_eval <- evaluate(reference)
reference$expected_locus_overlap <- reference$mtdna_mapped
reference_cutoff <- evaluate(reference)
stopifnot(identical(reference_cutoff$analytical_status,reference_eval$analytical_status),
          identical(reference_cutoff$analytical_reason,reference_eval$analytical_reason))
write_tsv(evaluate(primary), file.path(args[3], 'native_cutoff.tsv'))
write_tsv(evaluate(generic), file.path(args[3], 'native_summary.tsv'))
write_tsv(reference_eval, file.path(args[3], 'reference.tsv'))
parameters <- list(scenario=scenario, cutoff=v$analysis$mott_cutoff,
                   historical_declared_cutoff=cfg$trimming$primary_cutoff,
                   exclude_complex=sp$exclude_complex_alignment,
                   exclude_conflicts=cfg$multiple_reads$exclude_conflicting_mt_and_nuclear,
                   loci=sp$loci, nuclear=cfg$nuclear_competition)
p <- unlist(parameters)
write_tsv(data.frame(parameter=names(p), value=unname(p)), file.path(args[3], 'parameters.tsv'))
