parse_paf_line <- function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(fields) < 12L) 
        stop("Malformed PAF line with fewer than 12 fields")
    cigar <- get_paf_tag(fields[-seq_len(12L)], "cg", "Z")
    counts <- parse_cigar_counts(cigar)
    block_length <- as.integer(fields[[11L]])
    matches <- as.integer(fields[[10L]])
    insertions <- counts[["insertions"]]
    deletions <- counts[["deletions"]]
    mismatches <- if (any(is.na(c(insertions, deletions)))) 
        NA_integer_
    else max(0L, block_length - matches - insertions - deletions)
    data.frame(query_name = fields[[1L]], filename = paste0(sub("\\|.*$", "", fields[[1L]]), ".ab1"), query_length = as.integer(fields[[2L]]), 
        query_start = as.integer(fields[[3L]]) + 1L, query_end = as.integer(fields[[4L]]), orientation = fields[[5L]], reference_name = sub(" .*", 
            "", fields[[6L]]), reference_length = as.integer(fields[[7L]]), reference_start = as.integer(fields[[8L]]) + 
            1L, reference_end = as.integer(fields[[9L]]), number_matches = matches, alignment_block_length = block_length, 
        mapping_quality = as.integer(fields[[12L]]), cigar = cigar, alignment_score = suppressWarnings(as.numeric(get_paf_tag(fields[-seq_len(12L)], 
            "AS", "i"))), alignment_type = get_paf_tag(fields[-seq_len(12L)], "tp", "A"), aligned_query_bases = counts[["query"]], 
        aligned_reference_bases = counts[["reference"]], number_mismatches = mismatches, number_insertions = insertions, 
        number_deletions = deletions, identity_fraction = if (block_length > 0L) 
            matches/block_length
        else NA_real_, stringsAsFactors = FALSE)
}

paf_lines <- readLines(paf_path, warn = FALSE)

alignments <- if (length(paf_lines)) dplyr::bind_rows(lapply(paf_lines, parse_paf_line)) else data.frame()

primary <- if (nrow(alignments)) alignments[is.na(alignments$alignment_type) | alignments$alignment_type != "S", ] else alignments

secondary <- if (nrow(alignments)) alignments[!is.na(alignments$alignment_type) & alignments$alignment_type == "S", ] else alignments

count_for <- function(table, filename) sum(table$filename == filename)

best_for <- function(filename) {
    candidates <- primary[primary$filename == filename, , drop = FALSE]
    if (!nrow(candidates)) 
        return(NULL)
    score <- ifelse(is.na(candidates$alignment_score), -Inf, candidates$alignment_score)
    candidates[order(-score, -candidates$mapping_quality, -candidates$aligned_query_bases, candidates$reference_start), , 
        drop = FALSE][1L, ]
}

summary_rows <- lapply(seq_len(nrow(reads)), function(i) {
    read <- reads[i, ]
    best <- best_for(read$filename)
    candidates <- primary[primary$filename == read$filename, , drop = FALSE]
    primary_count <- count_for(primary, read$filename)
    secondary_count <- count_for(secondary, read$filename)
    circular_split <- primary_count > 1L && read$locus == "DLOOP" && length(unique(candidates$orientation)) == 1L && any(candidates$reference_start <= 
        576L) && any(candidates$reference_end >= 16024L)
    status <- if (!primary_count) 
        "unmapped"
    else if (circular_split) {
        "circular_split_primary"
    }
    else if (primary_count > 1L) {
        "multiple_primary_problem"
    }
    else if (secondary_count > 0L) 
        "secondary_alignments_present"
    else "mapped_primary"
    if (is.null(best)) {
        return(data.frame(read, alignment_status = status, orientation = NA_character_, reference_name = NA_character_, reference_start = NA_integer_, 
            reference_end = NA_integer_, aligned_query_bases = NA_integer_, aligned_reference_bases = NA_integer_, query_coverage_fraction = NA_real_, 
            mapping_quality = NA_integer_, alignment_score = NA_real_, number_matches = NA_integer_, number_mismatches = NA_integer_, 
            number_insertions = NA_integer_, number_deletions = NA_integer_, identity_fraction = NA_real_, primary_alignment_count = primary_count, 
            secondary_alignment_count = secondary_count))
    }
    if (circular_split) {
        best$aligned_query_bases <- min(read$trimmed_length, sum(candidates$aligned_query_bases, na.rm = TRUE))
        best$aligned_reference_bases <- sum(candidates$aligned_reference_bases, na.rm = TRUE)
        best$number_matches <- sum(candidates$number_matches, na.rm = TRUE)
        best$number_mismatches <- sum(candidates$number_mismatches, na.rm = TRUE)
        best$number_insertions <- sum(candidates$number_insertions, na.rm = TRUE)
        best$number_deletions <- sum(candidates$number_deletions, na.rm = TRUE)
        best$identity_fraction <- best$number_matches/sum(candidates$alignment_block_length, na.rm = TRUE)
    }
    data.frame(read, alignment_status = status, orientation = best$orientation, reference_name = "NC_012920.1", reference_start = best$reference_start, 
        reference_end = best$reference_end, aligned_query_bases = best$aligned_query_bases, aligned_reference_bases = best$aligned_reference_bases, 
        query_coverage_fraction = best$aligned_query_bases/read$trimmed_length, mapping_quality = best$mapping_quality, alignment_score = best$alignment_score, 
        number_matches = best$number_matches, number_mismatches = best$number_mismatches, number_insertions = best$number_insertions, 
        number_deletions = best$number_deletions, identity_fraction = best$identity_fraction, primary_alignment_count = primary_count, 
        secondary_alignment_count = secondary_count)
})

alignment_summary <- dplyr::bind_rows(summary_rows)

parse_paf <- function(path, prefix) {
    lines <- readLines(path, warn = FALSE)
    if (!length(lines)) 
        return(data.frame())
    dplyr::bind_rows(lapply(lines, function(line) {
        f <- strsplit(line, "\t", fixed = TRUE)[[1]]
        tags <- f[-seq_len(12)]
        cg <- get_paf_tag(tags, "cg", "Z")
        cc <- parse_cigar_counts(cg)
        data.frame(filename = paste0(sub("\\|.*$", "", f[1]), ".ab1"), query_name = f[1], query_length = as.integer(f[2]), 
            query_start0 = as.integer(f[3]), query_end0 = as.integer(f[4]), strand = f[5], reference_name = f[6], reference_start = as.integer(f[8]) + 
                1L, reference_end = as.integer(f[9]), matches = as.integer(f[10]), block_length = as.integer(f[11]), mapping_quality = as.integer(f[12]), 
            alignment_score = suppressWarnings(as.numeric(get_paf_tag(tags, "AS", "i"))), alignment_type = get_paf_tag(tags, 
                "tp", "A"), cigar = cg, aligned_query_bases = cc[["query"]], identity_fraction = as.integer(f[10])/as.integer(f[11]), 
            source = prefix)
    }))
}

mt_paf <- parse_paf(mt_paf_path, "mtDNA")

nuc_paf <- parse_paf(nuclear_paf_path, "nuclear")

is_primary <- function(x) is.na(x$alignment_type) | x$alignment_type != "S"

mt_primary <- mt_paf[is_primary(mt_paf), , drop = FALSE]

nuc_primary <- nuc_paf[is_primary(nuc_paf), , drop = FALSE]

nuc_secondary <- nuc_paf[!is.na(nuc_paf$alignment_type) & nuc_paf$alignment_type == "S", , drop = FALSE]

best_row <- function(x) {
    if (!nrow(x)) 
        return(NULL)
    score <- ifelse(is.na(x$alignment_score), -Inf, x$alignment_score)
    x[order(-score, -x$matches, -x$aligned_query_bases, -x$mapping_quality), , drop = FALSE][1, ]
}

rows <- lapply(seq_len(nrow(metrics)), function(i) {
    m <- metrics[i, ]
    mt <- mt_summary[mt_summary$filename == m$filename, ]
    nx <- nuc_primary[nuc_primary$filename == m$filename, , drop = FALSE]
    nb <- best_row(nx)
    nuc_count <- nrow(nx)
    sec_count <- sum(nuc_secondary$filename == m$filename)
    nuc_mapped <- !is.null(nb)
    mt_mapped <- nrow(mt) > 0 && mt$alignment_status != "unmapped"
    complex <- (nrow(mt) > 0 && mt$alignment_status == "multiple_primary_problem") || nuc_count > 1L || (nuc_count > 1L && 
        length(unique(nx$strand)) > 1L)
    out <- data.frame(filename = m$filename, candidate_subject_id = m$candidate_subject_id, group = m$group, locus = m$locus, 
        trimmed_length = m$trimmed_length, mtdna_mapped = mt_mapped, mtdna_reference_start = if (nrow(mt)) 
            mt$reference_start
        else NA, mtdna_reference_end = if (nrow(mt)) 
            mt$reference_end
        else NA, mtdna_aligned_query_bases = if (nrow(mt)) 
            mt$aligned_query_bases
        else NA, mtdna_query_coverage = if (nrow(mt)) 
            mt$query_coverage_fraction
        else NA, mtdna_identity = if (nrow(mt)) 
            mt$identity_fraction
        else NA, mtdna_mapq = if (nrow(mt)) 
            mt$mapping_quality
        else NA, mtdna_alignment_score = if (nrow(mt)) 
            mt$alignment_score
        else NA, nuclear_mapped = nuc_mapped, nuclear_reference_name = if (nuc_mapped) 
            nb$reference_name
        else NA, nuclear_reference_start = if (nuc_mapped) 
            nb$reference_start
        else NA, nuclear_reference_end = if (nuc_mapped) 
            nb$reference_end
        else NA, nuclear_strand = if (nuc_mapped) 
            nb$strand
        else NA, nuclear_aligned_query_bases = if (nuc_mapped) 
            nb$aligned_query_bases
        else NA, nuclear_query_coverage = if (nuc_mapped) 
            nb$aligned_query_bases/m$trimmed_length
        else NA, nuclear_identity = if (nuc_mapped) 
            nb$identity_fraction
        else NA, nuclear_mapq = if (nuc_mapped) 
            nb$mapping_quality
        else NA, nuclear_alignment_score = if (nuc_mapped) 
            nb$alignment_score
        else NA, nuclear_primary_alignment_count = nuc_count, nuclear_secondary_alignment_count = sec_count, complex_alignment = complex)
    out$delta_identity <- safe_delta(out$mtdna_identity, out$nuclear_identity)
    out$delta_query_coverage <- safe_delta(out$mtdna_query_coverage, out$nuclear_query_coverage)
    out$delta_aligned_query_bases <- safe_delta(out$mtdna_aligned_query_bases, out$nuclear_aligned_query_bases)
    out$delta_alignment_score <- safe_delta(out$mtdna_alignment_score, out$nuclear_alignment_score)
    out$identity_class <- classify_identity(as.list(out), numt_default_parameters())
    out
})

summary <- dplyr::bind_rows(rows)
