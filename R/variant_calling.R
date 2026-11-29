parse_variant_config <- function(path) {
  if (!exists("read_simple_yaml", mode = "function")) stop("read_simple_yaml() must be loaded")
  cfg <- read_simple_yaml(path)
  required <- list(
    cfg$reference$accession, cfg$reference$genome_length, cfg$reference$sha256,
    cfg$analysis$analytical_scenario, cfg$analysis$mott_cutoff,
    cfg$base_calling$minimum_phred, cfg$base_calling$unambiguous_bases
  )
  if (any(vapply(required, is.null, logical(1)))) stop("Incomplete variant-calling configuration")
  if (cfg$base_calling$minimum_phred < 0) stop("minimum_phred must be non-negative")
  cfg
}

split_integer_csv <- function(x) {
  if (is.na(x) || !nzchar(x)) return(integer())
  as.integer(strsplit(as.character(x), ",", fixed = TRUE)[[1]])
}

complement_base <- function(x) {
  map <- c(A="T", C="G", G="C", T="A", R="Y", Y="R", S="S", W="W",
           K="M", M="K", B="V", D="H", H="D", V="B", N="N", "-"="-")
  y <- unname(map[toupper(x)])
  y[is.na(y)] <- "N"
  y
}

parse_cigar_ops <- function(cigar) {
  tokens <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar))[[1]]
  if (!length(tokens) || paste0(tokens, collapse = "") != cigar) stop("Invalid CIGAR: ", cigar)
  data.frame(length=as.integer(sub("[A-Z=]$", "", tokens)),
             op=sub("^[0-9]+", "", tokens), stringsAsFactors=FALSE)
}

variant_label_substitution <- function(pos, ref, alt) sprintf("m.%d%s>%s", pos, ref, alt)

variant_label_deletion <- function(start, end) {
  if (start == end) sprintf("m.%ddel", start) else sprintf("m.%d_%ddel", start, end)
}

variant_label_insertion <- function(anchor, ref, inserted) {
  # Explicit project convention, intentionally not claimed as HGVS normalized.
  sprintf("m.%d%s>%s%s", anchor, ref, ref, inserted)
}

empty_position_observations <- function() data.frame(
  read_id=character(), reference_position=integer(), reference_base=character(),
  observed_base=character(), call_status=character(), base_quality=numeric(),
  strand=character(), variant_type=character(), variant_label=character(),
  stringsAsFactors=FALSE
)

empty_insertion_observations <- function() data.frame(
  read_id=character(), reference_position=integer(), reference_base=character(),
  alternate_base=character(), inserted_sequence=character(), call_status=character(),
  base_quality=numeric(), strand=character(), variant_type=character(),
  variant_label=character(), stringsAsFactors=FALSE
)

alignment_to_observations <- function(aln, sequence, qualities, reference,
                                      minimum_phred=20L, genome_length=nchar(reference)) {
  sequence <- toupper(sequence)
  reference <- toupper(reference)
  if (nchar(sequence) != length(qualities)) stop("Sequence/quality length mismatch for ", aln$read_id)
  if (aln$rstart < 0L || aln$rend > genome_length || aln$rstart >= aln$rend) stop("Invalid reference interval")
  if (!aln$strand %in% c("+", "-")) stop("Invalid strand")
  ops <- parse_cigar_ops(aln$cigar)
  q_cursor <- if (aln$strand == "+") aln$qstart + 1L else aln$qend
  q_step <- if (aln$strand == "+") 1L else -1L
  r_cursor <- aln$rstart + 1L
  positions <- list(); insertions <- list(); pi <- 0L; ii <- 0L
  get_query <- function(indices) {
    if (any(indices < 1L | indices > nchar(sequence))) stop("CIGAR query coordinate outside sequence")
    b <- substring(sequence, indices, indices)
    if (aln$strand == "-") b <- complement_base(b)
    list(base=b, quality=qualities[indices])
  }
  for (k in seq_len(nrow(ops))) {
    n <- ops$length[k]; op <- ops$op[k]
    if (op %in% c("M", "=", "X")) {
      qi <- q_cursor + q_step * (0:(n-1L)); z <- get_query(qi)
      rp <- r_cursor:(r_cursor+n-1L)
      rb <- substring(reference, rp, rp)
      unambiguous <- z$base %in% c("A","C","G","T")
      status <- ifelse(!unambiguous, "ambiguous",
                       ifelse(is.na(z$quality) | z$quality < minimum_phred, "low_quality",
                              ifelse(z$base == rb, "reference", "variant")))
      label <- ifelse(status == "variant", variant_label_substitution(rp, rb, z$base), NA_character_)
      pi <- pi + 1L
      positions[[pi]] <- data.frame(read_id=aln$read_id, reference_position=rp,
        reference_base=rb, observed_base=z$base, call_status=status,
        base_quality=z$quality, strand=aln$strand,
        variant_type=ifelse(status == "variant", "substitution", "none"),
        variant_label=label, stringsAsFactors=FALSE)
      q_cursor <- q_cursor + q_step*n; r_cursor <- r_cursor+n
    } else if (op == "I") {
      qi <- q_cursor + q_step * (0:(n-1L)); z <- get_query(qi)
      inserted <- paste0(z$base, collapse="")
      anchor <- r_cursor - 1L; if (anchor == 0L) anchor <- genome_length
      refbase <- substring(reference, anchor, anchor)
      good <- all(z$base %in% c("A","C","G","T")) && all(!is.na(z$quality) & z$quality >= minimum_phred)
      st <- if (!all(z$base %in% c("A","C","G","T"))) "ambiguous" else if (!good) "low_quality" else "variant"
      ii <- ii + 1L
      insertions[[ii]] <- data.frame(read_id=aln$read_id, reference_position=anchor,
        reference_base=refbase, alternate_base=paste0(refbase, inserted),
        inserted_sequence=inserted, call_status=st,
        base_quality=if(length(z$quality)) min(z$quality, na.rm=TRUE) else NA_real_,
        strand=aln$strand, variant_type="insertion",
        variant_label=if(good) variant_label_insertion(anchor, refbase, inserted) else NA_character_,
        stringsAsFactors=FALSE)
      q_cursor <- q_cursor + q_step*n
    } else if (op %in% c("D", "N")) {
      rp <- r_cursor:(r_cursor+n-1L); rb <- substring(reference, rp, rp)
      label <- if (op == "D") variant_label_deletion(r_cursor, r_cursor+n-1L) else NA_character_
      pi <- pi + 1L
      positions[[pi]] <- data.frame(read_id=aln$read_id, reference_position=rp,
        reference_base=rb, observed_base=if(op=="D") "-" else NA_character_,
        call_status=if(op=="D") "deletion" else "not_callable", base_quality=NA_real_,
        strand=aln$strand, variant_type=if(op=="D") "deletion" else "none",
        variant_label=label, stringsAsFactors=FALSE)
      r_cursor <- r_cursor+n
    } else if (op == "S") {
      q_cursor <- q_cursor + q_step*n
    } else if (!op %in% c("H", "P")) stop("Unsupported CIGAR operation: ", op)
  }
  if (r_cursor - 1L != aln$rend) stop("CIGAR/reference span mismatch for ", aln$read_id)
  list(position=if(length(positions)) do.call(rbind, positions) else empty_position_observations(),
       insertion=if(length(insertions)) do.call(rbind, insertions) else empty_insertion_observations())
}

reconcile_position <- function(x) {
  if (!nrow(x)) stop("Cannot reconcile empty observations")
  x <- x[!duplicated(x$read_id), , drop=FALSE]
  definitive <- x$call_status %in% c("reference", "variant", "deletion")
  alleles <- unique(x$observed_base[definitive])
  if (length(alleles) > 1L) {
    status <- "discordant"; base <- NA_character_; vtype <- "none"; label <- NA_character_
  } else if (length(alleles) == 1L) {
    z <- x[definitive & x$observed_base == alleles, , drop=FALSE]
    status <- z$call_status[1]; base <- alleles; vtype <- z$variant_type[1]; label <- z$variant_label[1]
  } else if (any(x$call_status == "ambiguous")) {
    status <- "ambiguous"; base <- paste(sort(unique(x$observed_base[x$call_status=="ambiguous"])),collapse="/"); vtype <- "none"; label <- NA_character_
  } else if (any(x$call_status == "low_quality")) {
    status <- "low_quality"; base <- paste(sort(unique(x$observed_base[x$call_status=="low_quality"])),collapse="/"); vtype <- "none"; label <- NA_character_
  } else {
    status <- "not_callable"; base <- NA_character_; vtype <- "none"; label <- NA_character_
  }
  q <- x$base_quality[definitive & (!is.na(base) & x$observed_base == base)]
  data.frame(reference_position=x$reference_position[1], reference_base=x$reference_base[1],
    subject_base=base, call_status=status, base_quality=if(any(is.finite(q))) max(q[is.finite(q)]) else NA_real_,
    read_support=paste(sort(unique(x$read_id[definitive & (!is.na(base) & x$observed_base==base)])),collapse=";"),
    number_reads_supporting=sum(definitive & (!is.na(base) & x$observed_base==base)),
    number_reads_callable=sum(definitive), strand=paste(sort(unique(x$strand)),collapse=";"),
    variant_type=vtype, variant_label=label, stringsAsFactors=FALSE)
}

summarize_variant_denominator <- function(calls, alternate_base) {
  callable <- calls$call_status %in% c("reference", "variant", "deletion")
  data.frame(n_callable=sum(callable),
             n_variant=sum(callable & calls$subject_base == alternate_base),
             variant_frequency=if(sum(callable)) sum(callable & calls$subject_base == alternate_base)/sum(callable) else NA_real_)
}

validate_reference_bases <- function(x, reference) {
  expected <- substring(reference, x$reference_position, x$reference_position)
  if (any(is.na(x$reference_position) | x$reference_position < 1L | x$reference_position > nchar(reference))) stop("Reference coordinate outside valid range")
  if (any(x$reference_base != expected)) stop("Reference-base validation failed")
  invisible(TRUE)
}
