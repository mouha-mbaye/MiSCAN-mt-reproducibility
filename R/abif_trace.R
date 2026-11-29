# Shared ABIF tag and trace extraction helpers. These functions perform no
# biological classification and keep instrument/basecaller tag fallbacks explicit.
canonical_abif_tag <- function(x) toupper(gsub("[^[:alnum:]]", "", x))

get_abif_tag <- function(data_fields, candidates) {
  if (!length(data_fields) || is.null(names(data_fields))) return(NULL)
  field_names <- canonical_abif_tag(names(data_fields))
  for (candidate in canonical_abif_tag(candidates)) {
    hit <- which(field_names == candidate)
    if (length(hit)) return(data_fields[[hit[[1L]]]])
  }
  NULL
}

numeric_abif_tag <- function(data_fields, candidates) {
  x <- get_abif_tag(data_fields, candidates)
  if (is.null(x)) return(numeric())
  suppressWarnings(as.numeric(unlist(x, use.names=FALSE)))
}

character_abif_tag <- function(data_fields, candidates) {
  x <- get_abif_tag(data_fields, candidates)
  if (is.null(x)) return(character())
  if (is.raw(x)) x <- rawToChar(x)
  strsplit(paste(as.character(x), collapse=""), "", fixed=TRUE)[[1L]]
}

extract_abif_trace <- function(path) {
  if (!requireNamespace("sangerseqR", quietly=TRUE)) stop("Missing R package: sangerseqR")
  abif <- sangerseqR::read.abif(path); sanger <- sangerseqR::sangerseq(abif)
  fields <- methods::slot(abif, "data")
  calls <- toupper(sangerseqR::primarySeq(sanger, string=TRUE)); calls <- strsplit(calls,"",fixed=TRUE)[[1L]]
  quality <- numeric_abif_tag(fields, c("PCON2","PCON1"))
  locations <- as.integer(numeric_abif_tag(fields, c("PLOC2","PLOC1")))
  trace <- sangerseqR::traceMatrix(sanger)
  if (!is.matrix(trace) || ncol(trace) != 4L) stop("ABIF trace does not expose four channels")
  colnames(trace) <- c("A","C","G","T")
  dye_order <- paste(character_abif_tag(fields,c("FWO_1","FWO1")),collapse="")
  if (!length(calls) || length(quality)!=length(calls) || length(locations)!=length(calls)) stop("PBAS/PCON/PLOC lengths are inconsistent")
  # ABIF PLOC is zero-based. sangerseqR's abif -> sangerseq method explicitly
  # constructs peak positions as PLOC.2 + 1, independently of whether a zero
  # occurs in a particular file.
  locations <- normalize_abif_ploc(locations)
  if (any(locations<1L|locations>nrow(trace))) stop("Peak location outside DATA trace")
  list(called_bases=calls, qualities=quality, peak_locations=locations,
       trace=trace, dye_order=dye_order, data_fields=fields)
}

normalize_abif_ploc <- function(locations) as.integer(locations)+1L
