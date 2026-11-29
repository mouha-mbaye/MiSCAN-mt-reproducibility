# Pure functions implementing quality-based contiguous trimming. This file has
# no dependency on AB1 data or Bioconductor so the algorithm can be unit tested.

validate_sequence_quality <- function(sequence, quality) {
  if (is.null(quality) || !length(quality)) {
    return(list(status = "no_quality_scores", message = "No usable PCON quality scores"))
  }
  if (nchar(sequence, type = "chars") != length(quality)) {
    return(list(
      status = "quality_length_mismatch",
      message = sprintf(
        "Called sequence has %d bases but PCON contains %d quality scores",
        nchar(sequence, type = "chars"), length(quality)
      )
    ))
  }
  if (any(!is.finite(quality)) || any(quality < 0)) {
    return(list(status = "invalid_quality_scores",
                message = "Quality scores must be finite and non-negative"))
  }
  list(status = "valid", message = NA_character_)
}

# Modified Mott trimming
# ----------------------
# For Phred quality Q_i, p_i = 10^(-Q_i/10) is the estimated error
# probability. Given an error-probability cutoff c, each base receives
# score_i = c - p_i. The retained interval is the contiguous subsequence with
# maximum positive total score, found in O(n) time with Kadane's algorithm.
# A base has positive individual contribution exactly when
# Q_i > -10*log10(c), but low-quality internal bases can remain when supported
# by the surrounding high-quality evidence. Ties retain the longer interval,
# then the earliest interval, making results deterministic.
modified_mott_trim <- function(quality, cutoff = 0.05) {
  if (length(cutoff) != 1L || !is.finite(cutoff) || cutoff <= 0 || cutoff >= 1) {
    stop("cutoff must be one finite number strictly between 0 and 1", call. = FALSE)
  }
  if (!length(quality)) {
    return(list(status = "no_quality_scores", start = NA_integer_,
                end = NA_integer_, length = 0L, score = NA_real_))
  }
  if (any(!is.finite(quality)) || any(quality < 0)) {
    stop("quality scores must be finite and non-negative", call. = FALSE)
  }

  scores <- cutoff - 10^(-quality / 10)
  best_sum <- 0
  best_start <- NA_integer_
  best_end <- NA_integer_
  current_sum <- 0
  current_start <- 1L
  tolerance <- sqrt(.Machine$double.eps)

  for (i in seq_along(scores)) {
    if (current_sum <= 0) {
      current_sum <- scores[[i]]
      current_start <- i
    } else {
      current_sum <- current_sum + scores[[i]]
    }

    current_length <- i - current_start + 1L
    best_length <- if (is.na(best_start)) 0L else best_end - best_start + 1L
    is_better <- current_sum > best_sum + tolerance
    is_equal_but_longer <- abs(current_sum - best_sum) <= tolerance &&
      current_sum > 0 && current_length > best_length
    if (is_better || is_equal_but_longer) {
      best_sum <- current_sum
      best_start <- current_start
      best_end <- i
    }
  }

  if (is.na(best_start) || best_sum <= 0) {
    return(list(status = "no_positive_segment", start = NA_integer_,
                end = NA_integer_, length = 0L, score = best_sum))
  }
  list(status = "trimmed", start = as.integer(best_start),
       end = as.integer(best_end), length = as.integer(best_end - best_start + 1L),
       score = best_sum)
}

