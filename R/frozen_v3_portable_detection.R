# Locus-portable application of the locked Frozen v3 decision rules.
#
# Thresholds are obtained exclusively from the Frozen v3 configuration via
# frozen_v3_detection_spec(). The caller supplies only the boolean analytical
# scope; no coordinate interval or threshold is accepted by this interface.
frozen_v3_detection_scoped <- function(events, frozen, analysis_scope) {
  if (!is.data.frame(events)) stop("events must be a data frame")
  if (!is.logical(analysis_scope) || length(analysis_scope) != nrow(events) ||
      anyNA(analysis_scope))
    stop("analysis_scope must be a complete logical vector with one value per event")

  spec <- frozen_v3_detection_spec(frozen)
  config <- spec$config
  grid <- spec$grid
  model <- v2_quality_model(grid, config$quality_model)

  trace_quality <- is.finite(events$local_median_quality) &
    events$local_median_quality >= model$minimum_local_median_quality &
    is.finite(events$read_analysis_region_mean_quality) &
    events$read_analysis_region_mean_quality >= model$minimum_read_analysis_region_mean_quality

  base_gate <- rep(TRUE, nrow(events))
  if (!is.null(model$candidate_minimum_base_quality))
    base_gate <- is.finite(events$base_quality) &
      events$base_quality >= model$candidate_minimum_base_quality

  edge <- is.finite(events$distance_from_analysis_edge) &
    events$distance_from_analysis_edge >= config$minimum_distance_from_analysis_edge

  callable <- trace_quality & base_gate & edge & analysis_scope
  candidate <- callable &
    is.finite(events$exact_PLOC_minor_peak_fraction) &
    events$exact_PLOC_minor_peak_fraction >= config$exact_PLOC_minor_fraction_threshold &
    events$exact_PLOC_minor_peak_fraction <= grid$fixed$maximum_exact_PLOC_minor_fraction &
    is.finite(events$background_to_exact_minor_ratio) &
    events$background_to_exact_minor_ratio <= config$maximum_background_to_exact_minor_ratio

  high_base <- rep(TRUE, nrow(events))
  if (!is.null(model$high_confidence_minimum_base_quality))
    high_base <- is.finite(events$base_quality) &
      events$base_quality >= model$high_confidence_minimum_base_quality

  high <- candidate & high_base &
    events$exact_PLOC_minor_peak_fraction >= grid$high_confidence$minimum_exact_PLOC_minor_fraction &
    events$local_median_quality >= grid$high_confidence$minimum_local_median_quality &
    events$read_analysis_region_mean_quality >= grid$high_confidence$minimum_read_analysis_region_mean_quality
  if (!isTRUE(grid$high_confidence$repeats_allowed))
    high <- high & !events$is_repeat_region

  list(callable = callable, candidate = candidate, high = high,
    trace_quality = trace_quality, base_gate = base_gate, edge = edge)
}
