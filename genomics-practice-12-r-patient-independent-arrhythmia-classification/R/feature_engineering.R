aami_class <- function(symbol) {
  output <- rep(NA_character_, length(symbol))
  output[symbol %in% c("N", "L", "R", "e", "j")] <- "N"
  output[symbol %in% c("A", "a", "J", "S")] <- "S"
  output[symbol %in% c("V", "E", "r")] <- "V"
  output[symbol == "F"] <- "F"
  output[symbol %in% c("/", "f", "Q", "?")] <- "Q"
  output
}

contiguous_qrs_width <- function(values, sampling_hz) {
  absolute <- abs(values)
  peak <- which.max(absolute)
  threshold <- max(0.02, 0.20 * absolute[[peak]])
  left <- peak
  while (left > 1L && absolute[[left - 1L]] >= threshold) left <- left - 1L
  right <- peak
  while (right < length(absolute) && absolute[[right + 1L]] >= threshold) right <- right + 1L
  (right - left + 1L) * 1000 / sampling_hz
}

extract_record_features <- function(raw_directory, record_id, partition) {
  record <- read_mitdb_record(raw_directory, record_id)
  annotations <- record$annotations
  annotations$aami_class <- aami_class(annotations$symbol)
  beats <- annotations[!is.na(annotations$aami_class), , drop = FALSE]
  sampling_hz <- record$sampling_hz
  rr_ms <- diff(beats$sample) * 1000 / sampling_hz
  rows <- vector("list", max(0L, nrow(beats) - 2L))
  retained <- 0L
  for (index in 2L:(nrow(beats) - 1L)) {
    sample <- beats$sample[[index]]
    left <- sample - round(0.25 * sampling_hz)
    right <- sample + round(0.25 * sampling_hz)
    qleft <- sample - round(0.12 * sampling_hz)
    qright <- sample + round(0.12 * sampling_hz)
    if (left < 0L || right >= length(record$signal) || qleft < 0L ||
        qright >= length(record$signal)) next
    # WFDB sample zero corresponds to R index one.
    position <- sample + 1L
    pre <- record$signal[(left + 1L):(sample - round(0.18 * sampling_hz) + 1L)]
    post <- record$signal[(sample + round(0.18 * sampling_hz) + 1L):(right + 1L)]
    baseline <- median(c(pre, post))
    qrs <- record$signal[(qleft + 1L):(qright + 1L)] - baseline
    local_start <- max(1L, index - 5L)
    local_rr <- median(rr_ms[local_start:(index - 1L)])
    previous_rr <- rr_ms[[index - 1L]]
    next_rr <- rr_ms[[index]]
    class_value <- beats$aami_class[[index]]
    target <- if (class_value == "V") 1L else if (class_value %in% c("N", "S")) 0L else NA_integer_
    retained <- retained + 1L
    rows[[retained]] <- data.frame(
      record = as.character(record_id), partition = partition, sample = sample,
      time_seconds = sample / sampling_hz, lead = record$lead,
      symbol = beats$symbol[[index]], aami_class = class_value,
      target_ventricular = target, rr_prev_ms = previous_rr,
      rr_next_ms = next_rr, local_rr_ms = local_rr,
      prematurity_ratio = previous_rr / local_rr,
      pause_ratio = next_rr / local_rr,
      qrs_proxy_ms = contiguous_qrs_width(qrs, sampling_hz),
      amplitude_range_mv = diff(range(qrs)),
      r_amplitude_mv = record$signal[[position]] - baseline,
      absolute_area_mvs = sum(abs(qrs)) / sampling_hz,
      signed_area_mvs = sum(qrs) / sampling_hz,
      energy_mv2s = sum(qrs ^ 2) / sampling_hz,
      max_abs_slope_mvs = max(abs(diff(qrs))) * sampling_hz,
      pre_post_difference_mv = mean(qrs[seq_len(floor(length(qrs) / 2))]) -
        mean(qrs[(floor(length(qrs) / 2) + 2L):length(qrs)]),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows[seq_len(retained)])
}

build_feature_table <- function(raw_directory, partitions) {
  tables <- lapply(seq_len(nrow(partitions)), function(index) {
    extract_record_features(raw_directory, partitions$record[[index]],
                            partitions$partition[[index]])
  })
  output <- do.call(rbind, tables)
  rownames(output) <- NULL
  output
}
