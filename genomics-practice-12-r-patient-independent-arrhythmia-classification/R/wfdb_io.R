# WFDB readers used by Project 12. The implementation is intentionally limited
# to the MIT-BIH files pinned by this project (format 212, two channels).

read_wfdb_header <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (length(lines) < 3L) stop("Incomplete WFDB header: ", path)
  first <- strsplit(trimws(lines[[1L]]), "[[:space:]]+")[[1L]]
  n_signal <- as.integer(first[[2L]])
  sampling_hz <- as.numeric(strsplit(first[[3L]], "/", fixed = TRUE)[[1L]][[1L]])
  n_samples <- as.integer(first[[4L]])
  if (is.na(n_signal) || n_signal != 2L || is.na(sampling_hz)) {
    stop("Project 12 expects a two-signal WFDB header")
  }
  signal_lines <- lines[seq_len(n_signal) + 1L]
  signals <- lapply(signal_lines, function(line) {
    fields <- strsplit(trimws(line), "[[:space:]]+")[[1L]]
    list(
      file = fields[[1L]],
      format = as.integer(sub("[^0-9].*$", "", fields[[2L]])),
      gain = as.numeric(sub("[^0-9.].*$", "", fields[[3L]])),
      adc_zero = as.numeric(fields[[5L]]),
      lead = fields[[length(fields)]])
  })
  if (any(vapply(signals, function(x) x$format != 212L, logical(1L)))) {
    stop("Only WFDB format 212 is supported")
  }
  if (any(!is.finite(vapply(signals, `[[`, numeric(1L), "gain")))) {
    stop("Invalid ADC gain in WFDB header")
  }
  list(record = first[[1L]], n_signal = n_signal, sampling_hz = sampling_hz,
       n_samples = n_samples, signals = signals)
}

decode_format_212 <- function(path) {
  size <- file.info(path)$size
  if (is.na(size) || size %% 3 != 0) stop("Format 212 byte count is not divisible by three")
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  bytes <- as.integer(readBin(connection, what = "raw", n = size))
  b0 <- bytes[seq.int(1L, length(bytes), by = 3L)]
  b1 <- bytes[seq.int(2L, length(bytes), by = 3L)]
  b2 <- bytes[seq.int(3L, length(bytes), by = 3L)]
  first <- b0 + 256L * bitwAnd(b1, 15L)
  second <- b2 + 256L * bitwShiftR(b1, 4L)
  first[first >= 2048L] <- first[first >= 2048L] - 4096L
  second[second >= 2048L] <- second[second >= 2048L] - 4096L
  cbind(first, second)
}

wfdb_label_symbols <- c(
  `0` = " ", `1` = "N", `2` = "L", `3` = "R", `4` = "a",
  `5` = "V", `6` = "F", `7` = "J", `8` = "A", `9` = "S",
  `10` = "E", `11` = "j", `12` = "/", `13` = "Q", `14` = "~",
  `16` = "|", `18` = "s", `19` = "T", `20` = "*", `21` = "D",
  `22` = "\"", `23` = "=", `24` = "p", `25` = "B", `26` = "^",
  `27` = "t", `28` = "+", `29` = "u", `30` = "?", `31` = "!",
  `32` = "[", `33` = "]", `34` = "e", `35` = "n", `36` = "@",
  `37` = "x", `38` = "f", `39` = "(", `40` = ")", `41` = "r")

read_wfdb_annotations <- function(path) {
  size <- file.info(path)$size
  if (is.na(size) || size %% 2 != 0) stop("Annotation byte count must be even")
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  values <- as.integer(readBin(connection, what = "raw", n = size))
  pairs <- matrix(values, ncol = 2L, byrow = TRUE)
  i <- 1L
  sample_total <- 0
  samples <- integer()
  labels <- integer()
  while (i <= nrow(pairs)) {
    if (pairs[i, 1L] == 0L && pairs[i, 2L] == 0L) break
    sample_difference <- 0
    while (i <= nrow(pairs) && bitwShiftR(pairs[i, 2L], 2L) == 59L) {
      if (i + 2L > nrow(pairs)) stop("Truncated SKIP annotation")
      skip <- pairs[i + 1L, 1L] * 65536 + pairs[i + 1L, 2L] * 16777216 +
        pairs[i + 2L, 1L] + pairs[i + 2L, 2L] * 256
      if (skip > 2147483647) skip <- skip - 4294967296
      sample_difference <- sample_difference + skip
      i <- i + 3L
    }
    if (i > nrow(pairs)) stop("Missing annotation after SKIP")
    label <- bitwShiftR(pairs[i, 2L], 2L)
    sample_difference <- sample_difference + pairs[i, 1L] +
      256L * bitwAnd(pairs[i, 2L], 3L)
    sample_total <- sample_total + sample_difference
    samples <- c(samples, sample_total)
    labels <- c(labels, label)
    i <- i + 1L
    while (i <= nrow(pairs) && bitwShiftR(pairs[i, 2L], 2L) > 59L) {
      extra <- bitwShiftR(pairs[i, 2L], 2L)
      if (extra == 63L) {
        length_bytes <- pairs[i, 1L] + 256L * bitwAnd(pairs[i, 2L], 3L)
        i <- i + 1L + ceiling(length_bytes / 2)
      } else {
        i <- i + 1L
      }
    }
  }
  symbol <- unname(wfdb_label_symbols[as.character(labels)])
  symbol[is.na(symbol)] <- ""
  data.frame(sample = samples, label_store = labels, symbol = symbol,
             stringsAsFactors = FALSE)
}

read_mitdb_record <- function(raw_directory, record_id) {
  prefix <- file.path(raw_directory, as.character(record_id))
  header <- read_wfdb_header(paste0(prefix, ".hea"))
  digital <- decode_format_212(paste0(prefix, ".dat"))
  lead_names <- toupper(vapply(header$signals, `[[`, character(1L), "lead"))
  channel <- match("MLII", lead_names)
  if (is.na(channel)) channel <- 1L
  signal_info <- header$signals[[channel]]
  physical <- (digital[, channel] - signal_info$adc_zero) / signal_info$gain
  list(signal = physical, sampling_hz = header$sampling_hz,
       lead = signal_info$lead,
       annotations = read_wfdb_annotations(paste0(prefix, ".atr")))
}
