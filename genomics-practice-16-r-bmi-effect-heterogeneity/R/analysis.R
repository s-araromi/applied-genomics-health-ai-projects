# Project 16 numerical methods. Only base/recommended R packages are used.

read_source <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  x <- read.delim(con, colClasses = "character", check.names = FALSE,
                  na.strings = character(), quote = "", comment.char = "")
  expected <- c("SNP", "A1", "A2", "Freq1.Hapmap", "b", "se", "p", "N")
  if (!identical(names(x), expected)) stop("Unexpected source schema")
  x
}

numeric_valid <- function(x) {
  # N is a released analysis weight/count field and can be fractional.
  b <- suppressWarnings(as.numeric(x$b))
  se <- suppressWarnings(as.numeric(x$se))
  p <- suppressWarnings(as.numeric(x$p))
  n <- suppressWarnings(as.numeric(x$N))
  is.finite(b) & is.finite(se) & se > 0 &
    is.finite(p) & p >= 0 & p <= 1 & is.finite(n) & n > 0
}

rounding_halfunit <- function(text) {
  # Half the last displayed decimal place; assumption: rounding to nearest.
  # This addresses printed precision, not unknown upstream measurement error.
  vapply(text, function(s) {
    s <- tolower(s)
    if (!grepl("^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)(e[+-]?[0-9]+)?$", s))
      stop("Cannot infer displayed precision")
    parts <- strsplit(s, "e", fixed = TRUE)[[1]]
    exponent <- if (length(parts) == 2) as.integer(parts[2]) else 0L
    decimals <- if (grepl(".", parts[1], fixed = TRUE))
      nchar(sub(".*\\.", "", parts[1])) else 0L
    0.5 * 10^(exponent - decimals)
  }, numeric(1), USE.NAMES = FALSE)
}

contrast <- function(bm, bw, sm, sw, rho = 0) {
  if (length(bm) == 0 || length(unique(lengths(list(bm, bw, sm, sw)))) != 1 ||
      any(!is.finite(c(bm, bw, sm, sw))) || any(c(sm, sw) <= 0) ||
      length(rho) != 1 || !is.finite(rho) || abs(rho) >= 1)
    stop("Invalid contrast inputs")
  variance <- sm^2 + sw^2 - 2 * rho * sm * sw
  delta <- bm - bw
  se <- sqrt(variance)
  z <- delta / se
  data.frame(delta = delta, se_delta = se, z = z,
             p_difference = 2 * pnorm(-abs(z)),
             ci_low = delta - qnorm(.975) * se,
             ci_high = delta + qnorm(.975) * se)
}

harmonize <- function(men, women) {
  # Retain an audit row for every selected men's record, including exclusions.
  index <- match(men$SNP, women$SNP)
  w <- women[index, , drop = FALSE]
  duplicate_m <- duplicated(men$SNP) | duplicated(men$SNP, fromLast = TRUE)
  duplicate_w_ids <- women$SNP[duplicated(women$SNP) | duplicated(women$SNP, fromLast = TRUE)]
  status <- rep("eligible_exact", nrow(men))
  present <- !is.na(index)
  snv <- men$A1 %in% c("A", "C", "G", "T") & men$A2 %in% c("A", "C", "G", "T") &
    w$A1 %in% c("A", "C", "G", "T") & w$A2 %in% c("A", "C", "G", "T") &
    men$A1 != men$A2 & w$A1 != w$A2
  exact <- men$A1 == w$A1 & men$A2 == w$A2
  swapped <- men$A1 == w$A2 & men$A2 == w$A1
  palindrome <- paste0(men$A1, men$A2) %in% c("AT", "TA", "CG", "GC") |
    paste0(w$A1, w$A2) %in% c("AT", "TA", "CG", "GC")
  # Priority makes the exclusion totals mutually exclusive and auditable.
  status[present & swapped & !is.na(swapped)] <- "eligible_swapped"
  status[present & !(exact %in% TRUE | swapped %in% TRUE)] <- "allele_mismatch"
  status[present & palindrome] <- "palindromic"
  status[present & !(numeric_valid(men) & numeric_valid(w))] <- "invalid_numeric"
  status[present & !snv] <- "invalid_alleles"
  status[!present] <- "missing_women"
  status[duplicate_m | men$SNP %in% duplicate_w_ids] <- "duplicate_id"
  valid <- grepl("^eligible_", status)
  data.frame(SNP = men$SNP, status = status, men_A1 = men$A1, men_A2 = men$A2,
             women_A1 = w$A1, women_A2 = w$A2,
             women_beta_multiplier = ifelse(valid, ifelse(swapped, -1, 1), NA_real_),
             women_row = index, stringsAsFactors = FALSE)
}

analyze <- function(men, women, cfg, maximum_n) {
  ledger <- harmonize(men, women)
  keep <- grepl("^eligible_", ledger$status)
  m <- men[keep, , drop = FALSE]
  w <- women[ledger$women_row[keep], , drop = FALSE]
  if (!nrow(m)) stop("No harmonized variants")
  bm <- as.numeric(m$b)
  bw <- as.numeric(w$b) * ledger$women_beta_multiplier[keep]
  sm <- as.numeric(m$se)
  sw <- as.numeric(w$se)
  res <- cbind(data.frame(SNP = m$SNP, effect_allele = m$A1, other_allele = m$A2,
                         beta_men = bm, beta_women_aligned = bw,
                         se_men = sm, se_women = sw,
                         N_men = as.numeric(m$N), N_women = as.numeric(w$N),
                         p_source_men = as.numeric(m$p), p_source_women = as.numeric(w$p)),
               contrast(bm, bw, sm, sw))
  res$q_difference <- p.adjust(res$p_difference, "BH")
  res$N_fraction_men <- res$N_men / maximum_n["men"]
  res$N_fraction_women <- res$N_women / maximum_n["women"]
  res$high_coverage <- res$N_fraction_men >= cfg$coverage_fraction &
    res$N_fraction_women >= cfg$coverage_fraction
  # Fixed-effect synthesis is descriptive; primary endpoint is the contrast.
  weight_m <- 1 / sm^2
  weight_w <- 1 / sw^2
  res$beta_pooled <- (weight_m * bm + weight_w * bw) / (weight_m + weight_w)
  res$se_pooled <- sqrt(1 / (weight_m + weight_w))
  res$Q <- weight_m * (bm - res$beta_pooled)^2 + weight_w * (bw - res$beta_pooled)^2
  res$I2 <- ifelse(res$Q > 0, pmax(0, (res$Q - 1) / res$Q), 0)
  # Bound the absolute contrast over all independent rounding intervals at rho=0.
  uncertainty_b <- rounding_halfunit(m$b) + rounding_halfunit(w$b)
  half_m <- rounding_halfunit(m$se)
  half_w <- rounding_halfunit(w$se)
  lower_se_m <- sm - half_m
  lower_se_w <- sw - half_w
  if (any(lower_se_m <= 0 | lower_se_w <= 0)) stop("SE precision interval reaches zero")
  z_least <- pmax(0, abs(res$delta) - uncertainty_b) /
    sqrt((sm + half_m)^2 + (sw + half_w)^2)
  z_most <- (abs(res$delta) + uncertainty_b) / sqrt(lower_se_m^2 + lower_se_w^2)
  res$p_rounding_min <- 2 * pnorm(-z_most)
  res$p_rounding_max <- 2 * pnorm(-z_least)
  res$q_rounding_max <- p.adjust(res$p_rounding_max, "BH")
  # Report all scenarios on the same multiple-testing family. Coverage is secondary.
  sensitivity <- do.call(rbind, lapply(cfg$rho, function(rho) {
    pc <- contrast(bm, bw, sm, sw, rho)$p_difference
    qc <- p.adjust(pc, "BH")
    hc <- res$high_coverage
    qhc <- p.adjust(pc[hc], "BH")
    data.frame(rho = rho, variants = nrow(res), nominal_p_lt_005 = sum(pc < .05),
               BH_lt_alpha = sum(qc < cfg$alpha), min_p = min(pc),
               high_coverage_variants = sum(hc), high_coverage_BH_lt_alpha = sum(qhc < cfg$alpha))
  }))
  list(ledger = ledger, results = res, sensitivity = sensitivity)
}
