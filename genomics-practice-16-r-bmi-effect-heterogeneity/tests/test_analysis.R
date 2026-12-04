# Automated checks use real GIANT rows; mathematical invariants need no fake data.
options(warn = 2)
source("R/analysis.R")
men <- read_source("data/men_subset.tsv.gz")
women <- read_source("data/women_subset.tsv.gz")
cfg <- dget("config.R")
mx <- read.csv("data/source_max_n.csv")
maximum_n <- setNames(mx$max_N, mx$stratum)
checks <- 0L
check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message)
  checks <<- checks + 1L
}
expect_error <- function(expr) {
  inherits(tryCatch({force(expr); NULL}, error = identity), "error")
}
a <- analyze(men, women, cfg, maximum_n)
r <- a$results
check(nrow(a$ledger) == nrow(men), "Audit coverage changed")
check(nrow(r) + sum(!grepl("^eligible_", a$ledger$status)) == nrow(men), "Accounting fails")
check(!anyDuplicated(r$SNP), "Duplicate eligible IDs")
check(!any(paste0(r$effect_allele, r$other_allele) %in% c("AT", "TA", "CG", "GC")),
      "Palindromes retained")
check(max(abs(r$Q - r$z^2)) < 1e-9, "Two-stratum Q identity fails")
check(all(r$p_rounding_min <= r$p_difference + 1e-14 &
          r$p_rounding_max >= r$p_difference - 1e-14), "Rounding envelope fails")
check(all(r$q_rounding_max >= r$q_difference - 1e-14), "Conservative q-values decreased")
check(all(r$I2 >= 0 & r$I2 <= 1), "I-squared out of range")
i <- match(r$SNP[1:20], men$SNP)
j <- match(r$SNP[1:20], women$SNP)
m <- men[i, , drop = FALSE]
w <- women[j, , drop = FALSE]
baseline <- harmonize(m, w)
check(all(baseline$status == "eligible_exact"), "Unexpected reference alignment")
# An algebraically equivalent representation of real rows tests beta reversal.
w_reverse <- w
w_reverse$A1 <- w$A2
w_reverse$A2 <- w$A1
w_reverse$b <- as.character(-as.numeric(w$b))
reverse <- harmonize(m, w_reverse)
check(all(reverse$status == "eligible_swapped"), "Swapped alleles not identified")
check(max(abs(as.numeric(w_reverse$b) * reverse$women_beta_multiplier - as.numeric(w$b))) < 1e-14,
      "Beta reversal changed real effects")
check(all(harmonize(m, w[nrow(w):1, ])$women_row == nrow(w):1), "Join relies on row order")
check(harmonize(m, w[-1, ])$status[1] == "missing_women", "Missing match silently retained")
check(all(harmonize(rbind(m[1, ], m), w)$status[c(1, 2)] == "duplicate_id"),
      "Duplicate men ID retained")
check(harmonize(m, rbind(w, w[1, ]))$status[1] == "duplicate_id", "Duplicate women ID retained")
invalid <- w
invalid$se[1] <- "0"
check(harmonize(m, invalid)$status[1] == "invalid_numeric", "Nonpositive SE retained")
pal <- which(paste0(men$A1, men$A2) %in% c("AT", "TA", "CG", "GC"))[1]
check(harmonize(men[pal, ], women)$status == "palindromic", "Real palindrome retained")
x <- contrast(r$beta_men, r$beta_women_aligned, r$se_men, r$se_women)
y <- contrast(r$beta_women_aligned, r$beta_men, r$se_women, r$se_men)
check(max(abs(x$delta + y$delta)) < 1e-14 &&
      max(abs(x$p_difference - y$p_difference)) < 1e-14, "Contrast symmetry fails")
check(all(contrast(r$beta_men, r$beta_women_aligned, r$se_men, r$se_women, .1)$p_difference <=
          x$p_difference + 1e-14), "Positive covariance sensitivity has wrong direction")
check(expect_error(contrast(r$beta_men, r$beta_women_aligned, r$se_men, r$se_women, 1)),
      "Invalid correlation accepted")
check(expect_error(contrast(r$beta_men[1:2], r$beta_women_aligned[1:3],
                           r$se_men[1:2], r$se_women[1:2])), "Unequal vector lengths recycled")
check(all(rounding_halfunit(men$b) > 0), "Real displayed precision not parsed")
cat(checks, "automated analytical checks passed using genuine GIANT records.\n")
