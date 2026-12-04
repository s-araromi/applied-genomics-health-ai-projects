#!/usr/bin/env Rscript
# Run from this project directory. Receipt hashes include code, configuration,
# genuine input bytes, provenance and output contents; stale results are refused.
args <- commandArgs(trailingOnly = TRUE)
allowed <- c("--dry-run", "--force")
if (any(!args %in% allowed)) stop("Usage: Rscript run_pipeline.R [--dry-run] [--force]")
if (!file.exists("R/analysis.R")) stop("Run from the project directory")
options(stringsAsFactors = FALSE, digits = 17, warn = 2)
source("R/analysis.R")
cfg <- dget("config.R")
if (!is.list(cfg) || !identical(sort(names(cfg)),
    sort(c("alpha", "coverage_fraction", "rho", "rounding_rho", "top_n"))) ||
    length(cfg$alpha) != 1 || !is.finite(cfg$alpha) || cfg$alpha <= 0 || cfg$alpha >= 1 ||
    length(cfg$coverage_fraction) != 1 || !is.finite(cfg$coverage_fraction) ||
    cfg$coverage_fraction <= 0 || cfg$coverage_fraction > 1 ||
    !identical(cfg$rounding_rho, 0) || !0 %in% cfg$rho ||
    any(!is.finite(cfg$rho) | abs(cfg$rho) >= 1) || anyDuplicated(cfg$rho) ||
    length(cfg$top_n) != 1 || !is.finite(cfg$top_n) || cfg$top_n < 1)
  stop("Invalid configuration")
input_files <- c("run_pipeline.R", "R/analysis.R", "config.R",
                 "data/men_subset.tsv.gz", "data/women_subset.tsv.gz",
                 "data/integrity.csv", "data/source_manifest.json", "data/source_max_n.csv")
expected <- read.csv("data/integrity.csv")
observed <- unname(tools::md5sum(file.path("data", expected$file)))
if (!identical(observed, expected$md5)) stop("Input hash mismatch; restore genuine inputs")
current <- data.frame(file = input_files, md5 = unname(tools::md5sum(input_files)))
if (anyNA(current$md5)) stop("Missing workflow input")
cat("Plan: verify inputs -> harmonize alleles -> contrast and sensitivity -> report -> receipt.\n")
cat("Inputs: first 100,000 men records plus matching women records. No network required.\n")
if ("--dry-run" %in% args) {
  cat("Read-only validation passed; no outputs written.\n")
} else {
  output_files <- c("harmonization.csv", "effect_comparison.csv", "sensitivity.csv",
                    "summary.csv", "top_differences.csv", "comparison.svg",
                    "STAKEHOLDER_REPORT.md", "sessionInfo.txt")
  out_dir <- "outputs"
  receipt_file <- file.path(out_dir, "receipt.csv")
  expected_paths <- file.path(out_dir, output_files)
  make_receipt <- function() rbind(current, data.frame(
    file = expected_paths, md5 = unname(tools::md5sum(expected_paths))))
  valid_cache <- FALSE
  if (file.exists(receipt_file) && all(file.exists(expected_paths))) {
    receipt <- read.csv(receipt_file)
    valid_cache <- identical(receipt, make_receipt())
  }
  if (valid_cache && !"--force" %in% args) {
    cat("Validated cached results and all output hashes; no changes made.\n")
  } else {
    if (dir.exists(out_dir) && length(list.files(out_dir)) && !"--force" %in% args)
      stop("Unverified or stale output directory; inspect then use --force to regenerate")
    mx <- read.csv("data/source_max_n.csv")
    maximum_n <- setNames(mx$max_N, mx$stratum)
    if (nrow(mx) != 2 || anyDuplicated(mx$stratum) ||
        !setequal(names(maximum_n), c("men", "women")) || any(!is.finite(maximum_n) | maximum_n <= 0))
      stop("Invalid full-source maximum N")
    men <- read_source("data/men_subset.tsv.gz")
    women <- read_source("data/women_subset.tsv.gz")
    if (nrow(men) != 100000L) stop("Unexpected subset size")
    a <- analyze(men, women, cfg, maximum_n)
    r <- a$results
    # Validate algebraic and inferential invariants before writing.
    if (max(abs(r$Q - r$z^2)) > 1e-9 ||
        any(r$p_difference < r$p_rounding_min - 1e-14 |
            r$p_difference > r$p_rounding_max + 1e-14) ||
        any(r$q_difference < r$p_difference - 1e-14)) stop("Internal numerical validation failed")
    stages <- sort(table(a$ledger$status))
    summary <- data.frame(metric = c("men_subset_rows", "women_subset_rows", "eligible",
        paste0("status_", names(stages)), "nominal_p_lt_005", "BH_lt_alpha",
        "rounding_robust_BH_lt_alpha", "minimum_difference_p", "high_coverage_variants"),
      value = c(nrow(men), nrow(women), nrow(r), as.numeric(stages),
                sum(r$p_difference < .05), sum(r$q_difference < cfg$alpha),
                sum(r$q_rounding_max < cfg$alpha), min(r$p_difference), sum(r$high_coverage)))
    top <- r[order(r$p_difference, r$SNP), , drop = FALSE]
    top <- head(top, cfg$top_n)
    # Stage writes on the same filesystem; a receipt is published only after success.
    dir.create(out_dir, showWarnings = FALSE)
    stage <- tempfile(".stage-", tmpdir = ".")
    dir.create(stage)
    write.csv(a$ledger, file.path(stage, "harmonization.csv"), row.names = FALSE)
    write.csv(r, file.path(stage, "effect_comparison.csv"), row.names = FALSE)
    write.csv(a$sensitivity, file.path(stage, "sensitivity.csv"), row.names = FALSE)
    write.csv(summary, file.path(stage, "summary.csv"), row.names = FALSE)
    write.csv(top, file.path(stage, "top_differences.csv"), row.names = FALSE)
    svg(file.path(stage, "comparison.svg"), width = 11, height = 8, pointsize = 11)
    par(mfrow = c(2, 2), mar = c(4.4, 4.6, 3.1, 1.2),
        oma = c(2.2, 0, 0, 0), mgp = c(2.7, .8, 0))
    bx <- seq(min(r$beta_men) - 1e-9, max(r$beta_men) + 1e-9, length.out = 65)
    by <- seq(min(r$beta_women_aligned) - 1e-9, max(r$beta_women_aligned) + 1e-9, length.out = 65)
    counts <- table(cut(r$beta_men, bx), cut(r$beta_women_aligned, by))
    image(head(bx, -1) + diff(bx)/2, head(by, -1) + diff(by)/2,
          log1p(counts), col = hcl.colors(48, "Blues 3", rev = TRUE),
          xlab = "Men: effect per allele", ylab = "Women: aligned effect",
          main = "A. Effects (shade: log bin count)")
    abline(0, 1, col = "#b44625", lwd = 1.5)
    expected_p <- -log10(ppoints(nrow(r)))
    observed_p <- -log10(sort(r$p_difference))
    lim <- range(c(expected_p, observed_p))
    plot(expected_p, observed_p, pch = 20, cex = .35, col = "#186678",
         xlab = "Expected -log10(p)", ylab = "Observed -log10(p)",
         main = "B. Effect-difference Q-Q", xlim = lim, ylim = lim)
    abline(0, 1, col = "#b44625", lwd = 1.5)
    points(head(expected_p, cfg$top_n), head(observed_p, cfg$top_n),
           col = "#b44625", pch = 20)
    j <- rev(seq_len(nrow(top)))
    plot(top$delta, j, xlim = range(c(top$ci_low, top$ci_high)), yaxt = "n",
         ylab = "", xlab = "Men minus women (95% interval)",
         main = "C. Smallest nominal contrast p", pch = 19, col = "#186678")
    axis(2, at = j, labels = top$SNP, las = 1, cex.axis = .67)
    segments(top$ci_low, j, top$ci_high, j, col = "#186678")
    abline(v = 0, col = "grey50", lty = 2)
    s <- a$sensitivity
    plot(s$rho, s$nominal_p_lt_005, type = "b", pch = 19, col = "#186678",
         xlab = "Assumed correlation of effect errors",
         ylab = "Variants with contrast p < 0.05", main = "D. Covariance sensitivity")
    mtext("Descriptive subset; related variants; transformed scale; no clinical inference",
          side = 1, outer = TRUE, line = .7, cex = .75)
    dev.off()
    writeLines(c("# Project 16 stakeholder report", "",
      sprintf("The workflow compared %s harmonized variants from a disclosed GIANT BMI subset.",
              format(nrow(r), big.mark = ",")),
      sprintf("%s variants had nominal contrast p < 0.05; %s met BH q < %.2f.",
              sum(r$p_difference < .05), sum(r$q_difference < cfg$alpha), cfg$alpha),
      sprintf("%s met the same BH threshold under conservative displayed-precision bounds.",
              sum(r$q_rounding_max < cfg$alpha)), "",
      "Sensitivity results (BH families adjusted separately):", "",
      "| Error correlation rho | Full eligible subset BH signals | High-coverage subset BH signals |",
      "| --- | --- | --- |",
      vapply(seq_len(nrow(a$sensitivity)), function(i) sprintf("| %.2f | %s | %s |",
        a$sensitivity$rho[i], a$sensitivity$BH_lt_alpha[i],
        a$sensitivity$high_coverage_BH_lt_alpha[i]), character(1)), "",
      "These are correlated variant-level comparisons, not independent loci or confirmed sex interactions.",
      "Primary inference assumes uncorrelated effect errors. Shared families, cohort composition,",
      "trait normalization and printed precision limit interpretation. The rho scenarios are",
      "sensitivity assumptions, not estimates or bounds for the true covariance.", "",
      "Decision: retain this as an exploratory comparison. Any follow-up requires full-release",
      "analysis, cohort/covariance verification, current variant mapping and independent replication.",
      "No clinical prediction, diagnosis or treatment recommendation was produced."),
      file.path(stage, "STAKEHOLDER_REPORT.md"))
    writeLines(sub("[[:blank:]]+$", "", capture.output(sessionInfo())), file.path(stage, "sessionInfo.txt"))
    if (file.exists(receipt_file)) unlink(receipt_file)
    for (name in output_files) {
      destination <- file.path(out_dir, name)
      if (file.exists(destination)) unlink(destination)
      if (!file.rename(file.path(stage, name), destination)) stop("Output publication failed")
    }
    unlink(stage, recursive = TRUE)
    write.csv(make_receipt(), receipt_file, row.names = FALSE)
    cat("Executed analysis; numerical invariants and output receipt validated.\n")
    print(summary, row.names = FALSE)
  }
}
