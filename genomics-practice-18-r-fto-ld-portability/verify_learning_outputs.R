# Verify the saved hands-on results against the reference outputs.

mine <- read.csv(
  "learning_outputs/all_anchor_comparisons.csv",
  stringsAsFactors = FALSE
)

reference <- read.csv(
  "outputs/anchor_intervals.csv",
  stringsAsFactors = FALSE
)

keys <- c("anchor", "marker", "group")

# Require 45 unique comparisons in each result set.
stopifnot(
  nrow(mine) == 45,
  nrow(reference) == 45,
  anyDuplicated(mine[keys]) == 0,
  anyDuplicated(reference[keys]) == 0,
  all(mine$anchor == "rs9939609"),
  all(reference$anchor == "rs9939609")
)

# Join by identifiers rather than relying on row order.
comparison <- merge(mine, reference, by = keys)

stopifnot(
  nrow(comparison) == 45,
  all(is.finite(comparison$r_squared)),
  all(is.finite(comparison$r2)),
  all(comparison$individuals == comparison$n_individuals)
)

maximum_difference <- max(
  abs(comparison$r_squared - comparison$r2)
)

stopifnot(maximum_difference < 1e-12)

# Check the hands-on intervals and threshold flags.
stopifnot(
  all(is.finite(mine$ci_lower)),
  all(is.finite(mine$ci_upper)),
  all(mine$ci_lower >= -1e-12),
  all(mine$ci_upper <= 1 + 1e-12),
  all(mine$ci_lower <= mine$ci_upper),
  all(mine$meets_threshold == (mine$r_squared >= 0.8)),
  all(mine$lower_ci_meets_threshold == (mine$ci_lower >= 0.8))
)

# Recalculate counts from the saved individual comparisons.
calculated_counts <- aggregate(
  cbind(meets_threshold, lower_ci_meets_threshold) ~ group,
  data = mine,
  FUN = sum
)

saved_counts <- read.csv(
  "learning_outputs/tagging_threshold_summary.csv",
  stringsAsFactors = FALSE
)

reference_counts <- read.csv(
  "outputs/tag_summary.csv",
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(calculated_counts) == 5,
  nrow(saved_counts) == 5,
  nrow(reference_counts) == 5,
  anyDuplicated(saved_counts$group) == 0,
  anyDuplicated(reference_counts$group) == 0
)

saved_positions <- match(calculated_counts$group, saved_counts$group)
reference_positions <- match(calculated_counts$group, reference_counts$group)

stopifnot(
  !anyNA(saved_positions),
  !anyNA(reference_positions),
  all(calculated_counts$meets_threshold ==
        saved_counts$meets_threshold[saved_positions]),
  all(calculated_counts$lower_ci_meets_threshold ==
        saved_counts$lower_ci_meets_threshold[saved_positions]),
  all(calculated_counts$meets_threshold ==
        reference_counts$markers_point_r2_ge_threshold[reference_positions]),
  all(calculated_counts$lower_ci_meets_threshold ==
        reference_counts$markers_lower_bound_ge_threshold[reference_positions])
)

summary_lines <- c(
  "All 45 hands-on r-squared estimates match the verified reference within 1e-12.",
  paste("Maximum absolute difference:", format(maximum_difference, scientific = TRUE)),
  "Sample counts, interval bounds, threshold flags and group summaries passed.",
  "Bootstrap interval endpoints were not required to match: the workflows use different random seeds."
)

writeLines(summary_lines, "learning_outputs/validation_summary.txt")
cat(paste(summary_lines, collapse = "\n"), "\n")
