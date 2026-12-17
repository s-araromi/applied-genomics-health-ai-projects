getwd()

# List the available input files
list.files("data")

# Find the input files
data_files <- list.files("data", full.names = TRUE)

# Summarise their names and sizes
file_inventory <- data.frame(
  filename = basename(data_files),
  size_kb = round(file.info(data_files)$size / 1024, 1)
)

print(file_inventory, row.names = FALSE)

# Import sample information
samples <- read.table(
  "data/samples.panel",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Inspect the first six rows
head(samples)

# Check the number of rows and columns
dim(samples)

# Count individuals in each super-population group
table(samples$super_pop)

# Read the compressed VCF as text
vcf_connection <- gzfile("data/fto.vcf.gz", open = "rt")
vcf_lines <- readLines(vcf_connection)
close(vcf_connection)

# Remove metadata lines beginning with ##
# Keep the column header, which begins with #CHROM
vcf_table_lines <- vcf_lines[!startsWith(vcf_lines, "##")]

# Import the remaining tab-separated table
vcf <- read.delim(
  text = vcf_table_lines,
  comment.char = "",
  quote = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Inspect its dimensions and variant information
dim(vcf)
vcf[, 1:9]

# Inspect six sample genotype entries for the first variant
vcf[1, 10:15]

# Extract sample identifiers from the genotype columns
vcf_sample_ids <- names(vcf)[-(1:9)]

# Check uniqueness and membership
sample_checks <- c(
  unique_vcf_ids = anyDuplicated(vcf_sample_ids) == 0,
  unique_panel_ids = anyDuplicated(samples$sample) == 0,
  same_sample_set = setequal(vcf_sample_ids, samples$sample)
)

print(sample_checks)

# Stop here if any check fails
stopifnot(all(sample_checks))

# Arrange the sample panel in the same order as the VCF columns
samples_aligned <- samples[
  match(vcf_sample_ids, samples$sample),
]

# Confirm exact agreement in order
identical(vcf_sample_ids, samples_aligned$sample)

# Find the anchor variant
anchor_row <- which(vcf$ID == "rs9939609")
stopifnot(length(anchor_row) == 1)

# Extract its genotypes in VCF sample order
anchor_gt <- unlist(
  vcf[anchor_row, vcf_sample_ids],
  use.names = FALSE
)

# Select individuals labelled EUR
eur_gt <- anchor_gt[samples_aligned$super_pop == "EUR"]

# Require complete, phased, biallelic genotypes
stopifnot(all(eur_gt %in% c("0|0", "0|1", "1|0", "1|1")))

# Count each genotype
table(eur_gt)
length(eur_gt)

# Calculate EUR A allele frequency
eur_a_count <- 101 + 115 + 2 * 100
eur_a_frequency <- eur_a_count / (2 * length(eur_gt))

eur_a_frequency

# Select AFR genotypes
afr_gt <- anchor_gt[samples_aligned$super_pop == "AFR"]

# Inspect AFR genotype counts
table(afr_gt)
length(afr_gt)

# Check that all genotypes have the expected format
stopifnot(all(afr_gt %in% c("0|0", "0|1", "1|0", "1|1")))

# Split each genotype into its two allele codes
afr_alleles <- as.integer(
  unlist(strsplit(afr_gt, split = "|", fixed = TRUE))
)

# Calculate AFR A allele frequency
afr_a_frequency <- sum(afr_alleles) / length(afr_alleles)

# Compare EUR and AFR
frequency_comparison <- data.frame(
  group = c("EUR", "AFR"),
  individuals = c(length(eur_gt), length(afr_gt)),
  A_frequency = c(eur_a_frequency, afr_a_frequency)
)

print(frequency_comparison)



# ---- Two-marker haplotypes in EUR ----

# Find the comparison marker
marker_row <- which(vcf$ID == "rs1421085")
stopifnot(length(marker_row) == 1)

# Extract its genotypes and select EUR individuals
marker_gt <- unlist(
  vcf[marker_row, vcf_sample_ids],
  use.names = FALSE
)

eur_marker_gt <- marker_gt[samples_aligned$super_pop == "EUR"]

# Check the genotype format
stopifnot(all(
  eur_marker_gt %in% c("0|0", "0|1", "1|0", "1|1")
))

# Split both variants into chromosome-level allele codes
eur_anchor_alleles <- as.integer(
  unlist(strsplit(eur_gt, "|", fixed = TRUE))
)

eur_marker_alleles <- as.integer(
  unlist(strsplit(eur_marker_gt, "|", fixed = TRUE))
)

# Count the two-marker combinations
eur_haplotype_counts <- table(
  rs9939609 = eur_anchor_alleles,
  rs1421085 = eur_marker_alleles
)

eur_haplotype_counts

# Convert counts into proportions
prop.table(eur_haplotype_counts)

# ---- Calculate LD in EUR ----

eur_haplotype_freq <- prop.table(eur_haplotype_counts)

# A frequency at rs9939609: sum across row "1"
eur_p_A <- sum(eur_haplotype_freq["1", ])

# C frequency at rs1421085: sum down column "1"
eur_p_C <- sum(eur_haplotype_freq[, "1"])

# Observed frequency of A and C on the same chromosome
eur_p_AC <- eur_haplotype_freq["1", "1"]

# Expected joint frequency under independence
eur_expected_AC <- eur_p_A * eur_p_C

# Calculate D
eur_D <- eur_p_AC - eur_expected_AC

# Calculate r-squared
eur_r2 <- eur_D^2 / (
  eur_p_A * (1 - eur_p_A) *
    eur_p_C * (1 - eur_p_C)
)

# Display the results
eur_ld_summary <- data.frame(
  group = "EUR",
  A_frequency = eur_p_A,
  C_frequency = eur_p_C,
  observed_AC = eur_p_AC,
  expected_AC = eur_expected_AC,
  D = eur_D,
  r_squared = eur_r2
)

print(eur_ld_summary)



# ---- Two-marker haplotypes in AFR ----

# Find the comparison marker
marker_row <- which(vcf$ID == "rs1421085")
stopifnot(length(marker_row) == 1)

# Extract its genotypes in VCF sample order
marker_gt <- unlist(
  vcf[marker_row, vcf_sample_ids],
  use.names = FALSE
)

# Select AFR individuals at both variants
afr_gt <- anchor_gt[
  samples_aligned$super_pop == "AFR"
]

afr_marker_gt <- marker_gt[
  samples_aligned$super_pop == "AFR"
]

# Check that both variants have complete phased genotypes
stopifnot(
  all(afr_gt %in% c("0|0", "0|1", "1|0", "1|1")),
  all(afr_marker_gt %in% c("0|0", "0|1", "1|0", "1|1"))
)

# Split genotypes into chromosome-level allele codes
afr_anchor_alleles <- as.integer(
  unlist(strsplit(afr_gt, "|", fixed = TRUE))
)

afr_marker_alleles <- as.integer(
  unlist(strsplit(afr_marker_gt, "|", fixed = TRUE))
)

# Count the two-marker combinations
afr_haplotype_counts <- table(
  rs9939609 = afr_anchor_alleles,
  rs1421085 = afr_marker_alleles
)

print(afr_haplotype_counts)

# ---- Calculate LD in AFR ----

# Convert chromosome counts into frequencies
afr_haplotype_freq <- prop.table(afr_haplotype_counts)

# Calculate individual allele frequencies
afr_p_A <- sum(afr_haplotype_freq["1", ])
afr_p_C <- sum(afr_haplotype_freq[, "1"])

# Observed A-C frequency
afr_p_AC <- afr_haplotype_freq["1", "1"]

# Expected A-C frequency under independence
afr_expected_AC <- afr_p_A * afr_p_C

# Calculate D
afr_D <- afr_p_AC - afr_expected_AC

# Calculate r-squared
afr_r2 <- afr_D^2 / (
  afr_p_A * (1 - afr_p_A) *
    afr_p_C * (1 - afr_p_C)
)

# Assemble the AFR results
afr_ld_summary <- data.frame(
  group = "AFR",
  A_frequency = afr_p_A,
  C_frequency = afr_p_C,
  observed_AC = afr_p_AC,
  expected_AC = afr_expected_AC,
  D = afr_D,
  r_squared = afr_r2
)

print(afr_ld_summary)

# Compare EUR and AFR
ld_comparison <- rbind(eur_ld_summary, afr_ld_summary)

print(ld_comparison)



# ---- Plot the EUR–AFR LD comparison ----

bar_positions <- barplot(
  height = ld_comparison$r_squared,
  names.arg = ld_comparison$group,
  ylim = c(0, 1),
  col = c("steelblue", "darkorange"),
  xlab = "1000 Genomes reference group",
  ylab = expression(r^2),
  main = "LD between rs9939609 and rs1421085"
)

# Add the project's tagging threshold
abline(
  h = 0.8,
  lty = 2,
  col = "grey40"
)

# Label each bar with its calculated value
text(
  x = bar_positions,
  y = ld_comparison$r_squared + 0.04,
  labels = round(ld_comparison$r_squared, 3)
)

legend(
  "topright",
  legend = "Tagging threshold: 0.8",
  lty = 2,
  col = "grey40",
  bty = "n"
)




# ---- Reusable LD calculation for one reference group ----

calculate_group_ld <- function(group_label) {

  # Identify individuals belonging to this group
  selected <- samples_aligned$super_pop == group_label
  stopifnot(sum(selected) > 0)

  # Select their genotypes at both variants
  group_anchor_gt <- anchor_gt[selected]
  group_marker_gt <- marker_gt[selected]

  # Require complete, phased, biallelic genotypes
  valid_gt <- c("0|0", "0|1", "1|0", "1|1")

  stopifnot(
    all(group_anchor_gt %in% valid_gt),
    all(group_marker_gt %in% valid_gt)
  )

  # Extract alleles in matching chromosome order
  anchor_alleles <- as.integer(
    unlist(strsplit(group_anchor_gt, "|", fixed = TRUE))
  )

  marker_alleles <- as.integer(
    unlist(strsplit(group_marker_gt, "|", fixed = TRUE))
  )

  # Calculate allele and joint frequencies
  p_A <- mean(anchor_alleles)
  p_C <- mean(marker_alleles)
  p_AC <- mean(anchor_alleles * marker_alleles)

  # Calculate LD
  expected_AC <- p_A * p_C
  D <- p_AC - expected_AC
  denominator <- p_A * (1 - p_A) * p_C * (1 - p_C)

  # r-squared is undefined if either allele has no variation
  r_squared <- if (denominator > 0) {
    D^2 / denominator
  } else {
    NA_real_
  }

  # Return one row of results
  data.frame(
    group = group_label,
    individuals = sum(selected),
    A_frequency = p_A,
    C_frequency = p_C,
    observed_AC = p_AC,
    expected_AC = expected_AC,
    D = D,
    r_squared = r_squared
  )
}

# ---- Apply the function to all five groups ----

groups <- c("AFR", "AMR", "EAS", "EUR", "SAS")

ld_all_groups <- do.call(
  rbind,
  lapply(groups, calculate_group_ld)
)

print(ld_all_groups)



# ---- Calculate signed D-prime ----

# Extract the frequencies and D estimates
p_A <- ld_all_groups$A_frequency
p_C <- ld_all_groups$C_frequency
D_values <- ld_all_groups$D

# Find the maximum possible magnitude of D,
# allowing for whether the observed D is positive or negative
D_limit <- ifelse(
  D_values >= 0,
  pmin(p_A * (1 - p_C), (1 - p_A) * p_C),
  pmin(p_A * p_C, (1 - p_A) * (1 - p_C))
)

# Normalize D; undefined when either allele has no variation
ld_all_groups$D_prime <- ifelse(
  D_limit > 0,
  D_values / D_limit,
  NA_real_
)

# Compare the two LD measures
print(
  ld_all_groups[, c("group", "r_squared", "D_prime")]
)



# ---- Bootstrap uncertainty for EUR r-squared ----

# Calculate r-squared from two matching genotype vectors
calculate_pair_r2 <- function(anchor_genotypes, marker_genotypes) {

  anchor_alleles <- as.integer(
    unlist(strsplit(anchor_genotypes, "|", fixed = TRUE))
  )

  marker_alleles <- as.integer(
    unlist(strsplit(marker_genotypes, "|", fixed = TRUE))
  )

  p_anchor <- mean(anchor_alleles)
  p_marker <- mean(marker_alleles)
  p_both <- mean(anchor_alleles * marker_alleles)

  D <- p_both - p_anchor * p_marker

  denominator <- (
    p_anchor * (1 - p_anchor) *
      p_marker * (1 - p_marker)
  )

  if (denominator == 0) {
    return(NA_real_)
  }

  D^2 / denominator
}

# Check that this reproduces your original EUR estimate
calculate_pair_r2(eur_gt, eur_marker_gt)

# Fix the random seed so rerunning gives the same results
set.seed(1801)

# Generate 500 person-level bootstrap estimates
eur_bootstrap_r2 <- replicate(500, {

  sampled_people <- sample.int(
    n = length(eur_gt),
    size = length(eur_gt),
    replace = TRUE
  )

  calculate_pair_r2(
    eur_gt[sampled_people],
    eur_marker_gt[sampled_people]
  )
})

# Confirm all replicates produced defined estimates
stopifnot(all(is.finite(eur_bootstrap_r2)))

# Calculate the percentile 95% bootstrap interval
eur_r2_interval <- quantile(
  eur_bootstrap_r2,
  probs = c(0.025, 0.975)
)

print(eur_r2_interval)


# ---- Bootstrap intervals for all five groups ----

bootstrap_group_ld <- function(group_label, B = 500) {

  # Select matching individuals at both variants
  selected <- samples_aligned$super_pop == group_label

  group_anchor_gt <- anchor_gt[selected]
  group_marker_gt <- marker_gt[selected]

  n_people <- length(group_anchor_gt)
  stopifnot(n_people > 0)

  # Resample people, retaining both chromosome copies
  bootstrap_estimates <- replicate(B, {

    sampled_people <- sample.int(
      n = n_people,
      size = n_people,
      replace = TRUE
    )

    calculate_pair_r2(
      group_anchor_gt[sampled_people],
      group_marker_gt[sampled_people]
    )
  })

  # Check that every replicate produced a defined estimate
  stopifnot(all(is.finite(bootstrap_estimates)))

  # Extract the percentile interval
  bounds <- quantile(
    bootstrap_estimates,
    probs = c(0.025, 0.975)
  )

  data.frame(
    group = group_label,
    ci_lower = unname(bounds[1]),
    ci_upper = unname(bounds[2])
  )
}

# Make this set of bootstrap calculations reproducible
set.seed(1802)

# Run the bootstrap for each group
bootstrap_intervals <- do.call(
  rbind,
  lapply(groups, bootstrap_group_ld)
)

# Join intervals to the existing results by group label
ld_with_intervals <- merge(
  ld_all_groups,
  bootstrap_intervals,
  by = "group"
)

# Display estimates and intervals together
print(
  ld_with_intervals[
    , c("group", "r_squared", "ci_lower", "ci_upper")
  ]
)



# ---- Plot estimates with bootstrap intervals ----

plot_ld_intervals <- function(results) {

  positions <- seq_len(nrow(results))

  # Create the plotting area
  plot(
    positions,
    results$r_squared,
    type = "n",
    ylim = c(0, 1),
    xaxt = "n",
    xlab = "1000 Genomes reference group",
    ylab = expression(r^2),
    main = "LD between rs9939609 and rs1421085"
  )

  # Label the horizontal axis
  axis(
    side = 1,
    at = positions,
    labels = results$group
  )

  # Draw the bootstrap intervals
  arrows(
    x0 = positions,
    y0 = results$ci_lower,
    x1 = positions,
    y1 = results$ci_upper,
    angle = 90,
    code = 3,
    length = 0.06,
    col = "steelblue"
  )

  # Add the point estimates
  points(
    positions,
    results$r_squared,
    pch = 19,
    col = "steelblue"
  )

  # Add the chosen tagging threshold
  abline(h = 0.8, lty = 2, col = "grey40")

  legend(
    "bottomright",
    legend = c(
      "Point estimate and 95% bootstrap interval",
      "Chosen threshold: 0.8"
    ),
    pch = c(19, NA),
    lty = c(1, 2),
    col = c("steelblue", "grey40"),
    bty = "n",
    cex = 0.8
  )
}

# Display the figure in RStudio
plot_ld_intervals(ld_with_intervals)

# ---- Save your results ----

dir.create("learning_outputs", showWarnings = FALSE)

write.csv(
  ld_with_intervals,
  file = "learning_outputs/rs9939609_rs1421085_ld.csv",
  row.names = FALSE
)

# Open a PNG graphics device
png(
  filename = "learning_outputs/rs9939609_rs1421085_ld.png",
  width = 1800,
  height = 1200,
  res = 180
)

# Draw the same figure into the PNG file
plot_ld_intervals(ld_with_intervals)

# Close the device to finish saving
dev.off()



# ---- Compare any selected marker with rs9939609 ----

calculate_marker_ld <- function(marker_id, group_label) {

  # Find the comparison marker
  marker_row <- which(vcf$ID == marker_id)
  stopifnot(length(marker_row) == 1)

  # Extract its genotypes in the established sample order
  comparison_gt <- unlist(
    vcf[marker_row, vcf_sample_ids],
    use.names = FALSE
  )

  # Select the same people at both variants
  selected <- samples_aligned$super_pop == group_label

  group_anchor_gt <- anchor_gt[selected]
  group_comparison_gt <- comparison_gt[selected]

  # Validate the selected genotypes
  valid_gt <- c("0|0", "0|1", "1|0", "1|1")

  stopifnot(
    sum(selected) > 0,
    all(group_anchor_gt %in% valid_gt),
    all(group_comparison_gt %in% valid_gt)
  )

  # Return one marker/group result
  data.frame(
    anchor = "rs9939609",
    marker = marker_id,
    group = group_label,
    individuals = sum(selected),
    r_squared = calculate_pair_r2(
      group_anchor_gt,
      group_comparison_gt
    )
  )
}

# Identify the nine comparison markers
comparison_markers <- vcf$ID[vcf$ID != "rs9939609"]

# Collect results for every marker/group combination
result_list <- list()

for (marker_id in comparison_markers) {

  for (group_label in groups) {

    result_list[[length(result_list) + 1]] <- calculate_marker_ld(
      marker_id,
      group_label
    )
  }
}

# Combine the individual results
anchor_ld_all <- do.call(rbind, result_list)

# Check the number of comparisons and their estimates
stopifnot(
  nrow(anchor_ld_all) == 45,
  all(is.finite(anchor_ld_all$r_squared))
)

# Confirm the original marker pair reproduces earlier results
print(
  subset(anchor_ld_all, marker == "rs1421085")
)

# Flag point estimates meeting the chosen threshold
anchor_ld_all$meets_threshold <- anchor_ld_all$r_squared >= 0.8

# Count qualifying markers within each group
threshold_counts <- aggregate(
  meets_threshold ~ group,
  data = anchor_ld_all,
  FUN = sum
)

print(threshold_counts)



# ---- Bootstrap any marker/group comparison ----

bootstrap_marker_ld <- function(marker_id, group_label, B = 500) {

  # Find the comparison marker
  marker_row <- which(vcf$ID == marker_id)
  stopifnot(length(marker_row) == 1)

  # Extract its genotypes in VCF sample order
  comparison_gt <- unlist(
    vcf[marker_row, vcf_sample_ids],
    use.names = FALSE
  )

  # Select matching individuals at both variants
  selected <- samples_aligned$super_pop == group_label

  group_anchor_gt <- anchor_gt[selected]
  group_comparison_gt <- comparison_gt[selected]

  n_people <- length(group_anchor_gt)
  stopifnot(n_people > 0)

  # Resample people, retaining both chromosome copies
  estimates <- replicate(B, {

    sampled_people <- sample.int(
      n = n_people,
      size = n_people,
      replace = TRUE
    )

    calculate_pair_r2(
      group_anchor_gt[sampled_people],
      group_comparison_gt[sampled_people]
    )
  })

  # Require a defined estimate from every replicate
  stopifnot(all(is.finite(estimates)))

  # Calculate the percentile 95% bootstrap interval
  bounds <- quantile(
    estimates,
    probs = c(0.025, 0.975)
  )

  data.frame(
    marker = marker_id,
    group = group_label,
    ci_lower = unname(bounds[1]),
    ci_upper = unname(bounds[2])
  )
}

# ---- Run all 45 bootstrap analyses ----

# Set the seed once before running the comparisons
set.seed(1803)

bootstrap_result_list <- list()

for (marker_id in comparison_markers) {

  message("Bootstrapping: ", marker_id)

  for (group_label in groups) {

    # Store one result in the next list position
    bootstrap_result_list[[length(bootstrap_result_list) + 1]] <-
      bootstrap_marker_ld(
        marker_id = marker_id,
        group_label = group_label,
        B = 500
      )
  }
}

# Combine the 45 interval results
anchor_bootstrap_intervals <- do.call(
  rbind,
  bootstrap_result_list
)

# Join estimates and intervals by marker AND group
anchor_ld_with_intervals <- merge(
  anchor_ld_all,
  anchor_bootstrap_intervals,
  by = c("marker", "group")
)

# Confirm that every comparison is present
stopifnot(nrow(anchor_ld_with_intervals) == 45)

# Flag lower interval bounds meeting the threshold
anchor_ld_with_intervals$lower_ci_meets_threshold <-
  anchor_ld_with_intervals$ci_lower >= 0.8

# Count qualifying markers using both criteria
threshold_summary <- aggregate(
  cbind(
    meets_threshold,
    lower_ci_meets_threshold
  ) ~ group,
  data = anchor_ld_with_intervals,
  FUN = sum
)

print(threshold_summary)



# ---- Identify markers whose intervals extend below the threshold ----

markers_to_review <- subset(
  anchor_ld_with_intervals,
  meets_threshold & !lower_ci_meets_threshold,
  select = c(
    "marker",
    "group",
    "r_squared",
    "ci_lower",
    "ci_upper"
  )
)

print(markers_to_review)

# ---- Save all nine-marker results ----

dir.create("learning_outputs", showWarnings = FALSE)

write.csv(
  anchor_ld_with_intervals,
  file = "learning_outputs/all_anchor_comparisons.csv",
  row.names = FALSE
)

write.csv(
  threshold_summary,
  file = "learning_outputs/tagging_threshold_summary.csv",
  row.names = FALSE
)



# ---- Calculate pooled LD for the original marker pair ----

# Explicitly select rs1421085 again
pooled_marker_row <- which(vcf$ID == "rs1421085")
stopifnot(length(pooled_marker_row) == 1)

pooled_marker_gt <- unlist(
  vcf[pooled_marker_row, vcf_sample_ids],
  use.names = FALSE
)

# Extract matching chromosome-level alleles across all individuals
pooled_anchor_alleles <- as.integer(
  unlist(strsplit(anchor_gt, "|", fixed = TRUE))
)

pooled_marker_alleles <- as.integer(
  unlist(strsplit(pooled_marker_gt, "|", fixed = TRUE))
)

# Calculate pooled frequencies
pooled_p_A <- mean(pooled_anchor_alleles)
pooled_p_C <- mean(pooled_marker_alleles)

pooled_p_AC <- mean(
  pooled_anchor_alleles * pooled_marker_alleles
)

# Assemble the pooled results
pooled_ld_summary <- data.frame(
  group = "Pooled",
  individuals = length(anchor_gt),
  A_frequency = pooled_p_A,
  C_frequency = pooled_p_C,
  observed_AC = pooled_p_AC,
  expected_AC = pooled_p_A * pooled_p_C,
  D = pooled_p_AC - pooled_p_A * pooled_p_C,
  r_squared = calculate_pair_r2(
    anchor_gt,
    pooled_marker_gt
  )
)

# Combine the five group estimates with the pooled estimate
pooled_comparison <- rbind(
  ld_all_groups[, names(pooled_ld_summary)],
  pooled_ld_summary
)

print(
  pooled_comparison[
    , c("group", "individuals", "D", "r_squared")
  ]
)



# ---- Decompose pooled D ----

# Confirm that group counts cover the pooled sample
stopifnot(
  sum(ld_all_groups$individuals) ==
    pooled_ld_summary$individuals
)

# Calculate each group's weight
group_weights <- ld_all_groups$individuals /
  sum(ld_all_groups$individuals)

# Calculate weighted allele frequencies
weighted_p_A <- sum(
  group_weights * ld_all_groups$A_frequency
)

weighted_p_C <- sum(
  group_weights * ld_all_groups$C_frequency
)

# Confirm agreement with frequencies calculated directly
stopifnot(
  abs(weighted_p_A - pooled_p_A) < 1e-12,
  abs(weighted_p_C - pooled_p_C) < 1e-12
)

# Component 1: weighted within-group D
within_group_D <- sum(
  group_weights * ld_all_groups$D
)

# Component 2: weighted covariance of group allele frequencies
between_group_component <- sum(
  group_weights *
    (ld_all_groups$A_frequency - weighted_p_A) *
    (ld_all_groups$C_frequency - weighted_p_C)
)

# Reconstruct pooled D
reconstructed_D <- within_group_D + between_group_component

# Compare with the directly calculated value
direct_pooled_D <- pooled_ld_summary$D
reconstruction_error <- reconstructed_D - direct_pooled_D

decomposition_summary <- data.frame(
  component = c(
    "Weighted within-group D",
    "Between-group frequency component",
    "Reconstructed pooled D",
    "Direct pooled D",
    "Reconstruction error"
  ),
  value = c(
    within_group_D,
    between_group_component,
    reconstructed_D,
    direct_pooled_D,
    reconstruction_error
  )
)

print(decomposition_summary, row.names = FALSE)

# Verify the identity within numerical precision
stopifnot(abs(reconstruction_error) < 1e-12)



# ---- Save pooled LD results ----

write.csv(
  pooled_comparison,
  file = "learning_outputs/pooled_ld_comparison.csv",
  row.names = FALSE
)

write.csv(
  decomposition_summary,
  file = "learning_outputs/pooled_D_decomposition.csv",
  row.names = FALSE
)

# Record the R environment used for this analysis
writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  con = "learning_outputs/session_info.txt"
)

message("Analysis completed and results saved.")
