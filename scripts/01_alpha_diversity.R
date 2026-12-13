#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dplyr))
ABUND_FILE <- "data/ANT_srf_genus.ntu_table_renamed.tsv"
GROUP_FILE <- "data/iCAMP/group.txt"
OUT_DIR <- "results/alpha_diversity"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

N_RAREFACTIONS <- 999
NBOOT_INEXT    <- 999
B_EFFECT       <- 9999
CONF_LEVEL     <- 0.95
SEED           <- 20261116
set.seed(SEED)
meta <- read.delim(
  GROUP_FILE,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

names(meta) <- trimws(sub("^\ufeff", "", names(meta)))

if (!all(c("SampleID", "Group") %in% names(meta))) {
  stop("group.txt must contain exactly identifiable columns: SampleID and Group.")
}

meta$SampleID <- trimws(as.character(meta$SampleID))
meta$Group    <- trimws(as.character(meta$Group))

if (anyNA(meta$SampleID) || any(!nzchar(meta$SampleID)) ||
    anyNA(meta$Group) || any(!nzchar(meta$Group))) {
  stop("Empty or missing SampleID/Group values found in group.txt.")
}

if (anyDuplicated(meta$SampleID)) {
  stop(
    "Duplicated SampleID values in group.txt: ",
    paste(unique(meta$SampleID[duplicated(meta$SampleID)]), collapse = ", ")
  )
}

# Preferred display order. Any additional group in group.txt is retained.
preferred_order <- c(
  "Amundsen_Sea",
  "APBS",
  "Bellingshausen",
  "CCS",
  "Ross_Sea",
  "Dumont_d'Urville_Sea"
)

observed_groups <- unique(meta$Group)

GROUP_ORDER <- c(
  preferred_order[preferred_order %in% observed_groups],
  sort(setdiff(observed_groups, preferred_order))
)

meta$Group <- factor(meta$Group, levels = GROUP_ORDER)

if (!file.exists(ABUND_FILE)) {
  stop("ABUND_FILE does not exist: ", ABUND_FILE,
       "\nPlease edit ABUND_FILE at the beginning of this script.")
}

ab <- read.delim(
  ABUND_FILE,
  header = FALSE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

if (ncol(ab) != 3) {
  stop(
    "The abundance table must be a three-column, headerless TSV:\n",
    "Taxon | SampleID | Count\n",
    "Detected columns: ", ncol(ab)
  )
}

names(ab) <- c("Taxon", "SampleID", "Count")

# Remove a header row only if the file actually contains one.
if (nrow(ab) > 0 &&
    tolower(trimws(as.character(ab$Taxon[1]))) %in% c("taxon", "taxonomy") &&
    tolower(trimws(as.character(ab$SampleID[1]))) %in% c("sampleid", "sample_id")) {
  ab <- ab[-1, , drop = FALSE]
}

ab$Taxon   <- trimws(as.character(ab$Taxon))
ab$SampleID <- trimws(as.character(ab$SampleID))
ab$Count   <- suppressWarnings(as.numeric(as.character(ab$Count)))

if (anyNA(ab$Taxon) || any(!nzchar(ab$Taxon)) ||
    anyNA(ab$SampleID) || any(!nzchar(ab$SampleID)) ||
    anyNA(ab$Count)) {
  stop("Missing or non-numeric values detected in the abundance table.")
}

if (any(ab$Count <= 0) || any(ab$Count != floor(ab$Count))) {
  stop("Count values must be positive integers.")
}

# Confirm the expected six-level taxonomy-path structure.
n_tax_levels <- lengths(strsplit(ab$Taxon, ";", fixed = TRUE))

if (any(n_tax_levels != 6)) {
  stop(
    "The abundance table is expected to contain six-level taxonomy paths. ",
    "Rows with a different number of levels: ",
    sum(n_tax_levels != 6)
  )
}

# Retain Bacteria and Archaea, including unclassified prokaryotic paths.
# Exclude chloroplast and mitochondrial sequences.
root_taxon <- sub(";.*$", "", ab$Taxon)

is_prokaryote <- root_taxon %in% c("Bacteria", "Archaea")
is_organelle <- grepl(
  "chloroplast|mitochondri",
  ab$Taxon,
  ignore.case = TRUE
)

ab <- ab[is_prokaryote & !is_organelle, , drop = FALSE]

if (nrow(ab) == 0) {
  stop("No prokaryotic taxonomy paths remain after filtering.")
}

if (anyDuplicated(ab[, c("Taxon", "SampleID")])) {
  stop(
    "Duplicated Taxon + SampleID combinations detected. ",
    "Resolve duplicate rows before alpha-diversity analysis."
  )
}

# Exact matching between abundance table and group.txt.
ab_samples <- unique(ab$SampleID)
group_samples <- as.character(meta$SampleID)

if (!setequal(ab_samples, group_samples)) {
  stop(
    "SampleID mismatch between abundance table and group.txt.\n",
    "Only in abundance table: ",
    paste(setdiff(ab_samples, group_samples), collapse = ", "),
    "\nOnly in group.txt: ",
    paste(setdiff(group_samples, ab_samples), collapse = ", "),
    "\nThe script will not infer aliases or rename samples automatically."
  )
}

# Preserve the sample order in group.txt.
sample_ids <- group_samples
taxa_ids <- unique(ab$Taxon)

# Build taxa x samples integer count matrix.
otu <- matrix(
  0L,
  nrow = length(taxa_ids),
  ncol = length(sample_ids),
  dimnames = list(taxa_ids, sample_ids)
)

ij <- cbind(
  match(ab$Taxon, taxa_ids),
  match(ab$SampleID, sample_ids)
)

otu[ij] <- as.integer(ab$Count)
otu <- otu[rowSums(otu) > 0, , drop = FALSE]

# vegan uses samples in rows and taxa in columns.
sample_by_taxa <- t(otu)

if (any(rowSums(sample_by_taxa) == 0)) {
  stop("At least one sample has zero retained prokaryotic miTags.")
}

sample_depth <- rowSums(sample_by_taxa)
observed_taxa <- rowSums(sample_by_taxa > 0)

sample_info <- data.frame(
  SampleID = rownames(sample_by_taxa),
  Group = as.character(meta$Group[
    match(rownames(sample_by_taxa), meta$SampleID)
  ]),
  Total_miTag = as.numeric(sample_depth),
  Observed_taxa = as.integer(observed_taxa),
  stringsAsFactors = FALSE
)

sample_info$Group <- factor(sample_info$Group, levels = GROUP_ORDER)
count_list <- lapply(seq_along(sample_ids), function(i) {
  x <- otu[, sample_ids[i]]
  x <- x[x > 0]
  as.numeric(x)
})

names(count_list) <- sample_ids

# Calculate sample coverage from the same retained abundance matrix.
data_info <- as.data.frame(
  iNEXT::DataInfo(
    count_list,
    datatype = "abundance"
  )
)

if (!"Assemblage" %in% names(data_info)) {
  data_info$Assemblage <- names(count_list)
}

required_info <- c("Assemblage", "SC", "n", "S.obs")

if (!all(required_info %in% names(data_info))) {
  stop(
    "Unexpected iNEXT::DataInfo output. Found columns: ",
    paste(names(data_info), collapse = ", ")
  )
}

data_info$SampleID <- as.character(data_info$Assemblage)

sample_info <- sample_info %>%
  left_join(
    data_info %>%
      transmute(
        SampleID = as.character(SampleID),
        iNEXT_sample_size = as.numeric(n),
        iNEXT_observed_richness = as.numeric(S.obs),
        Observed_sample_coverage = as.numeric(SC)
      ),
    by = "SampleID"
  )

if (anyNA(sample_info$Observed_sample_coverage)) {
  stop("Could not match iNEXT sample-coverage estimates to all samples.")
}

C_MIN <- min(sample_info$Observed_sample_coverage, na.rm = TRUE)
N_MIN <- as.integer(min(sample_depth))

if (!is.finite(C_MIN) || C_MIN <= 0 || C_MIN >= 1) {
  stop("Invalid minimum sample coverage calculated by iNEXT: ", C_MIN)
}
estimate_inext <- function(base, level, label) {


  fit <- as.data.frame(
    iNEXT::estimateD(
      x = count_list,
      q = c(0, 1, 2),
      datatype = "abundance",
      base = base,
      level = level,
      nboot = NBOOT_INEXT,
      conf = CONF_LEVEL
    )
  )

  required_est <- c(
    "Assemblage", "Order.q",
    "qD", "qD.LCL", "qD.UCL"
  )

  if (!all(required_est %in% names(fit))) {
    stop(
      "Unexpected iNEXT::estimateD output. Found columns: ",
      paste(names(fit), collapse = ", ")
    )
  }

  fit$Assemblage <- as.character(fit$Assemblage)
  fit$Order.q <- as.numeric(as.character(fit$Order.q))

  fit_use <- fit %>%
    select(
      Assemblage,
      Order.q,
      qD,
      qD.LCL,
      qD.UCL
    )

  wide <- tidyr::pivot_wider(
    fit_use,
    id_cols = Assemblage,
    names_from = Order.q,
    values_from = c(qD, qD.LCL, qD.UCL),
    names_glue = "{.value}_q{Order.q}"
  )

  wide <- wide %>%
    rename(SampleID = Assemblage) %>%
    left_join(sample_info, by = "SampleID")

  needed_wide <- c(
    "qD_q0", "qD.LCL_q0", "qD.UCL_q0",
    "qD_q1", "qD.LCL_q1", "qD.UCL_q1",
    "qD_q2", "qD.LCL_q2", "qD.UCL_q2"
  )

  if (!all(needed_wide %in% names(wide))) {
    stop(
      "Could not find all q=0, 1, 2 estimates after reshaping iNEXT output. ",
      "Found: ", paste(names(wide), collapse = ", ")
    )
  }

  # q=0: coverage-standardized estimated richness.
  wide$Richness_q0 <- wide$qD_q0
  wide$Richness_q0_LCL <- wide$qD.LCL_q0
  wide$Richness_q0_UCL <- wide$qD.UCL_q0

  # q=1: convert exp(Shannon) back to Shannon entropy H'.
  wide$Shannon_H <- log(wide$qD_q1)
  wide$Shannon_H_LCL <- log(wide$qD.LCL_q1)
  wide$Shannon_H_UCL <- log(wide$qD.UCL_q1)

  # q=2: convert inverse Simpson to the Gini-Simpson index (1-D).
  wide$Simpson_1_minus_D <- 1 - 1 / wide$qD_q2
  wide$Simpson_LCL <- 1 - 1 / wide$qD.LCL_q2
  wide$Simpson_UCL <- 1 - 1 / wide$qD.UCL_q2

  wide$Standardization <- label
  wide$Standardized_coverage <- if (base == "coverage") level else NA_real_
  wide$Standardized_miTag_depth <- if (base == "size") level else NA_real_

  # Retain iNEXT's interpolation/rarefaction method where available.
  method_col <- names(fit)[tolower(names(fit)) == "method"]

  if (length(method_col) > 0) {
    method_df <- fit %>%
      filter(Order.q == 0) %>%
      select(Assemblage, all_of(method_col[1]))

    names(method_df) <- c("SampleID", "iNEXT_method")
    wide <- left_join(wide, method_df, by = "SampleID")
  }

  out_file <- if (base == "coverage") {
    "01_alpha_coverage_standardized_iNEXT.csv"
  } else {
    "02_alpha_size_standardized_iNEXT_sensitivity.csv"
  }

  write.csv(
    wide,
    file.path(OUT_DIR, out_file),
    row.names = FALSE
  )

  wide
}

# Refit the coverage-standardized Hill numbers.
alpha_coverage <- estimate_inext("coverage", C_MIN, "Coverage-standardized (Cmin)")

# Repeat the fixed-depth rarefaction with its original seed.
rare_results <- vector("list", N_RAREFACTIONS)
# Use a dedicated RNG stream, independent of whether iNEXT was cached.
set.seed(SEED + 1L)

for (b in seq_len(N_RAREFACTIONS)) {
  # Rows: samples; columns: taxa (vegan::rrarefy convention).
  rr <- vegan::rrarefy(sample_by_taxa, sample = N_MIN)

  # Important correction: do NOT transpose rr for estimateR().
  chao_est <- vegan::estimateR(rr)
  if (!"S.chao1" %in% rownames(chao_est) ||
      !identical(colnames(chao_est), rownames(rr))) {
    stop("Chao1 matrix dimensions/sample names are inconsistent in iteration ", b)
  }
  chao1 <- setNames(as.numeric(chao_est["S.chao1", ]), colnames(chao_est))
  shannon <- vegan::diversity(rr, index = "shannon")
  simpson <- vegan::diversity(rr, index = "simpson")
  if (any(!is.finite(chao1)) || any(!is.finite(shannon)) ||
      any(!is.finite(simpson))) {
    stop("Non-finite Chao1/Shannon/Simpson at iteration ", b,
         "; check abundance data and vegan warnings.")
  }

  rare_results[[b]] <- data.frame(
    Iteration = b, SampleID = rownames(rr),
    Chao1 = unname(chao1[rownames(rr)]),
    Shannon_H = as.numeric(shannon[rownames(rr)]),
    Simpson_1_minus_D = as.numeric(simpson[rownames(rr)]),
    stringsAsFactors = FALSE
  )
}
rare_long <- bind_rows(rare_results)
# Summarize the 999 rarefaction replicates within each biological sample.
rare_summary <- rare_long %>%
  group_by(SampleID) %>%
  summarise(
    Chao1_mean = mean(Chao1, na.rm = TRUE),
    Chao1_Rarefaction_LCL = quantile(
      Chao1, (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),
    Chao1_Rarefaction_UCL = quantile(
      Chao1, 1 - (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),

    Shannon_H_mean = mean(Shannon_H, na.rm = TRUE),
    Shannon_Rarefaction_LCL = quantile(
      Shannon_H, (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),
    Shannon_Rarefaction_UCL = quantile(
      Shannon_H, 1 - (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),

    Simpson_1_minus_D_mean = mean(Simpson_1_minus_D, na.rm = TRUE),
    Simpson_Rarefaction_LCL = quantile(
      Simpson_1_minus_D, (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),
    Simpson_Rarefaction_UCL = quantile(
      Simpson_1_minus_D, 1 - (1 - CONF_LEVEL) / 2, na.rm = TRUE, names = FALSE
    ),

    .groups = "drop"
  ) %>%
  rename(
    Chao1 = Chao1_mean,
    Shannon_H = Shannon_H_mean,
    Simpson_1_minus_D = Simpson_1_minus_D_mean
  ) %>%
  left_join(sample_info, by = "SampleID") %>%
  mutate(
    Standardization = paste0(
      "Repeated rarefaction (n = ", N_MIN, ")"
    ),
    Standardized_miTag_depth = N_MIN
  )

write.csv(
  rare_summary,
  file.path(OUT_DIR, "04_alpha_common_depth_rarefaction_Chao1_Shannon_Simpson.csv"),
  row.names = FALSE
)

make_alpha_long <- function(dat, metric_columns) {

  out <- lapply(names(metric_columns), function(metric_name) {

    value_col <- metric_columns[[metric_name]]

    data.frame(
      SampleID = dat$SampleID,
      Group = as.character(dat$Group),
      Metric = metric_name,
      Value = as.numeric(dat[[value_col]]),
      stringsAsFactors = FALSE
    )
  })

  bind_rows(out)
}

coverage_long <- make_alpha_long(
  alpha_coverage,
  c(
    "Richness (q = 0)" = "Richness_q0",
    "Shannon (H')" = "Shannon_H",
    "Simpson (1-D)" = "Simpson_1_minus_D"
  )
)

size_long <- make_alpha_long(
  rare_summary,
  c(
    "Chao1" = "Chao1",
    "Shannon (H')" = "Shannon_H",
    "Simpson (1-D)" = "Simpson_1_minus_D"
  )
)

# Kruskal-Wallis epsilon-squared effect size.
epsilon_squared <- function(dat) {

  dat$Group <- droplevels(factor(dat$Group))

  k <- nlevels(dat$Group)
  n <- nrow(dat)

  if (k < 2 || n <= k) {
    return(NA_real_)
  }

  H <- as.numeric(
    kruskal.test(Value ~ Group, data = dat)$statistic
  )

  max(0, (H - k + 1) / (n - k))
}

# Bootstrap percentile CI for a statistic.
bootstrap_ci <- function(x, statistic_function, B = B_EFFECT) {

  x <- as.numeric(x)
  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(c(NA_real_, NA_real_))
  }

  boot_values <- replicate(
    B,
    statistic_function(
      sample(x, size = length(x), replace = TRUE)
    )
  )

  as.numeric(
    quantile(
      boot_values,
      probs = c((1 - CONF_LEVEL) / 2, 1 - (1 - CONF_LEVEL) / 2),
      na.rm = TRUE,
      names = FALSE
    )
  )
}

# Dunn's multiple-comparison test with tie correction.
dunn_test_manual <- function(dat, group_levels) {

  dat$Group <- factor(dat$Group, levels = group_levels)
  dat$Group <- droplevels(dat$Group)

  groups <- levels(dat$Group)
  N <- nrow(dat)

  if (length(groups) < 2 || N < 3) {
    return(data.frame())
  }

  ranks <- rank(dat$Value, ties.method = "average")

  tie_sizes <- as.numeric(table(dat$Value))
  tie_correction <- 1 -
    sum(tie_sizes^3 - tie_sizes) / (N^3 - N)

  variance_base <- (N * (N + 1) / 12) * tie_correction

  pairs <- combn(groups, 2, simplify = FALSE)

  result <- lapply(pairs, function(pair) {

    g1 <- pair[1]
    g2 <- pair[2]

    idx1 <- dat$Group == g1
    idx2 <- dat$Group == g2

    n1 <- sum(idx1)
    n2 <- sum(idx2)

    mean_rank_1 <- mean(ranks[idx1])
    mean_rank_2 <- mean(ranks[idx2])

    denominator <- sqrt(
      variance_base * (1 / n1 + 1 / n2)
    )

    if (!is.finite(denominator) || denominator <= 0) {
      z_value <- NA_real_
      p_value <- NA_real_
    } else {
      z_value <- (mean_rank_1 - mean_rank_2) / denominator
      p_value <- 2 * pnorm(-abs(z_value))
    }

    data.frame(
      Group1 = g1,
      Group2 = g2,
      N1 = n1,
      N2 = n2,
      Z = z_value,
      P_unadjusted = p_value,
      stringsAsFactors = FALSE
    )
  })

  result <- bind_rows(result)
  result$P_BH <- p.adjust(result$P_unadjusted, method = "BH")

  result
}

# Cliff's delta: positive values mean Group1 tends to have higher values.
cliffs_delta <- function(x, y) {

  differences <- outer(
    as.numeric(x),
    as.numeric(y),
    FUN = "-"
  )

  (sum(differences > 0) - sum(differences < 0)) /
    length(differences)
}

cliffs_magnitude <- function(delta) {

  a <- abs(delta)

  if (!is.finite(a)) {
    return(NA_character_)
  } else if (a < 0.147) {
    return("Negligible")
  } else if (a < 0.33) {
    return("Small")
  } else if (a < 0.474) {
    return("Medium")
  } else {
    return("Large")
  }
}

# Bootstrap epsilon-squared by resampling within each region.
bootstrap_epsilon_ci <- function(dat, group_levels) {

  boot_values <- replicate(B_EFFECT, {

    split_dat <- split(dat, dat$Group)

    boot_dat <- bind_rows(
      lapply(split_dat, function(dd) {
        ii <- sample.int(
          nrow(dd),
          size = nrow(dd),
          replace = TRUE
        )
        dd[ii, , drop = FALSE]
      })
    )

    boot_dat$Group <- factor(
      boot_dat$Group,
      levels = group_levels
    )

    tryCatch(
      epsilon_squared(boot_dat),
      error = function(e) NA_real_
    )
  })

  as.numeric(
    quantile(
      boot_values,
      probs = c((1 - CONF_LEVEL) / 2, 1 - (1 - CONF_LEVEL) / 2),
      na.rm = TRUE,
      names = FALSE
    )
  )
}

analyse_alpha <- function(long_data, analysis_tag) {

  metric_levels <- unique(long_data$Metric)

  long_data$Group <- factor(
    long_data$Group,
    levels = GROUP_ORDER
  )

  summary_rows <- list()
  global_rows <- list()
  pairwise_rows <- list()

  for (metric_name in metric_levels) {


    dat <- long_data %>%
      filter(Metric == metric_name) %>%
      filter(is.finite(Value))

    dat$Group <- droplevels(
      factor(dat$Group, levels = GROUP_ORDER)
    )

    group_levels <- levels(dat$Group)

    # 10.1 Descriptive statistics and bootstrap CI for group medians.
    for (g in group_levels) {

      x <- dat$Value[dat$Group == g]

      med_ci <- bootstrap_ci(
        x,
        statistic_function = median,
        B = B_EFFECT
      )

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        Analysis = analysis_tag,
        Metric = metric_name,
        Group = g,
        n = length(x),
        Mean = mean(x, na.rm = TRUE),
        SD = sd(x, na.rm = TRUE),
        Median = median(x, na.rm = TRUE),
        Q1 = unname(quantile(x, 0.25, na.rm = TRUE)),
        Q3 = unname(quantile(x, 0.75, na.rm = TRUE)),
        Median_CI_LCL = med_ci[1],
        Median_CI_UCL = med_ci[2],
        stringsAsFactors = FALSE
      )
    }

    # 10.2 Global Kruskal-Wallis test.
    kw <- kruskal.test(Value ~ Group, data = dat)

    eps <- epsilon_squared(dat)
    eps_ci <- bootstrap_epsilon_ci(dat, group_levels)

    global_rows[[length(global_rows) + 1]] <- data.frame(
      Analysis = analysis_tag,
      Metric = metric_name,
      N_total = nrow(dat),
      Number_of_groups = length(group_levels),
      KW_chisq = as.numeric(kw$statistic),
      df = as.numeric(kw$parameter),
      P = as.numeric(kw$p.value),
      Epsilon_squared = eps,
      Epsilon_squared_CI_LCL = eps_ci[1],
      Epsilon_squared_CI_UCL = eps_ci[2],
      stringsAsFactors = FALSE
    )

    # 10.3 Dunn post-hoc test with BH correction.
    dunn <- dunn_test_manual(dat, group_levels)

    if (nrow(dunn) > 0) {

      for (j in seq_len(nrow(dunn))) {

        g1 <- dunn$Group1[j]
        g2 <- dunn$Group2[j]

        x <- dat$Value[dat$Group == g1]
        y <- dat$Value[dat$Group == g2]

        delta <- cliffs_delta(x, y)

        # Bootstrap CI for Cliff's delta, resampling biological samples
        # independently within each of the two geographic groups.
        delta_boot <- replicate(B_EFFECT, {

          xb <- sample(x, size = length(x), replace = TRUE)
          yb <- sample(y, size = length(y), replace = TRUE)

          cliffs_delta(xb, yb)
        })

        delta_ci <- as.numeric(
          quantile(
            delta_boot,
            probs = c((1 - CONF_LEVEL) / 2, 1 - (1 - CONF_LEVEL) / 2),
            na.rm = TRUE,
            names = FALSE
          )
        )

        pairwise_rows[[length(pairwise_rows) + 1]] <- data.frame(
          Analysis = analysis_tag,
          Metric = metric_name,
          Group1 = g1,
          Group2 = g2,
          N1 = dunn$N1[j],
          N2 = dunn$N2[j],
          Dunn_Z = dunn$Z[j],
          Dunn_P = dunn$P_unadjusted[j],
          Dunn_P_BH = dunn$P_BH[j],
          Cliffs_delta = delta,
          Cliffs_delta_CI_LCL = delta_ci[1],
          Cliffs_delta_CI_UCL = delta_ci[2],
          Cliffs_delta_magnitude = cliffs_magnitude(delta),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  group_summary <- bind_rows(summary_rows)
  global_stats <- bind_rows(global_rows)
  pairwise_stats <- bind_rows(pairwise_rows)

  # Correct the three global tests across the three alpha metrics.
  global_stats$P_BH_across_metrics <- p.adjust(
    global_stats$P,
    method = "BH"
  )

  write.csv(
    group_summary,
    file.path(
      OUT_DIR,
      paste0("05_group_summary_", analysis_tag, ".csv")
    ),
    row.names = FALSE
  )

  write.csv(
    global_stats,
    file.path(
      OUT_DIR,
      paste0("06_global_Kruskal_Wallis_", analysis_tag, ".csv")
    ),
    row.names = FALSE
  )

  write.csv(
    pairwise_stats,
    file.path(
      OUT_DIR,
      paste0("07_pairwise_Dunn_BH_Cliffs_delta_", analysis_tag, ".csv")
    ),
    row.names = FALSE
  )

  list(
    group_summary = group_summary,
    global_stats = global_stats,
    pairwise_stats = pairwise_stats
  )
}

stats_coverage <- analyse_alpha(
  coverage_long,
  analysis_tag = "coverage"
)

stats_rarefaction <- analyse_alpha(
  size_long,
  analysis_tag = "rarefaction"
)
