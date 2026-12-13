#!/usr/bin/env Rscript

CFG <- list(perm = 9999L, reps = 1000L, seed = 20261117L,
            group = "data/iCAMP/group.txt", mapping = "data/indicator_MAGs/station_mapping.txt")
OUT <- "results/indicator_MAGs"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

write_csv <- function(dat, fn) {
  utils::write.csv(dat, file.path(OUT, fn), row.names = FALSE, na = "")
}
read_tsv <- function(path) {
  utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                    quote = "", comment.char = "", fileEncoding = "UTF-8")
}
# Read CoverM outputs directly from the existing coverM_out directory.
# No ZIP archive, unz() connection, or extraction is used.

# Read the shared CoverM abundances and the genome breadth matrix.
coverm_read <- function(filename) {
  folder <- if (filename == "02_MAG_relative_abundance_percent.tsv") "iCAMP" else "indicator_MAGs"
  read_tsv(file.path("data", folder, filename))
}
read_mag_matrix <- function(filename) {
  dat <- coverm_read(filename)
  if (!identical(names(dat)[1], "MAG_ID")) stop(filename, " must start with MAG_ID")
  ids <- trimws(as.character(dat[[1]]))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Invalid/duplicated MAG IDs in ", filename)
  }
  if (ncol(dat) < 2) stop("No sample columns in ", filename)
  raw <- as.matrix(dat[, -1, drop = FALSE])
  if (anyNA(suppressWarnings(as.numeric(raw)))) stop("Non-numeric values in ", filename)
  mat <- matrix(as.numeric(raw), nrow = nrow(raw), ncol = ncol(raw),
                dimnames = list(ids, colnames(raw)))
  if (any(!is.finite(mat)) || any(mat < 0)) stop("NA/nonfinite/negative data in ", filename)
  mat
}
A_all <- read_mag_matrix("02_MAG_relative_abundance_percent.tsv")
B_all <- read_mag_matrix("04_MAG_covered_fraction.tsv")

stopifnot(identical(dimnames(A_all), dimnames(B_all)))

G <- read_tsv(CFG$group)
M <- read_tsv(CFG$mapping)
if (!all(c("SampleID", "Group") %in% names(G))) {
  stop("Group table needs columns SampleID and Group")
}
if (!all(c("raw_station", "mapping_station") %in% names(M))) {
  stop("Mapping table needs columns raw_station and mapping_station")
}
G$SampleID <- trimws(G$SampleID)
G$Group <- trimws(G$Group)
M$raw_station <- trimws(M$raw_station)
M$mapping_station <- trimws(M$mapping_station)
if (anyDuplicated(G$SampleID) || anyDuplicated(M$raw_station)) {
  stop("Duplicate sample IDs in group or mapping table")
}
normalise_id <- function(x) gsub("-", "_", trimws(x), fixed = TRUE)
G$key <- normalise_id(G$SampleID)
if (anyDuplicated(G$key)) stop("Group IDs collide after normalising hyphens")
map_key <- normalise_id(M$mapping_station)
# The CCS mapping table uses C4_04, etc.; group IDs use C4_04_0m.
map_key <- ifelse(map_key %in% G$key, map_key,
                  ifelse(paste0(map_key, "_0m") %in% G$key,
                         paste0(map_key, "_0m"), map_key))
M$Resolved_group_sample_id <- G$SampleID[match(map_key, G$key)]
if (anyNA(M$Resolved_group_sample_id)) {
  stop("Mapping IDs cannot be resolved to group table: ",
       paste(M$raw_station[is.na(M$Resolved_group_sample_id)], collapse = ", "))
}
if (anyDuplicated(M$Resolved_group_sample_id)) stop("Mapping is not one-to-one")
if (!setequal(M$raw_station, colnames(A_all)) || !setequal(M$Resolved_group_sample_id, G$SampleID)) {
  stop("The 30 CoverM samples and 30 group sample IDs are not a one-to-one match")
}
ix <- match(colnames(A_all), M$raw_station)
S <- data.frame(CoverM_SampleID = colnames(A_all),
                Mapping_station_as_supplied = M$mapping_station[ix],
                SampleID = M$Resolved_group_sample_id[ix],
                Region = G$Group[match(M$Resolved_group_sample_id[ix], G$SampleID)],
                stringsAsFactors = FALSE)
if (anyNA(S$Region)) stop("Missing region after sample mapping")
levels5 <- c("CCS", "Ross_Sea", "Dumont_d'Urville_Sea",
             "Amundsen_Sea", "Bellingshausen")
if (!setequal(unique(S$Region), levels5)) {
  stop("Unexpected region names. Found: ", paste(unique(S$Region), collapse = "; "))
}
colnames(A_all) <- colnames(B_all) <- S$SampleID
region <- S$Region
names(region) <- S$SampleID
MIN_ABUND_PCT <- 0.01
MIN_N <- 3L
n001 <- rowSums(A_all >= MIN_ABUND_PCT)
keep <- n001 >= MIN_N
if (sum(keep) != 228L) {
  stop("Input mismatch: filter should yield 228 MAGs, but yielded ", sum(keep),
       ". Please verify relative_abundance is in percent (not fraction).")
}
A <- A_all[keep, , drop = FALSE]
B <- B_all[keep, , drop = FALSE]
MAGs <- rownames(A)
COMM <- t(A)  # labdsv requires samples x MAGs
if (!identical(rownames(COMM), S$SampleID)) stop("Sample order error")
run_indval <- function(comm, group, all_levels, nperm, seed) {
  if (length(group) != nrow(comm)) stop("Group/sample count mismatch")
  gf <- factor(as.character(group), levels = all_levels)
  if (anyNA(gf) || any(table(gf) == 0)) stop("Missing group in IndVal test")
  if (is.null(colnames(comm)) || anyDuplicated(colnames(comm))) stop("MAG column issue")
  if (any(comm < 0) || any(!is.finite(comm))) stop("Invalid community matrix")
  active <- colSums(comm > 0) > 0
  names_all <- colnames(comm)
  ans <- data.frame(MAG_ID = names_all,
                    Assigned_group = rep("Absent_in_all_samples", ncol(comm)),
                    IndVal = numeric(ncol(comm)),
                    P_value = rep(1, ncol(comm)),
                    BH_q = numeric(ncol(comm)),
                    Specificity = numeric(ncol(comm)),
                    Fidelity = numeric(ncol(comm)),
                    CCS_IndVal = numeric(ncol(comm)),
                    CCS_Specificity = numeric(ncol(comm)),
                    CCS_Fidelity = numeric(ncol(comm)),
                    stringsAsFactors = FALSE)
  if (any(active)) {
    set.seed(seed)
    # Numeric codes explicitly match all_levels, avoiding factor reorder issues.
    ind <- labdsv::indval(comm[, active, drop = FALSE],
                          clustering = as.integer(gf), numitr = as.integer(nperm))
    cls <- as.integer(ind$maxcls)
    na <- sum(active)
    if (length(cls) != na || anyNA(cls) ||
        any(cls < 1L | cls > length(all_levels))) stop("Unexpected labdsv maxcls")
    aa <- as.matrix(ind$relabu) # MAG x group: specificity
    ff <- as.matrix(ind$relfrq) # MAG x group: fidelity
    if (nrow(aa) != na || ncol(aa) != length(all_levels) ||
        nrow(ff) != na || ncol(ff) != length(all_levels)) {
      stop("Unexpected labdsv relabu/relfrq dimensions")
    }
    id <- which(active)
    group_ix <- cbind(seq_len(na), cls)
    cc <- match("CCS", all_levels)
    ans$Assigned_group[id] <- all_levels[cls]
    ans$IndVal[id] <- as.numeric(ind$indcls)
    ans$P_value[id] <- as.numeric(ind$pval)
    ans$Specificity[id] <- aa[group_ix]
    ans$Fidelity[id] <- ff[group_ix]
    if (!is.na(cc)) {
      ans$CCS_IndVal[id] <- as.numeric(aa[, cc] * ff[, cc])
      ans$CCS_Specificity[id] <- as.numeric(aa[, cc])
      ans$CCS_Fidelity[id] <- as.numeric(ff[, cc])
    }
    if (max(abs(ans$IndVal[id] - ans$Specificity[id] * ans$Fidelity[id])) > 1e-5) {
      stop("IndVal does not match Specificity * Fidelity")
    }
  }
  # Importantly, adjust ACROSS ALL 228 eligible MAGs, before selecting CCS.
  ans$BH_q <- p.adjust(ans$P_value, method = "BH")
  ans$Pass_threshold <- with(ans, Assigned_group == "CCS" &
                             IndVal > 0.5 & BH_q < 0.05)
  ans[order(ans$P_value, -ans$IndVal, ans$MAG_ID), , drop = FALSE]
}

binary_group <- ifelse(region == "CCS", "CCS", "ALL_OTHERS")
main <- run_indval(COMM, binary_group, c("CCS", "ALL_OTHERS"),
                   CFG$perm, CFG$seed)
five <- run_indval(COMM, region, levels5, CFG$perm, CFG$seed + 1L)
write_csv(main, "01_IndVal_CCS_vs_ALL_OTHERS_all_228.csv")
write_csv(main[main$Pass_threshold, , drop = FALSE],
          "01_CCS_indicator_MAGs_BH_FDR_IndVal_filtered.csv")
write_csv(five, "01_IndVal_five_regions_all_228.csv")
indval_components <- function(comm, grp, group_levels) {
  k <- length(group_levels)
  p <- ncol(comm)
  avg <- matrix(0, nrow = k, ncol = p)
  prev <- matrix(0, nrow = k, ncol = p)
  for (j in seq_len(k)) {
    ij <- which(grp == group_levels[j])
    if (length(ij) == 0) stop("Empty balanced group")
    y <- comm[ij, , drop = FALSE]
    avg[j, ] <- colMeans(y)
    prev[j, ] <- colMeans(y > 0) # labdsv fidelity uses abundance >0
  }
  total <- colSums(avg)
  denom <- ifelse(total > 0, total, 1)
  spec <- sweep(avg, 2, denom, "/")
  spec[, total == 0] <- 0
  iv <- spec * prev
  idx <- max.col(t(iv), ties.method = "first")
  idx[total == 0] <- NA_integer_
  list(assigned = idx, ccs_iv = as.numeric(iv[match("CCS", group_levels), ]))
}

# Sanity check formula against the labdsv output on the main unbalanced data.
check_iv <- indval_components(COMM, binary_group, c("CCS", "ALL_OTHERS"))
chk <- main$CCS_IndVal[match(colnames(COMM), main$MAG_ID)]
if (max(abs(check_iv$ccs_iv - chk)) > 1e-5) {
  stop("Internal check failed: custom IndVal formula disagrees with labdsv")
}

balance_summary <- function(direction, ccs_iv, mag_names, prefix) {
  q025 <- apply(ccs_iv, 2, stats::quantile, probs = 0.025, names = FALSE)
  q975 <- apply(ccs_iv, 2, stats::quantile, probs = 0.975, names = FALSE)
  ans <- data.frame(MAG_ID = mag_names,
                    CCS_assignment_frequency = colMeans(direction),
                    CCS_IndVal_gt_0.5_frequency = colMeans(ccs_iv > 0.5),
                    CCS_assigned_AND_IndVal_gt_0.5_frequency =
                      colMeans(direction & ccs_iv > 0.5),
                    CCS_IndVal_median = apply(ccs_iv, 2, median),
                    CCS_IndVal_q025 = q025,
                    CCS_IndVal_q975 = q975,
                    Resampling_repetitions = nrow(ccs_iv),
                    stringsAsFactors = FALSE)
  names(ans)[-1] <- paste0(prefix, names(ans)[-1])
  ans
}

set.seed(CFG$seed + 100L)
N <- CFG$reps
P <- ncol(COMM)
other_groups <- setdiff(levels5, "CCS")
ccs_ix <- which(region == "CCS")
other_ix <- which(region != "CCS")
if (length(ccs_ix) != 7L || length(other_ix) != 23L) {
  stop("Expected CCS n=7 and ALL_OTHERS n=23")
}
bin_direction <- matrix(FALSE, nrow = N, ncol = P)
bin_ccs_iv <- matrix(0, nrow = N, ncol = P)
five_direction <- matrix(FALSE, nrow = N, ncol = P)
five_ccs_iv <- matrix(0, nrow = N, ncol = P)
for (b in seq_len(N)) {
  # Binary n=7 vs n=7, at least one non-CCS sample from each region.
  chosen <- vapply(other_groups, function(r) sample(which(region == r), 1L),
                   integer(1))
  chosen <- c(chosen, sample(setdiff(other_ix, chosen), 7L - length(chosen)))
  idx <- c(ccs_ix, chosen)
  res <- indval_components(COMM[idx, , drop = FALSE], binary_group[idx],
                           c("CCS", "ALL_OTHERS"))
  bin_direction[b, ] <- !is.na(res$assigned) & res$assigned == 1L
  bin_ccs_iv[b, ] <- res$ccs_iv

  # Five regions, 3 per region (Bellingshausen n=3 is the bottleneck).
  i5 <- unlist(lapply(levels5, function(r) sample(which(region == r), 3L)),
               use.names = FALSE)
  res5 <- indval_components(COMM[i5, , drop = FALSE], region[i5], levels5)
  five_direction[b, ] <- !is.na(res5$assigned) & res5$assigned == 1L
  five_ccs_iv[b, ] <- res5$ccs_iv
}
BIN_BAL <- balance_summary(bin_direction, bin_ccs_iv, colnames(COMM), "Binary_")
FIVE_BAL <- balance_summary(five_direction, five_ccs_iv, colnames(COMM), "FiveRegion_")
write_csv(BIN_BAL, "02_balance_binary_7v7_summary.csv")
write_csv(FIVE_BAL, "02_balance_five_regions_3each_summary.csv")
sample_assigned_sum <- colSums(A_all)
A_map_all <- sweep(A_all, 2, ifelse(sample_assigned_sum > 0,
                                    sample_assigned_sum, 1), "/") * 100
A_map_all[, sample_assigned_sum == 0] <- 0
A_map <- A_map_all[keep, , drop = FALSE]
map_ind <- run_indval(t(A_map), binary_group, c("CCS", "ALL_OTHERS"),
                      CFG$perm, CFG$seed + 2L)
write_csv(map_ind, "03_sensitivity_mapped_only_CCS_IndVal_all_228.csv")
# CoverM itself already used 10% breadth. This conservatively masks abundances
# with less than 50% genome breadth; no remapping, no attempt to re-estimate reads.
A_b50 <- A
A_b50[B < 0.50] <- 0
b50_ind <- run_indval(t(A_b50), binary_group, c("CCS", "ALL_OTHERS"),
                      CFG$perm, CFG$seed + 3L)
write_csv(b50_ind, "03_sensitivity_breadth50_CCS_IndVal_all_228.csv")
A_001 <- A
A_001[A_001 < MIN_ABUND_PCT] <- 0
presence001 <- run_indval(t(A_001), binary_group,
                          c("CCS", "ALL_OTHERS"), CFG$perm, CFG$seed + 4L)
write_csv(presence001, "03_sensitivity_prevalence001_CCS_IndVal_all_228.csv")

# Each leave-one-out analysis retests the SAME 228 eligible MAGs (no
# re-filtering), permutes the remaining 29 samples 9999 times, and recomputes
# BH adjustment across all 228 MAGs. This is a stability diagnostic using the
# SAME study samples, not independent out-of-study validation.
ccs_ids <- S$SampleID[region == "CCS"]
loco_parts <- vector("list", length(ccs_ids))
for (i in seq_along(ccs_ids)) {
  held_out <- ccs_ids[i]
  keep_rows <- rownames(COMM) != held_out
  stopifnot(sum(keep_rows) == 29L,
            sum(binary_group[keep_rows] == "CCS") == 6L)
  z <- run_indval(COMM[keep_rows, , drop = FALSE],
                  binary_group[keep_rows], c("CCS", "ALL_OTHERS"),
                  CFG$perm, CFG$seed + 200L + i)
  loco_parts[[i]] <- data.frame(
    Held_out_CCS_sample = held_out,
    MAG_ID = z$MAG_ID,
    Assigned_group = z$Assigned_group,
    IndVal = z$IndVal,
    P_value = z$P_value,
    BH_q = z$BH_q,
    CCS_Specificity = z$CCS_Specificity,
    CCS_Fidelity = z$CCS_Fidelity,
    Pass_threshold = z$Pass_threshold,
    stringsAsFactors = FALSE)
}
loco_long <- do.call(rbind, loco_parts)
write_csv(loco_long, "02_leave_one_CCS_out_all_MAG_tests.csv")
# Construct an explicit MAG-order matrix; do not rely on original test sorting.
loco_ccs <- loco_iv <- loco_significant <- matrix(NA, nrow = length(ccs_ids),
                                                 ncol = length(MAGs),
                                                 dimnames = list(ccs_ids, MAGs))
for (i in seq_along(ccs_ids)) {
  zi <- loco_parts[[i]][match(MAGs, loco_parts[[i]]$MAG_ID), ]
  if (anyNA(zi$MAG_ID)) stop("Cannot match all 228 MAG IDs in leave-one-out analysis")
  loco_ccs[i, ] <- zi$Assigned_group == "CCS"
  loco_iv[i, ] <- zi$CCS_Fidelity * zi$CCS_Specificity
  loco_significant[i, ] <- zi$Pass_threshold
}
loco_summary <- data.frame(
  MAG_ID = MAGs,
  LOCO_N_tests = length(ccs_ids),
  LOCO_CCS_assignment_frequency = colMeans(loco_ccs),
  LOCO_CCS_IndVal_gt_0.5_frequency = colMeans(loco_iv > 0.5),
  LOCO_CCS_assigned_and_IndVal_gt_0.5_frequency =
    colMeans(loco_ccs & loco_iv > 0.5),
  LOCO_FDR_significant_CCS_indicator_frequency = colMeans(loco_significant),
  LOCO_CCS_IndVal_min = apply(loco_iv, 2, min),
  LOCO_CCS_IndVal_median = apply(loco_iv, 2, median),
  LOCO_CCS_IndVal_max = apply(loco_iv, 2, max),
  stringsAsFactors = FALSE)
write_csv(loco_summary, "02_leave_one_CCS_out_summary_all_228.csv")

ordered <- main$MAG_ID
pick <- function(tab, field) tab[[field]][match(ordered, tab$MAG_ID)]
all_evidence <- main
all_evidence$Five_region_assigned <- pick(five, "Assigned_group")
all_evidence$Five_region_IndVal <- pick(five, "IndVal")
all_evidence$Five_region_BH_q <- pick(five, "BH_q")
all_evidence$MappedOnly_assigned <- pick(map_ind, "Assigned_group")
all_evidence$MappedOnly_IndVal <- pick(map_ind, "IndVal")
all_evidence$MappedOnly_BH_q <- pick(map_ind, "BH_q")
all_evidence$MappedOnly_CCS_pass <- pick(map_ind, "Pass_threshold")
all_evidence$Breadth50_assigned <- pick(b50_ind, "Assigned_group")
all_evidence$Breadth50_IndVal <- pick(b50_ind, "IndVal")
all_evidence$Breadth50_BH_q <- pick(b50_ind, "BH_q")
all_evidence$Breadth50_CCS_pass <- pick(b50_ind, "Pass_threshold")
all_evidence$Prevalence001_assigned <- pick(presence001, "Assigned_group")
all_evidence$Prevalence001_IndVal <- pick(presence001, "IndVal")
all_evidence$Prevalence001_BH_q <- pick(presence001, "BH_q")
all_evidence$Prevalence001_CCS_pass <- pick(presence001, "Pass_threshold")
all_evidence$Five_region_CCS_pass <- pick(five, "Pass_threshold")
for (v in names(BIN_BAL)[-1]) all_evidence[[v]] <- pick(BIN_BAL, v)
for (v in names(FIVE_BAL)[-1]) all_evidence[[v]] <- pick(FIVE_BAL, v)
for (field in names(loco_summary)[-1L]) all_evidence[[field]] <- pick(loco_summary, field)
all_evidence$Robust_three_original_sensitivity_tests <- with(all_evidence,
  Pass_threshold & Five_region_CCS_pass & MappedOnly_CCS_pass & Breadth50_CCS_pass)
all_evidence$FiveRegion_balance_frequency_ge_0.95 <-
  all_evidence$FiveRegion_CCS_assigned_AND_IndVal_gt_0.5_frequency >= 0.95
all_evidence$LOCO_all_7_retain_CCS_IndVal_gt_0.5 <-
  all_evidence$LOCO_CCS_assigned_and_IndVal_gt_0.5_frequency == 1
all_evidence$LOCO_all_7_FDR_pass <-
  all_evidence$LOCO_FDR_significant_CCS_indicator_frequency == 1

write_csv(all_evidence, "05_ALL_228_MAGs_main_plus_sensitivity.csv")
final <- all_evidence[with(all_evidence, Robust_three_original_sensitivity_tests &
                            FiveRegion_balance_frequency_ge_0.95), , drop = FALSE]
write_csv(final, "CCS_indicator_MAGs_final_102.csv")
