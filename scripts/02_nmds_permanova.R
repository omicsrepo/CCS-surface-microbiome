#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(vegan))
ABUND_FILE <- "data/abu_16s.txt"
GROUP_FILE <- "data/iCAMP/group.txt"
OUT_DIR <- "results/nmds_permanova"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PERM <- 9999
SEED <- 20261116
EXCLUDE_SAMPLES <- c("")
WITHIN_SOURCE_STUDIES <- c("ACE2", "A_UW")

set.seed(SEED)
read_tsv <- function(path) {

  if (!file.exists(path)) {
    stop("File not found: ", path)
  }

  x <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    fileEncoding = "UTF-8-BOM"
  )

  names(x) <- trimws(names(x))
  x
}

abund_df <- read_tsv(ABUND_FILE)
meta <- read_tsv(GROUP_FILE)

if (!all(c("SampleID", "Group") %in% names(meta))) {
  stop("group.txt must contain SampleID and Group columns.")
}

if (ncol(abund_df) < 3) {
  stop("Abundance file must contain taxa and sample columns.")
}

# First column contains full taxonomy paths
taxa <- trimws(as.character(abund_df[[1]]))
sample_names <- names(abund_df)[-1]

if (anyNA(taxa) || any(taxa == "")) {
  stop("Empty taxonomy paths found.")
}

if (anyDuplicated(sample_names)) {
  stop("Duplicated sample names in abundance table.")
}

# Convert abundances to numeric matrix
raw_values <- as.matrix(abund_df[, -1, drop = FALSE])

abund <- matrix(
  suppressWarnings(as.numeric(raw_values)),
  nrow = nrow(raw_values),
  ncol = ncol(raw_values),
  dimnames = list(taxa, sample_names)
)

if (anyNA(abund)) {
  bad <- which(is.na(abund), arr.ind = TRUE)[1, ]
  stop(
    "Invalid abundance at taxon: ",
    taxa[bad[1]],
    " | sample: ",
    sample_names[bad[2]],
    "\nCheck whether the TSV file has missing tabs."
  )
}

if (any(abund < 0)) {
  stop("Negative abundance values found.")
}

# Keep Bacteria and Archaea, including uncultured taxa.
# Exclude organellar sequences if still present.

is_prok <- grepl(
  "^(Bacteria|Archaea)(;|$)",
  taxa
)

is_organelle <- grepl(
  "chloroplast|mitochondri",
  taxa,
  ignore.case = TRUE
)

keep <- is_prok & !is_organelle

abund <- abund[keep, , drop = FALSE]
taxa <- taxa[keep]

# Combine exact duplicate taxonomy paths only.
# Different uncultured lineages remain independent.

if (anyDuplicated(taxa)) {
  abund <- rowsum(
    abund,
    group = taxa,
    reorder = FALSE
  )
}

# Convert taxa x samples to samples x taxa
comm <- t(abund)

# Remove taxa absent from all samples
comm <- comm[, colSums(comm) > 0, drop = FALSE]

# Apply the configured sample exclusions.
excluded_now <- intersect(rownames(comm), EXCLUDE_SAMPLES)
if (length(excluded_now) > 0) {
  comm <- comm[!(rownames(comm) %in% EXCLUDE_SAMPLES), , drop = FALSE]
}


meta$SampleID <- trimws(as.character(meta$SampleID))
meta$Group <- trimws(as.character(meta$Group))

if (anyDuplicated(meta$SampleID)) {
  stop("Duplicated SampleID in group.txt.")
}

missing_meta <- setdiff(rownames(comm), meta$SampleID)
if (length(missing_meta) > 0) {
  stop(
    "Some samples have no matching Group: ",
    paste(missing_meta, collapse = ", "),
    "\nCheck 00_sample_matching_report.txt"
  )
}

meta <- meta[
  match(rownames(comm), meta$SampleID),
  ,
  drop = FALSE
]

if (anyNA(meta$Group) || any(meta$Group == "")) {
  stop("Missing Group values found.")
}

meta$Group <- factor(meta$Group)
rownames(meta) <- meta$SampleID

if (!identical(rownames(comm), meta$SampleID)) {
  stop("Sample order mismatch.")
}

infer_prefix <- function(id) {
  if (grepl("^ACE2[_-]", id, ignore.case = TRUE)) return("ACE2")
  if (grepl("^UW[0-9]", id, ignore.case = TRUE)) return("UW")
  if (grepl("^C[0-9][_-]", id, ignore.case = TRUE)) return("CCS_series")
  if (grepl("^A[0-9][_-]", id, ignore.case = TRUE)) return("A_series")
  return("Other")
}

meta$SourcePrefix <- vapply(meta$SampleID, infer_prefix, character(1))

study_column_provided <- "SourceStudy" %in% names(meta)
if (study_column_provided) {
  study_values <- trimws(as.character(meta$SourceStudy))
  if (anyNA(study_values) || any(!nzchar(study_values))) {
    stop("SourceStudy column contains missing/empty values.")
  }
} else {
  study_values <- meta$SourcePrefix
}

# User-confirmed provenance: all A-series and UW samples belong to the SAME study.
# Respect any other explicit study labels if supplied.
study_values[study_values %in% c("A_series", "UW")] <- "A_UW"
meta$SourceStudy <- factor(study_values)
group_n <- table(meta$Group)
if (length(group_n) < 2) {
  stop("At least two groups are required.")
}

if (any(group_n < 2)) {
  stop(
    "PERMDISP requires at least 2 samples in each group.\n",
    "Groups with fewer than 2 samples: ",
    paste(names(group_n)[group_n < 2], collapse = ", ")
  )
}

sample_totals <- rowSums(comm)

if (any(sample_totals <= 0)) {
  stop(
    "Samples with zero retained abundance: ",
    paste(
      rownames(comm)[sample_totals <= 0],
      collapse = ", "
    )
  )
}

rel <- sweep(comm, 1, sample_totals, "/")

bray <- vegdist(rel, method = "bray")

write.csv(
  as.matrix(bray),
  file.path(OUT_DIR, "01_BrayCurtis_distance.csv")
)

set.seed(SEED)

nmds <- metaMDS(
  bray,
  k = 2,
  trymax = 200,
  maxit = 500,
  trace = FALSE
)

stress <- nmds$stress

site_scores <- as.data.frame(
  scores(nmds, display = "sites")
)

site_scores$SampleID <- rownames(site_scores)

nmds_df <- merge(
  meta,
  site_scores,
  by = "SampleID",
  sort = FALSE
)

nmds_df <- nmds_df[
  match(rownames(rel), nmds_df$SampleID),
  ,
  drop = FALSE
]

write.csv(
  nmds_df,
  file.path(OUT_DIR, "02_NMDS_coordinates.csv"),
  row.names = FALSE
)

writeLines(
  sprintf("NMDS stress = %.6f", stress),
  file.path(OUT_DIR, "02_NMDS_stress.txt")
)

if (stress >= 0.20) {
  warning(
    "NMDS stress >= 0.20. ",
    "The two-dimensional ordination needs cautious interpretation."
  )
}

set.seed(SEED + 1)

permanova <- adonis2(
  bray ~ Group,
  data = meta,
  permutations = PERM,
  by = NULL
)

permanova_df <- data.frame(
  Term = rownames(permanova),
  as.data.frame(permanova, check.names = FALSE),
  check.names = FALSE,
  row.names = NULL
)

write.csv(
  permanova_df,
  file.path(OUT_DIR, "03_PERMANOVA_global.csv"),
  row.names = FALSE
)

perm_R2 <- permanova$R2[1]
perm_p <- permanova[["Pr(>F)"]][1]
perm_F <- permanova$F[1]

# Spatial median, with small-sample bias adjustment

bd <- betadisper(
  bray,
  group = meta$Group,
  type = "median",
  bias.adjust = TRUE
)

set.seed(SEED + 2)

bd_perm <- permutest(
  bd,
  permutations = PERM
)

permdisp_df <- data.frame(
  Term = rownames(bd_perm$tab),
  as.data.frame(bd_perm$tab, check.names = FALSE),
  check.names = FALSE,
  row.names = NULL
)

write.csv(
  permdisp_df,
  file.path(OUT_DIR, "04_PERMDISP_global.csv"),
  row.names = FALSE
)

disp_p <- bd_perm$tab[1, "Pr(>F)"]
disp_F <- bd_perm$tab[1, "F"]

disp_df <- data.frame(
  SampleID = meta$SampleID,
  Group = meta$Group,
  Distance_to_median = as.numeric(bd$distances)
)

write.csv(
  disp_df,
  file.path(OUT_DIR, "04_PERMDISP_distances.csv"),
  row.names = FALSE
)

groups <- levels(meta$Group)

pairs <- combn(
  groups,
  2,
  simplify = FALSE
)

pairwise_results <- lapply(seq_along(pairs), function(i) {

  pair <- pairs[[i]]

  idx <- which(meta$Group %in% pair)

  sub_meta <- droplevels(
    meta[idx, , drop = FALSE]
  )

  sub_dist <- as.dist(
    as.matrix(bray)[idx, idx, drop = FALSE]
  )

  # Pairwise PERMANOVA
  set.seed(SEED + 100 + i)

  pw_perm <- adonis2(
    sub_dist ~ Group,
    data = sub_meta,
    permutations = PERM,
    by = NULL
  )

  # Pairwise PERMDISP
  pw_disp <- tryCatch({

    pw_bd <- betadisper(
      sub_dist,
      sub_meta$Group,
      type = "median",
      bias.adjust = TRUE
    )

    set.seed(SEED + 1000 + i)

    permutest(
      pw_bd,
      permutations = PERM
    )

  }, error = function(e) {
    warning(
      "Pairwise PERMDISP failed for ",
      paste(pair, collapse = " vs "),
      ": ", conditionMessage(e)
    )
    NULL
  })

  data.frame(
    Group1 = pair[1],
    Group2 = pair[2],
    N1 = sum(sub_meta$Group == pair[1]),
    N2 = sum(sub_meta$Group == pair[2]),

    PERMANOVA_F = unname(pw_perm$F[1]),
    PERMANOVA_R2 = unname(pw_perm$R2[1]),
    PERMANOVA_p = unname(
      pw_perm[["Pr(>F)"]][1]
    ),

    PERMDISP_F = if (is.null(pw_disp)) NA_real_
                 else unname(pw_disp$tab[1, "F"]),

    PERMDISP_p = if (is.null(pw_disp)) NA_real_
                 else unname(pw_disp$tab[1, "Pr(>F)"])
  )
})

pairwise_df <- do.call(rbind, pairwise_results)

pairwise_df$PERMANOVA_q_BH <- p.adjust(
  pairwise_df$PERMANOVA_p,
  method = "BH"
)

pairwise_df$PERMDISP_q_BH <- p.adjust(
  pairwise_df$PERMDISP_p,
  method = "BH"
)

write.csv(
  pairwise_df,
  file.path(OUT_DIR, "05_Pairwise_PERMANOVA_PERMDISP.csv"),
  row.names = FALSE
)
SOURCE_DIR <- file.path(OUT_DIR, "09_within_study_corrected")
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)

# Enumerate all unique arrangements of a very short group-label vector.
# For A_UW (4 + 2 + 1 observations), there are 7! / (4!2!1!) = 105.
unique_label_permutations <- function(x) {
  x <- as.character(x)
  if (length(x) == 0L) {
    return(matrix(character(0), nrow = 1L, ncol = 0L))
  }
  pieces <- lapply(unique(x), function(v) {
    rest <- x[-match(v, x)]
    tails <- unique_label_permutations(rest)
    cbind(rep(v, nrow(tails)), tails)
  })
  do.call(rbind, pieces)
}

# Exact pseudo-F using squared dissimilarities and Anderson's sums of
# squares (same one-factor pseudo-F/R2 definition as vegan::adonis2).
# This avoids relying on how vegan handles permutations = 0.
calculate_onefactor_pseudoF <- function(d, groups) {
  grp <- as.character(groups)
  D2 <- as.matrix(d)^2
  n <- length(grp)
  k <- length(unique(grp))
  total_SS <- sum(D2) / (2 * n)
  within_SS <- 0
  for (g in unique(grp)) {
    ix <- which(grp == g)
    within_SS <- within_SS +
      sum(D2[ix, ix, drop = FALSE]) / (2 * length(ix))
  }
  between_SS <- total_SS - within_SS
  Fval <- (between_SS / (k - 1)) / (within_SS / (n - k))
  c(F = Fval, R2 = between_SS / total_SS)
}

# For a small dataset, evaluate all distinct assignments exactly.
small_exact_adonis <- function(d, m) {
  obs <- calculate_onefactor_pseudoF(d, m$Group)
  perms <- unique_label_permutations(as.character(m$Group))
  if (nrow(perms) > 10000L) {
    stop("Exact enumeration requested for too many arrangements.")
  }
  Fs <- apply(perms, 1, function(g) {
    calculate_onefactor_pseudoF(d, g)[["F"]]
  })
  data.frame(
    PERMANOVA_F = obs[["F"]],
    PERMANOVA_R2 = obs[["R2"]],
    PERMANOVA_p = mean(Fs >= (obs[["F"]] - 1e-9)),
    PERMANOVA_method = "exact_unique_label_permutations",
    Unique_permutations = nrow(perms)
  )
}

source_summaries <- list()
source_pairwise <- list()
for (source_key in WITHIN_SOURCE_STUDIES) {
  idx <- which(as.character(meta$SourceStudy) == source_key)
  sub_meta <- droplevels(meta[idx, , drop = FALSE])
  n_sub <- nrow(sub_meta)
  n_reg <- if (n_sub) nlevels(sub_meta$Group) else 0L

  if (n_sub == 0L) {
    next
  }

  counts <- table(sub_meta$Group)
  write.csv(
    data.frame(Region = names(counts), N = as.integer(counts)),
    file.path(SOURCE_DIR, paste0(source_key, "_Region_counts.csv")),
    row.names = FALSE
  )

  # Require a single study within each source subset.
  unique_studies <- unique(as.character(sub_meta$SourceStudy))
  if (length(unique_studies) != 1L) {
    next
  }

  if (n_sub < 4L || n_reg < 2L) {
    next
  }

  sub_dist <- as.dist(
    as.matrix(bray)[idx, idx, drop = FALSE]
  )

  write.csv(
    as.matrix(sub_dist),
    file.path(SOURCE_DIR, paste0(source_key, "_BrayCurtis.csv"))
  )

  # Global region effect within this source only.
  # Exact small-sample randomization for A_UW.
  if (n_sub <= 7L) {
    perm_result <- small_exact_adonis(sub_dist, sub_meta)
  } else {
    set.seed(SEED + 401)
    a <- vegan::adonis2(sub_dist ~ Group, data = sub_meta,
                        permutations = PERM, by = NULL)
    perm_result <- data.frame(
      PERMANOVA_F = as.numeric(a$F[1]),
      PERMANOVA_R2 = as.numeric(a$R2[1]),
      PERMANOVA_p = as.numeric(a[["Pr(>F)"]][1]),
      PERMANOVA_method = paste0("Monte_Carlo_", PERM),
      Unique_permutations = NA_integer_
    )
  }

  # PERMDISP is not meaningful if any region has only one sample.
  dispersion_status <- "not_tested_singleton_region"
  disp_source_F <- NA_real_
  disp_source_p <- NA_real_

  if (all(counts >= 2L)) {
    temp_bd <- tryCatch({
      dd <- vegan::betadisper(sub_dist, sub_meta$Group,
                              type = "median", bias.adjust = TRUE)
      set.seed(SEED + 402)
      tt <- vegan::permutest(dd, permutations = PERM)
      list(
        F = as.numeric(tt$tab[1, "F"]),
        p = as.numeric(tt$tab[1, "Pr(>F)"]),
        distances = as.numeric(dd$distances)
      )
    }, error = function(e) {
      warning(source_key, " PERMDISP failed: ", conditionMessage(e))
      NULL
    })

    if (!is.null(temp_bd)) {
      dispersion_status <- "tested"
      disp_source_F <- temp_bd$F
      disp_source_p <- temp_bd$p
      write.csv(
        data.frame(
          SampleID = sub_meta$SampleID,
          Region = as.character(sub_meta$Group),
          Distance_to_median = temp_bd$distances
        ),
        file.path(SOURCE_DIR,
                  paste0(source_key, "_PERMDISP_distances.csv")),
        row.names = FALSE
      )
    } else {
      dispersion_status <- "failed"
    }
  }

  source_summaries[[source_key]] <- data.frame(
    SourceStudy = unique_studies,
    N = n_sub,
    N_Regions = n_reg,
    Region_Counts = paste(names(counts), as.integer(counts),
                          sep = ":", collapse = "; "),
    PERMANOVA_F = perm_result$PERMANOVA_F,
    PERMANOVA_R2 = perm_result$PERMANOVA_R2,
    PERMANOVA_p = perm_result$PERMANOVA_p,
    PERMANOVA_method = perm_result$PERMANOVA_method,
    Unique_permutations = perm_result$Unique_permutations,
    PERMDISP_F = disp_source_F,
    PERMDISP_p = disp_source_p,
    PERMDISP_status = dispersion_status,
    stringsAsFactors = FALSE
  )

  # Pairwise tests: ACE2 has 3 regions (7 / 6 / 2 samples).
  # Skip pairwise hypothesis tests on A_UW because one region has
  # only a single sample and the other groups are very small.
  if (source_key != "ACE2") next

  pair_groups <- combn(levels(sub_meta$Group), 2,
                       simplify = FALSE)

  for (j in seq_along(pair_groups)) {
    pp <- pair_groups[[j]]
    k <- which(sub_meta$Group %in% pp)
    m2 <- droplevels(sub_meta[k, , drop = FALSE])
    d2 <- as.dist(as.matrix(sub_dist)[k, k, drop = FALSE])
    sizes <- table(m2$Group)

    # Exact enumeration is feasible for all ACE2 two-region subsets:
    # C(13,7)=1716; C(9,2)=36; C(8,2)=28.
    unique_assignments <- choose(nrow(m2), as.integer(sizes[1]))
    if (unique_assignments <= 10000) {
      p2 <- small_exact_adonis(d2, m2)
    } else {
      set.seed(SEED + 500 + j)
      aa <- vegan::adonis2(d2 ~ Group, data = m2,
                           permutations = PERM, by = NULL)
      p2 <- data.frame(
        PERMANOVA_F = as.numeric(aa$F[1]),
        PERMANOVA_R2 = as.numeric(aa$R2[1]),
        PERMANOVA_p = as.numeric(aa[["Pr(>F)"]][1]),
        PERMANOVA_method = paste0("Monte_Carlo_", PERM),
        Unique_permutations = NA_integer_
      )
    }

    # Skip dispersion tests for very small pairwise groups (<3),
    # even though PERMANOVA is still reported as exploratory.
    disp2_p <- NA_real_
    disp2_F <- NA_real_
    disp2_status <- "not_tested_group_lt3"
    if (all(sizes >= 3L)) {
      tmp2 <- tryCatch({
        bb <- vegan::betadisper(d2, m2$Group,
                                type = "median", bias.adjust = TRUE)
        set.seed(SEED + 600 + j)
        vegan::permutest(bb, permutations = PERM)
      }, error = function(e) NULL)
      if (!is.null(tmp2)) {
        disp2_p <- as.numeric(tmp2$tab[1, "Pr(>F)"])
        disp2_F <- as.numeric(tmp2$tab[1, "F"])
        disp2_status <- "tested"
      } else {
        disp2_status <- "failed"
      }
    }

    source_pairwise[[paste(source_key, j, sep = "_")]] <- data.frame(
      SourceStudy = source_key,
      Group1 = pp[1], Group2 = pp[2],
      N1 = as.integer(sizes[1]),
      N2 = as.integer(sizes[2]),
      PERMANOVA_F = as.numeric(p2$PERMANOVA_F[1]),
      PERMANOVA_R2 = as.numeric(p2$PERMANOVA_R2[1]),
      PERMANOVA_p = as.numeric(p2$PERMANOVA_p[1]),
      PERMANOVA_method = as.character(p2$PERMANOVA_method[1]),
      Unique_permutations = p2$Unique_permutations[1],
      PERMDISP_F = disp2_F,
      PERMDISP_p = disp2_p,
      PERMDISP_status = disp2_status,
      stringsAsFactors = FALSE
    )
  }
}

if (length(source_summaries)) {
  source_summary_df <- do.call(rbind, source_summaries)
  rownames(source_summary_df) <- NULL
  write.csv(source_summary_df,
            file.path(SOURCE_DIR, "09_WithinSource_PERMANOVA_PERMDISP.csv"),
            row.names = FALSE)
}

if (length(source_pairwise)) {
  source_pairwise_df <- do.call(rbind, source_pairwise)
  rownames(source_pairwise_df) <- NULL
  source_pairwise_df$PERMANOVA_q_BH <- p.adjust(
    source_pairwise_df$PERMANOVA_p, method = "BH")
  source_pairwise_df$PERMDISP_q_BH <- p.adjust(
    source_pairwise_df$PERMDISP_p, method = "BH")
  write.csv(source_pairwise_df,
            file.path(SOURCE_DIR, "10_ACE2_Pairwise.csv"),
            row.names = FALSE)
}

ross_idx <- which(as.character(meta$Group) == "Ross_Sea" &
                  as.character(meta$SourceStudy) %in% c("ACE2", "A_UW"))
ross_meta <- meta[ross_idx, , drop = FALSE]
ross_dist <- as.dist(as.matrix(bray)[ross_idx, ross_idx, drop = FALSE])
ross_study_counts <- table(ross_meta$SourceStudy)

if (all(c("ACE2", "A_UW") %in% names(ross_study_counts)) &&
    all(ross_study_counts[c("ACE2", "A_UW")] >= 2L)) {
  ross_test_meta <- ross_meta
  ross_test_meta$Group <- factor(as.character(ross_meta$SourceStudy))
  ross_test <- small_exact_adonis(ross_dist, ross_test_meta)
  ross_test$N_ACE2 <- as.integer(ross_study_counts[["ACE2"]])
  ross_test$N_A_UW <- as.integer(ross_study_counts[["A_UW"]])
  ross_test$Interpretation <- paste(
    "Exploratory: p>0.05 does not prove studies are equivalent;",
    "UW Ross group has only 3 samples."
  )
  write.csv(ross_test,
            file.path(SOURCE_DIR, "11_Ross_CrossStudy_exact_PERMANOVA.csv"),
            row.names = FALSE)

  # Pairwise dissimilarities are descriptive ONLY: sample pairs share
  # observations and therefore are not independent replicates.
  ross_ace <- rownames(meta)[as.character(meta$Group) == "Ross_Sea" &
                             as.character(meta$SourceStudy) == "ACE2"]
  ross_auw <- rownames(meta)[as.character(meta$Group) == "Ross_Sea" &
                             as.character(meta$SourceStudy) == "A_UW"]
  gvm_ace <- rownames(meta)[as.character(meta$Group) == "George_V_Land_Mertz" &
                            as.character(meta$SourceStudy) == "ACE2"]
  dm <- as.matrix(bray)
  summarise_pairs <- function(ids1, ids2 = NULL, label) {
    if (is.null(ids2)) {
      if (length(ids1) < 2L) return(NULL)
      z <- dm[ids1, ids1, drop = FALSE][upper.tri(dm[ids1, ids1, drop = FALSE])]
    } else {
      if (!length(ids1) || !length(ids2)) return(NULL)
      z <- as.vector(dm[ids1, ids2, drop = FALSE])
    }
    data.frame(Comparison = label, N_pairs = length(z),
               Mean_Bray = mean(z), Median_Bray = median(z),
               Min_Bray = min(z), Max_Bray = max(z),
               stringsAsFactors = FALSE)
  }
  dist_summary <- do.call(rbind, Filter(Negate(is.null), list(
    summarise_pairs(ross_ace, label = "Within ACE2 Ross"),
    summarise_pairs(ross_auw, label = "Within A_UW Ross"),
    summarise_pairs(ross_ace, ross_auw,
                    label = "Between studies within Ross"),
    summarise_pairs(ross_ace, gvm_ace,
                    label = "Within ACE2: Ross vs George V-Mertz")
  )))
  write.csv(dist_summary,
            file.path(SOURCE_DIR, "12_Ross_distance_comparisons.csv"),
            row.names = FALSE)

  # Show all samples in the background and Ross samples highlighted.
} else {
  warning("Cross-study Ross Sea subset missing ACE2 or A_UW >= 2 samples.")
}

# Refit the published Aitchison sensitivity analyses in their original sample order.
OUT_DIR <- "results/nmds_permanova/Aitchison"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261116L
N_PERM <- 9999L
EXPECTED_N <- 30L
EXPECTED_P <- 3109L
COUNT_PSEUDO <- 0.5
REL_PSEUDO_NUMERATOR <- 0.5
WEIGHT_EXPONENT <- 1 # 1 = weight proportional to mean relative abundance
NMDS_TRYMAX <- 200L
LABEL_SAMPLES <- "UW056_33An"
GROUP_ORDER <- c("CCS", "Ross_Sea", "Dumont_d'Urville_Sea", "Amundsen_Sea", "Bellingshausen")

read_tab <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path)
  d <- read.delim(path, header=TRUE, sep="\t", quote="", comment.char="",
                  check.names=FALSE, fileEncoding="UTF-8-BOM",
                  stringsAsFactors=FALSE)
  names(d) <- trimws(names(d))
  d
}
write_tab <- function(d, file) {
  write.csv(d, file=file.path(OUT_DIR,file), row.names=FALSE, na="")
}
source_from_id <- function(x) {
  if (grepl("^ACE2[_-]", x)) return("ACE2")
  if (grepl("^UW[0-9]", x) || grepl("^A[0-9][_-]", x)) return("A_UW")
  if (grepl("^C[0-9][_-]", x)) return("CCS_series")
  stop("Unknown sample source; check metadata: ", x)
}

abu <- read_tab(ABUND_FILE)
meta <- read_tab(GROUP_FILE)
stopifnot(all(c("SampleID","Group") %in% names(meta)), ncol(abu)>=3L)
feature_names <- trimws(as.character(abu[[1]]))
sample_names <- names(abu)[-1]
if (anyNA(feature_names) || any(!nzchar(feature_names)) ||
    anyDuplicated(feature_names) || anyDuplicated(sample_names))
  stop("Taxonomy paths or sample IDs are missing/duplicated")
if (length(feature_names)!=EXPECTED_P || length(sample_names)!=EXPECTED_N)
  stop("Expected 30 samples and 3109 taxonomy paths; got ",
       length(sample_names), " and ", length(feature_names))
if (any(!grepl("^(Bacteria|Archaea)(;|$)", feature_names)) ||
    any(grepl("chloroplast|mitochondri", feature_names, ignore.case=TRUE)))
  stop("Detected paths excluded from original NMDS; verify input")
raw <- as.matrix(abu[-1])
suppressWarnings(storage.mode(raw) <- "double")
if (anyNA(raw) || any(!is.finite(raw)) || any(raw<0) ||
    any(abs(raw-round(raw))>1e-8)) stop("Abundance must be raw integer miTag counts")
rownames(raw) <- feature_names
colnames(raw) <- sample_names
if (any(rowSums(raw)==0)) stop("All-zero classification path; check feature set")
counts <- t(raw) # rows: samples; columns: ALL 3109 taxonomy paths
lib <- rowSums(counts)
if (any(lib<=0)) stop("All-zero sample detected")

meta$SampleID <- trimws(as.character(meta$SampleID))
meta$Group <- trimws(as.character(meta$Group))
if (anyDuplicated(meta$SampleID) ||
    !setequal(meta$SampleID, rownames(counts))) stop("Metadata/sample mismatch")
meta <- meta[match(rownames(counts), meta$SampleID), , drop=FALSE]
if (anyNA(meta$Group) || any(!meta$Group %in% GROUP_ORDER))
  stop("Unexpected geographic group in metadata")
meta$Group <- factor(meta$Group, levels=GROUP_ORDER)
true_source <- vapply(meta$SampleID, source_from_id, character(1))
if ("SourceStudy" %in% names(meta)) {
  provided <- trimws(as.character(meta$SourceStudy))
  provided[provided %in% c("A_series","A-series","UW","UW-series","A_UW")] <- "A_UW"
  provided[provided %in% c("ACE2-series", "ACE2")] <- "ACE2"
  provided[provided %in% c("CCS", "C-series", "CCS_series")] <- "CCS_series"
  if (anyNA(provided) || !identical(provided, unname(true_source)))
    stop("SourceStudy in group.txt differs from the verified 3-source mapping")
}
meta$SourceStudy <- factor(true_source, levels=c("ACE2", "A_UW", "CCS_series"))
rownames(meta) <- meta$SampleID
if (!(LABEL_SAMPLES %in% meta$SampleID)) stop("UW056 absent; expected to retain UW056")
if (any(table(meta$Group)<2)) stop("At least two samples needed per region")
if (any(table(meta$SourceStudy)<2)) stop("At least two samples needed per source")

rel <- sweep(counts,1,lib,"/")
delta <- REL_PSEUDO_NUMERATOR / median(lib)
log_count <- log(counts+COUNT_PSEUDO)
clr_count <- sweep(log_count,1,rowMeans(log_count),"-")
log_rel <- log(rel+delta)
clr_rel <- sweep(log_rel,1,rowMeans(log_rel),"-")

# Global, UNSUPERVISED weights. With exponent=1, sum(weights)=1.
# This is weighted Aitchison geometry, NOT ordinary Aitchison.
weights <- colMeans(rel)^WEIGHT_EXPONENT
if (any(weights<=0)) stop("Encountered zero feature weight")
weights <- weights/sum(weights)
weighted_center <- as.vector(log_rel %*% weights)
weighted_clr <- sweep(log_rel,1,weighted_center,"-")
weighted_clr <- sweep(weighted_clr,2,sqrt(weights),"*")

D <- list(
  Bray_Curtis=vegan::vegdist(rel, method="bray"),
  Ordinary_Aitchison_Count05=dist(clr_count),
  Ordinary_Aitchison_Relative=dist(clr_rel),
  AbundanceWeighted_Aitchison=dist(weighted_clr)
)
write_tab(data.frame(FeatureID=colnames(counts),
                     GlobalMeanRelativeAbundance=colMeans(rel),
                     GlobalWeight=weights),
          "01_weight_definition_ALL3109.csv")
for (name in names(D))
  write.csv(as.matrix(D[[name]]), file.path(OUT_DIR,paste0("01_distance_",name,".csv")))

get_adonis <- function(fit) {
  a <- as.data.frame(fit)
  c(R2=as.numeric(a$R2[1]), F=as.numeric(a$F[1]),
    P=as.numeric(a[["Pr(>F)"]][1]))
}
permanova <- list(); dispersions <- list()
for (i in seq_along(D)) {
  name <- names(D)[i]
  di <- D[[i]]
  for (term in c("Group", "SourceStudy")) {
    set.seed(SEED + i)
    formula <- stats::as.formula(paste("di ~",term))
    fit <- vegan::adonis2(formula,data=meta,permutations=N_PERM)
    st <- get_adonis(fit)
    permanova[[length(permanova)+1]] <- data.frame(
      Distance=name, Test=term, N=nrow(meta), R2=st["R2"],
      PseudoF=st["F"], P=st["P"])
    set.seed(SEED + 100L+i)
    dispersion <- vegan::betadisper(di, group=meta[[term]],
                                    type="median", bias.adjust=TRUE)
    dt <- vegan::permutest(dispersion,permutations=N_PERM)
    dispersions[[length(dispersions)+1]] <- data.frame(
      Distance=name, Test=term, F=as.numeric(dt$tab[1,"F"]),
      P=as.numeric(dt$tab[1,"Pr(>F)"]))
  }
  # A within-study comparison is important because source and region
  # are confounded for CCS in the full dataset.
  for (study in c("ACE2","A_UW")) {
    idx <- which(meta$SourceStudy==study)
    m <- droplevels(meta[idx,,drop=FALSE])
    di_sub <- as.dist(as.matrix(di)[idx,idx,drop=FALSE])
    set.seed(SEED + 200L+i)
    fit <- vegan::adonis2(di_sub~Group, data=m, permutations=N_PERM)
    st <- get_adonis(fit)
    permanova[[length(permanova)+1]] <- data.frame(
      Distance=name, Test=paste0("Within_",study,"_Group"),
      N=nrow(m), R2=st["R2"], PseudoF=st["F"], P=st["P"])
  }
}
write_tab(do.call(rbind,permanova),"03_PERMANOVA_region_source_within_study.csv")
write_tab(do.call(rbind,dispersions),"04_PERMDISP_region_and_source.csv")
