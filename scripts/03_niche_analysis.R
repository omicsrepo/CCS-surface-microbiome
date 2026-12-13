#!/usr/bin/env Rscript

INPUT_DIR <- "data"
OUT_DIR <- "results/niche_analysis"
REPS <- 500L
NNULL <- 999L
NMANTEL <- 9999L
NDBRDA <- 9999L

FEAT_FILE <- file.path(INPUT_DIR, "02_feature_counts_FOR_NMDS.csv")
GROUP_FILE <- file.path(INPUT_DIR, "iCAMP", "group.txt")
ENV_FILE <- file.path(INPUT_DIR, "iCAMP", "env_data.txt")
REQUESTED_ENV <- c("thetao", "so", "o2", "chl", "si", "no3", "po4")
SEED <- 20261118L
MIN_PREVALENCE_SITES <- 2L    # present in >=2 samples, otherwise "Not_evaluable"
NULL_CI <- c(0.025, 0.975)
MAX_ABS_R <- 0.80             # predefined collinearity-screening threshold
MAX_VIF <- 5.0
MAX_DBRDA_PREDICTORS <- 4L    # conserves df with 30 samples and 5 groups
D1 <- file.path(OUT_DIR, "01_niche_full")
D2 <- file.path(OUT_DIR, "02_balanced_stability")
D3 <- file.path(OUT_DIR, "03_regional_comparison")
D4 <- file.path(OUT_DIR, "04_Mantel_FDR")
D5 <- file.path(OUT_DIR, "05_dbRDA")
for (dir in c(D1, D2, D3, D4, D5)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, filename) {
  utils::write.table(x, file=filename, sep="\t", quote=TRUE,
                     row.names=FALSE, na="NA")
}
write_csv <- function(x, filename) utils::write.csv(x, filename, row.names=FALSE, na="NA")
check_unique <- function(x, name) {
  if (anyNA(x) || any(!nzchar(trimws(x)))) stop(name, " contains empty/NA IDs")
  if (anyDuplicated(x)) stop(name, " has duplicate values: ", paste(head(unique(x[duplicated(x)]), 5), collapse=", "))
}
read_tsv_strict <- function(filename) {
  if (!file.exists(filename)) stop("Input file not found: ", filename)
  fields <- utils::count.fields(filename, sep="\t", quote="")
  expected <- fields[[1]]
  bad <- which(!is.na(fields) & fields != expected)
  if (length(bad)) stop(
    "Malformed TAB-separated file ", filename, "\nExpected ", expected,
    " fields, but physical lines ", paste(head(bad,20),collapse=", "),
    " have inconsistent field counts. Fix the ORIGINAL TSV first; ",
    "do not silently shift Source / Depth / thetao columns."
  )
  x <- utils::read.delim(filename, sep="\t", header=TRUE,
                         check.names=FALSE, quote="", comment.char="",
                         fill=FALSE, stringsAsFactors=FALSE,
                         na.strings=c("", "NA", "NaN"))
  if (!nrow(x)) stop("Input TSV has no data: ", filename)
  x
}
as_numeric_strict <- function(x, label) {
  z <- suppressWarnings(as.numeric(as.character(x)))
  bad <- which(!is.na(x) & is.na(z))
  if (length(bad)) stop("Non-numeric values in ",label, ", rows: ",paste(head(bad,10),collapse=", "))
  z
}
feature_df <- utils::read.csv(FEAT_FILE, check.names=FALSE,
                              stringsAsFactors=FALSE, quote='"')
if (!"SampleID" %in% names(feature_df)) stop("Feature table must have 'SampleID' column")
check_unique(as.character(feature_df$SampleID), "Feature table SampleID")
feat_ids <- setdiff(names(feature_df), "SampleID")
check_unique(feat_ids, "Taxonomic feature column names")
if (!length(feat_ids)) stop("Feature matrix has zero features")
feature_numeric <- lapply(feature_df[, feat_ids, drop=FALSE], function(z) as_numeric_strict(z,"feature matrix"))
mat <- as.matrix(as.data.frame(feature_numeric, check.names=FALSE))
storage.mode(mat) <- "double"
rownames(mat) <- as.character(feature_df$SampleID)
colnames(mat) <- feat_ids
if (anyNA(mat)) stop("Feature matrix includes missing values: do not replace missing with zero")
if (any(!is.finite(mat)) || any(mat < 0)) stop("Feature matrix contains negative/infinite values")
if (any(abs(mat-round(mat)) > 1e-8)) stop("Feature matrix must contain raw integer counts, not proportions")

mg <- read_tsv_strict(GROUP_FILE)
if (!all(c("SampleID","Group") %in% names(mg))) stop("group.txt needs 'SampleID' and 'Group'")
mg$SampleID <- trimws(as.character(mg$SampleID)); mg$Group <- trimws(as.character(mg$Group))
check_unique(mg$SampleID, "group.txt SampleID")
if (anyNA(mg$Group) || any(!nzchar(mg$Group))) stop("Missing Group assignments")
me <- read_tsv_strict(ENV_FILE)
if (!all(c("Station", "Source") %in% names(me))) stop("env_data.txt must contain Station and Source")
me$Station <- trimws(as.character(me$Station)); me$Source <- trimws(as.character(me$Source))
check_unique(me$Station, "environment Station")
if (anyNA(me$Source) || any(!nzchar(me$Source))) stop("Some samples lack Source in env_data.txt")
if ("Depth" %in% names(me)) me$Depth <- as_numeric_strict(me$Depth,"Depth")

missing_group <- setdiff(mg$SampleID, rownames(mat))
extra_feature <- setdiff(rownames(mat), mg$SampleID)
missing_env <- setdiff(mg$SampleID, me$Station)
if (length(missing_group) || length(missing_env)) stop(
  "Sample matching failure. Missing from abundance: ",paste(missing_group,collapse=", "),
  "; missing from environment: ",paste(missing_env,collapse=", ")
)
mat <- mat[mg$SampleID,,drop=FALSE]
me <- me[match(mg$SampleID, me$Station),,drop=FALSE]
stopifnot(identical(mg$SampleID,rownames(mat)), identical(mg$SampleID,me$Station))
if (nrow(mat) < 15) stop("<15 matched samples: cannot support five-region balanced design")
if (any(rowSums(mat) <= 0)) stop("Zero-read samples: ",paste(rownames(mat)[rowSums(mat)<=0], collapse=", "))
all_zero <- colSums(mat)==0
if (any(all_zero)) mat <- mat[, !all_zero, drop = FALSE]
requested_missing <- setdiff(REQUESTED_ENV,names(me))
unknown_missing <- setdiff(requested_missing,"chl")
if (length(unknown_missing)) stop("Missing required environmental variables: ",paste(unknown_missing,collapse=", "))
ENV_VARS <- intersect(REQUESTED_ENV, names(me))
if (length(ENV_VARS) < 2) stop("<2 environmental covariates available")
for (v in ENV_VARS) me[[v]] <- as_numeric_strict(me[[v]],v)
# Normalize each feature across samples before calculating Levins’ B.
levins_B <- function(comm) {
  den <- colSums(comm)
  p <- sweep(comm[,den>0,drop=FALSE], 2, den[den>0], "/")
  ans <- rep(NA_real_, ncol(comm)); ans[den>0] <- 1/colSums(p*p)
  names(ans) <- colnames(comm); ans
}
class_codes <- c("Not_evaluable","Non-significant","Generalist","Specialist")
classify_niche <- function(x, nnull=999L, min_sites=2L) {
  # Keep non-zero columns for permutation, but only judge features present >=2 sites.
  present <- colSums(x>0)
  positive <- which(present > 0)
  bobs <- rep(NA_real_,ncol(x));lo <- bobs;hi <- bobs;p2 <- bobs
  cls <- rep("Not_evaluable",ncol(x))
  if (length(positive)<2) return(data.frame(Taxonomic_feature=colnames(x),Observed_B=bobs,
    Null_low=lo,Null_high=hi,Empirical_p_two_sided=p2,
    Niche_class=cls,Present_sites=present,stringsAsFactors=FALSE))
  xp <- x[,positive,drop=FALSE]
  obs <- levins_B(xp)
  # Split into small batches to avoid allocating 999 full count matrices simultaneously.
  draws <- matrix(NA_real_,nrow=nnull,ncol=length(positive))
  pos <- 1L
  while (pos<=nnull) {
    k <- min(25L,nnull-pos+1L)
    sims <- vegan::permatswap(xp,method="quasiswap",fixedmar="both",
                              shuffle="both",mtype="count",times=k)
    for (j in seq_len(k)) {
      pm <- sims$perm[[j]]
      if (!is.matrix(pm)) pm <- as.matrix(pm)
      # Verify null model conserves row and column counts once per call.
      if (j==1L && (any(abs(rowSums(pm)-rowSums(xp))>1e-8) ||
                     any(abs(colSums(pm)-colSums(xp))>1e-8))) {
        stop("Null model did not preserve both margins")
      }
      draws[pos+j-1L,] <- unname(levins_B(pm))
    }
    pos <- pos+k
  }
  low <- apply(draws,2,stats::quantile,probs=NULL_CI[[1]],names=FALSE)
  high <- apply(draws,2,stats::quantile,probs=NULL_CI[[2]],names=FALSE)
  good <- present[positive]>=min_sites
  codes <- rep("Not_evaluable",length(positive))
  codes[good] <- "Non-significant"
  codes[good & obs>high] <- "Generalist"
  codes[good & obs<low] <- "Specialist"
  # Empirical tail probabilities (individual feature, not automatically FDR-significant).
  p_ge <- (1 + colSums(sweep(draws,2,obs,">="))) / (nnull+1)
  p_le <- (1 + colSums(sweep(draws,2,obs,"<="))) / (nnull+1)
  p_emp <- pmin(1,2*pmin(p_ge,p_le))
  bobs[positive] <- obs;lo[positive] <- low;hi[positive] <- high
  p2[positive[good]] <- p_emp[good]
  cls[positive] <- codes
  data.frame(Taxonomic_feature=colnames(x),Observed_B=bobs,
             Null_low=lo,Null_high=hi,Empirical_p_two_sided=p2,
             Niche_class=cls,Present_sites=present,stringsAsFactors=FALSE)
}

# Recompute full-dataset and balanced-subsample niche classifications.
set.seed(SEED)
full <- classify_niche(mat, NNULL, MIN_PREVALENCE_SITES)

# Normalize by sample library size for relative-abundance summaries.
rel <- sweep(mat,1,rowSums(mat),"/")
full$Family <- vapply(strsplit(full$Taxonomic_feature,";",fixed=TRUE),
                      function(y) if(length(y)>=5) trimws(y[[5]]) else NA_character_,character(1))
full$Prevalence_pct <- 100*colMeans(mat>0)
full$Mean_relative_abundance_pct <- 100*colMeans(rel)
full$Total_counts <- colSums(mat)
full$FDR_BH_p <- p.adjust(full$Empirical_p_two_sided,method="BH")
write_tsv(full,file.path(D1,"01_all_features_full_niche_classification.tsv"))
summarise_class_percent <- function(classvec,samples=rownames(rel)) {
  out <- data.frame(SampleID=samples,stringsAsFactors=FALSE)
  for (k in class_codes) out[[k]] <- 100*rowSums(rel[samples,classvec==k,drop=FALSE])
  out$Group <- mg$Group[match(samples,mg$SampleID)]
  out$Source <- me$Source[match(samples,me$Station)]
  out
}
full_prop <- summarise_class_percent(full$Niche_class)
write_tsv(full_prop,file.path(D1,"01_sample_class_relative_abundance_full.tsv"))
write_tsv(data.frame(Niche_class=class_codes,
                     N_features=as.integer(table(factor(full$Niche_class,levels=class_codes))),
                     Mean_relative_abundance_pct=sapply(class_codes,function(k) sum(full$Mean_relative_abundance_pct[full$Niche_class==k])),
                     stringsAsFactors=FALSE),file.path(D1,"01_full_niche_summary.tsv"))
region_samples <- split(mg$SampleID,mg$Group)
bal_n <- min(lengths(region_samples))
if (bal_n<3) stop("At least 3 samples per region required; smallest group has ",bal_n)

state <- list(
  code = matrix(0L, nrow = ncol(mat), ncol = REPS,
                dimnames = list(colnames(mat), paste0("rep", seq_len(REPS)))),
  class_prop = vector("list", REPS)
)
for (rr in seq_len(REPS)) {
  set.seed(SEED+rr)
  picked <- unlist(lapply(region_samples,function(s) sample(s,size=bal_n,replace=FALSE)),use.names=FALSE)
  subs <- mat[picked,,drop=FALSE]
  result <- classify_niche(subs,NNULL,MIN_PREVALENCE_SITES)
  state$code[,rr] <- match(result$Niche_class,class_codes)-1L
  sp <- summarise_class_percent(result$Niche_class,samples=picked)
  sp$Repeat <- rr
  state$class_prop[[rr]] <- sp
}
code <- state$code
stats_matrix <- vapply(0:3,function(i) as.numeric(rowSums(code==i)),numeric(nrow(code)))
colnames(stats_matrix) <- class_codes
P <- stats_matrix/REPS
max_class <- class_codes[max.col(P,ties.method="first")]
full_idx <- match(full$Niche_class,class_codes)
match_count <- stats_matrix[cbind(seq_len(nrow(stats_matrix)),full_idx)]
evaluated <- REPS-stats_matrix[,"Not_evaluable"]
stable_conditional <- ifelse(evaluated>0,match_count/evaluated,NA_real_)
class_stability <- data.frame(
  Taxonomic_feature=full$Taxonomic_feature, Family=full$Family,
  Full_class=full$Niche_class, Full_B=full$Observed_B,
  Full_prevalence_pct=full$Prevalence_pct,
  Full_mean_rel_abundance_pct=full$Mean_relative_abundance_pct,
  N_repeats=REPS,N_evaluable=evaluated,
  N_not_evaluable=stats_matrix[,"Not_evaluable"],
  N_Non_significant=stats_matrix[,"Non-significant"],
  N_Generalist=stats_matrix[,"Generalist"],
  N_Specialist=stats_matrix[,"Specialist"],
  P_Not_evaluable=P[,"Not_evaluable"],
  P_Non_significant=P[,"Non-significant"],
  P_Generalist=P[,"Generalist"],
  P_Specialist=P[,"Specialist"],
  Classification_retention_all_repeats=match_count/REPS,
  Classification_retention_when_evaluable=stable_conditional,
  Retention_ge_95pct=ifelse(is.na(stable_conditional),FALSE,
                            stable_conditional>=0.95 & evaluated/REPS>=0.95),
  Modal_balanced_class=max_class,
  stringsAsFactors=FALSE)
write_tsv(class_stability,file.path(D2,"02_each_feature_balanced_classification_stability.tsv"))
# Auditable classifications for EVERY feature in EVERY repeat (0-3 code).
all_prop <- do.call(rbind,state$class_prop)
stable_summary <- do.call(rbind,lapply(split(class_stability,class_stability$Full_class),function(s) {
  data.frame(Full_class=s$Full_class[[1]],N_features=nrow(s),
             N_stable_ge_95pct=sum(s$Retention_ge_95pct),
             Median_retention_all=median(s$Classification_retention_all_repeats,na.rm=TRUE),
             Median_retention_evaluable=if(all(is.na(s$Classification_retention_when_evaluable))) NA_real_ else median(s$Classification_retention_when_evaluable,na.rm=TRUE),
             Median_evaluable_fraction=median(s$N_evaluable/s$N_repeats),
             stringsAsFactors=FALSE)
}))
write_tsv(stable_summary,file.path(D2,"02_balanced_classification_stability_summary.tsv"))

# Region-level abundance in each draw; repeated draws NOT independent samples.
keep_cls <- c("Generalist","Specialist")
agg_rep <- aggregate(all_prop[,keep_cls,drop=FALSE],
                     by=list(Repeat=all_prop$Repeat,Group=all_prop$Group),FUN=mean)
write_tsv(agg_rep, file.path(D2, "02_region_means_per_repeat.tsv"))

# Summarize the regional direction over the original balanced iterations.
by_repeat <- split(agg_rep, agg_rep$Repeat)
rank_frequency <- lapply(keep_cls, function(cls) {
  highest <- cls == "Generalist"
  ranked <- vapply(by_repeat, function(z) {
    index <- if (highest) which.max(z[[cls]]) else which.min(z[[cls]])
    as.character(z$Group[index])
  }, character(1))
  regions <- sort(unique(agg_rep$Group))
  counts <- as.integer(table(factor(ranked, levels = regions)))
  data.frame(Class = cls, Region = regions,
             Rank_description = if (highest) "Highest" else "Lowest",
             N_iterations = counts, Total_iterations = REPS,
             Frequency_pct = 100 * counts / REPS)
})
write_tsv(do.call(rbind, rank_frequency),
          file.path(D2, "Supplementary_Table_S5_regional_rank_frequency.tsv"))

# Retain the empirical direction frequencies and percentile intervals for CCS contrasts.
ccs_means <- agg_rep[agg_rep$Group == "CCS", , drop = FALSE]
comparators <- sort(setdiff(unique(agg_rep$Group), "CCS"))
directional <- lapply(keep_cls, function(cls) {
  do.call(rbind, lapply(comparators, function(region) {
    ref <- agg_rep[agg_rep$Group == region, , drop = FALSE]
    difference <- ccs_means[[cls]] - ref[[cls]][match(ccs_means$Repeat, ref$Repeat)]
    higher <- cls == "Generalist"
    support <- sum(if (higher) difference > 0 else difference < 0)
    interval <- quantile(difference, c(0.025, 0.975), names = FALSE)
    data.frame(
      Class = cls, Comparison = paste("CCS vs", region),
      Median_CCS_minus_comparator_percentage_points = median(difference),
      Resampling_2.5th_percentile = interval[1],
      Resampling_97.5th_percentile = interval[2],
      Iterations_supporting_expected_direction = support,
      Total_iterations = REPS, Directional_frequency_pct = 100 * support / REPS,
      Expected_direction = if (higher) "CCS higher" else "CCS lower"
    )
  }))
})
write_tsv(do.call(rbind, directional),
          file.path(D2, "Supplementary_Table_S4_CCS_pairwise_regional_robustness.tsv"))
region_ci <- do.call(rbind,lapply(unique(mg$Group),function(g) {
  do.call(rbind,lapply(keep_cls,function(k) {
    x <- agg_rep[agg_rep$Group==g,k]
    data.frame(Group=g,Type=k,N_repeats=length(x),Mean=mean(x),Median=median(x),
               CI_lower=unname(quantile(x,0.025)),CI_upper=unname(quantile(x,0.975)))
  }))
}))
write_tsv(region_ci,file.path(D2,"02_region_balanced_mean_95pct_intervals.tsv"))

regional_data <- rbind(
  data.frame(SampleID=full_prop$SampleID,Group=full_prop$Group,
             Type="Generalist",Relative_abundance_pct=full_prop$Generalist),
  data.frame(SampleID=full_prop$SampleID,Group=full_prop$Group,
             Type="Specialist",Relative_abundance_pct=full_prop$Specialist)
)
groups <- unique(mg$Group)
regional_data$Group <- factor(regional_data$Group,levels=groups)
regional_data$Type <- factor(regional_data$Type,levels=keep_cls)
kw <- do.call(rbind,lapply(split(regional_data,regional_data$Type),function(z) {
  kt <- kruskal.test(Relative_abundance_pct~Group,data=z)
  data.frame(Type=as.character(z$Type[[1]]),H=as.numeric(kt$statistic),
             df=as.numeric(kt$parameter),p_value=kt$p.value)
}))
kw$p_BH_across_types <- p.adjust(kw$p_value,method="BH")
write_tsv(kw,file.path(D3,"03_Kruskal_Wallis.tsv"))
dunn <- do.call(rbind,lapply(split(regional_data,regional_data$Type),function(z) {
  res <- rstatix::dunn_test(z,Relative_abundance_pct~Group,p.adjust.method="BH")
  res$Type <- as.character(z$Type[[1]])
  as.data.frame(res)
}))
write_tsv(dunn,file.path(D3,"03_Dunn_BH.tsv"))
complete <- complete.cases(me[,ENV_VARS,drop=FALSE])
if (sum(complete)<12) stop("Fewer than 12 complete-environment samples; inspect missingness")
md <- me[complete,,drop=FALSE]
mc <- mat[complete,,drop=FALSE]
mp <- full_prop[complete,,drop=FALSE]
# Fixed full-class assignments produce the response "generalist abundance".
# Do not use resample-derived classifications for Mantel; these are separately summarized.
valid_vars <- ENV_VARS[vapply(md[,ENV_VARS,drop=FALSE],function(x) sd(x)>0,logical(1))]
if (length(valid_vars)<2) stop("<2 non-constant environmental variables for Mantel")
mat_rel <- sweep(mc,1,rowSums(mc),"/")
dist_taxa <- vegan::vegdist(mat_rel,method="bray")
response_dists <- list(
  "Taxonomic composition"=dist_taxa,
  "Generalist proportion"=stats::dist(mp$Generalist),
  "Specialist proportion"=stats::dist(mp$Specialist)
)
# Avoid zero-variance target distances; flag honestly, do not invent significance.
can_block <- length(unique(md$Source))>=2 &&
  sum(table(md$Source)>1)>=2
set.seed(SEED+200000L)
run_mantel <- function(target_name, var_name, blocked=FALSE) {
  xr <- response_dists[[target_name]]
  y <- stats::dist(as.numeric(scale(md[[var_name]])))
  if (length(unique(as.vector(xr)))<2 || length(unique(as.vector(y)))<2) {
    return(data.frame(Target=target_name,Variable=var_name,
      Permutation_design=if(blocked)"Within_Source" else "Unrestricted",
      Mantel_r=NA_real_,P_value=NA_real_))
  }
  mt <- vegan::mantel(xdis=xr,ydis=y,method="pearson",
                     permutations=NMANTEL,
                     strata=if(blocked) factor(md$Source) else NULL)
  data.frame(Target=target_name,Variable=var_name,
             Permutation_design=if(blocked)"Within_Source" else "Unrestricted",
             Mantel_r=unname(mt$statistic),P_value=unname(mt$signif))
}
mantel_rows <- list(); jj <- 0L
for (b in c(FALSE,if(can_block) TRUE)) {
  for (target in names(response_dists)) for (v in valid_vars) {
    jj <- jj+1L; mantel_rows[[jj]] <- run_mantel(target,v,b)
  }
}
mantel_df <- do.call(rbind,mantel_rows)
mantel_df$P_BH <- NA_real_
# One FDR family: all 3 responses x all environmental covariates, PER design.
for (design in unique(mantel_df$Permutation_design)) {
  ix <- which(mantel_df$Permutation_design==design)
  mantel_df$P_BH[ix] <- p.adjust(mantel_df$P_value[ix],method="BH")
}
mantel_df$FDR_significant <- !is.na(mantel_df$P_BH)&mantel_df$P_BH<0.05
mantel_df$N_samples <- nrow(md)
write_tsv(mantel_df,file.path(D4,"04_Mantel_results_rawP_and_BH.tsv"))

pairs <- utils::combn(valid_vars,2,simplify=FALSE)
corr_pairs <- do.call(rbind,lapply(pairs,function(z) {
  ct <- suppressWarnings(cor.test(md[[z[[1]]]],md[[z[[2]]]],method="spearman",exact=FALSE))
  data.frame(Var1=z[[1]],Var2=z[[2]],rho=unname(ct$estimate),p_value=ct$p.value)
}))
corr_pairs$P_BH <- p.adjust(corr_pairs$p_value,method="BH")
write_tsv(corr_pairs,file.path(D4,"04_environment_Spearman_pairs_BH.tsv"))
cm <- stats::cor(md[,valid_vars,drop=FALSE],method="spearman")
write_csv(data.frame(Variable=rownames(cm),cm,check.names=FALSE),
          file.path(D4,"04_environment_Spearman_matrix.csv"))

# First screen pairwise Spearman correlation at |rho|>=0.8, then iterative VIF>5.
# Given limited samples, retain <=4 environmental variables chosen in declared priority.
retained <- character(0)
decisions <- data.frame(Variable=character(),Status=character(),Reason=character())
for (v in valid_vars) {
  high <- retained[vapply(retained,function(other) abs(cm[v,other])>=MAX_ABS_R,logical(1))]
  if (length(high)) {
    decisions <- rbind(decisions,data.frame(Variable=v,Status="Excluded",
      Reason=paste0("Spearman |rho| >= ",MAX_ABS_R," with retained: ",paste(high,collapse=", "))))
  } else if (length(retained)>=MAX_DBRDA_PREDICTORS) {
    decisions <- rbind(decisions,data.frame(Variable=v,Status="Excluded",
      Reason=paste0("Maximum ",MAX_DBRDA_PREDICTORS," predictors for 30-sample design")))
  } else {
    retained <- c(retained,v)
    decisions <- rbind(decisions,data.frame(Variable=v,Status="Retained",Reason="Not strongly correlated with earlier retained predictors"))
  }
}
if (length(retained)<1) stop("No environmental predictors retained for dbRDA")
mdat <- as.data.frame(md[,retained,drop=FALSE])
for (v in retained) mdat[[v]] <- as.numeric(scale(mdat[[v]]))
mdat$Group <- factor(mg$Group[match(md$Station,mg$SampleID)])
mdat$Source <- factor(md$Source)
comm_dist <- vegan::vegdist(mat_rel,method="bray")
make_dbrda <- function(vars, condition=NULL) {
  rhs <- paste(vars,collapse=" + ")
  if (!is.null(condition)) rhs <- paste(rhs,paste0("Condition(",condition,")"),sep=" + ")
  vegan::dbrda(stats::as.formula(paste("comm_dist ~",rhs)),data=mdat,add="lingoes")
}
if (length(retained)>=2) {
  repeat {
    mfit <- make_dbrda(retained)
    vif <- vegan::vif.cca(mfit)
    if (all(is.finite(vif)) && max(vif)<=MAX_VIF) break
    if (length(retained)<=1) break
    bad <- names(which.max(vif))
    decisions$Status[decisions$Variable==bad] <- "Excluded"
    decisions$Reason[decisions$Variable==bad] <- paste0("VIF > ",MAX_VIF," (",round(max(vif),2),")")
    retained <- setdiff(retained,bad)
    mdat <- mdat[,c(retained,"Group","Source"),drop=FALSE]
  }
}
write_tsv(decisions,file.path(D5,"05_dbRDA_variable_selection.tsv"))
if (length(retained)<1) stop("All dbRDA predictors removed")
models <- list(Environment=make_dbrda(retained))
if (nlevels(mdat$Group)>1) models$Condition_Region <- make_dbrda(retained,"Group")
if (nlevels(mdat$Source)>1) models$Condition_Source <- make_dbrda(retained,"Source")

set.seed(SEED+300000L)
model_out <- list(); term_out <- list(); vif_out <- list()
for (nm in names(models)) {
  fit <- models[[nm]]
  # Within-Source shuffle is used where sufficiently repeated study blocks exist.
  strat <- if (can_block) mdat$Source else NULL
  at <- tryCatch(vegan::anova.cca(fit,permutations=NDBRDA,strata=strat),error=function(e) e)
  am <- tryCatch(vegan::anova.cca(fit,by="margin",permutations=NDBRDA,strata=strat),error=function(e) e)
  r2 <- tryCatch(vegan::RsquareAdj(fit),error=function(e) list(r.squared=NA_real_,adj.r.squared=NA_real_))
  if (inherits(at,"error")) {
    warning("WARNING: dbRDA overall test failed for ",nm,": ",conditionMessage(at))
    p <- NA_real_; f <- NA_real_
  } else { p <- as.numeric(at[1,"Pr(>F)"]); f <- as.numeric(at[1,"F"]) }
  model_out[[nm]] <- data.frame(Model=nm,N_samples=nrow(mdat),
    Covariates=paste(retained,collapse=";"),
    Condition=if(nm=="Environment")"None" else if(nm=="Condition_Region")"Group" else "Source",
    Permutation_design=if(can_block)"Within_Source" else "Unrestricted",
    R2=unname(r2$r.squared),Adjusted_R2=unname(r2$adj.r.squared),
    P_value=p,F_statistic=f,Permutations=NDBRDA)
  if (!inherits(am,"error")) {
    a <- as.data.frame(am)
    a$Term <- rownames(a); a$Model <- nm
    term_out[[nm]] <- a
  } else {
    warning("WARNING: dbRDA marginal tests failed for ",nm,": ",conditionMessage(am))
  }
  vf <- tryCatch(vegan::vif.cca(fit),error=function(e) NULL)
  if (!is.null(vf)) vif_out[[nm]] <- data.frame(Model=nm,Variable=names(vf),VIF=as.numeric(vf))
  saveRDS(fit,file.path(D5,paste0("05_model_",nm,".rds")))
}
mo <- do.call(rbind,model_out)
mo$P_BH_models <- p.adjust(mo$P_value,method="BH")
write_tsv(mo,file.path(D5,"05_dbRDA_model_summary.tsv"))
if (length(term_out)) {
  tr <- do.call(rbind,term_out)
  if ("Pr(>F)" %in% names(tr)) {
    tr$P_BH_within_model <- NA_real_
    for (nm in unique(tr$Model)) {
      ix <- which(tr$Model==nm & tr$Term != "Residual")
      tr$P_BH_within_model[ix] <- p.adjust(tr[ix,"Pr(>F)"],method="BH")
    }
  }
  write_tsv(tr,file.path(D5,"05_dbRDA_marginal_terms_BH.tsv"))
}

# Test direct niche-group associations with within-source permutations.
vars <- c("thetao", "so", "o2", "si", "no3", "po4")
md <- full_prop
env <- me[match(md$SampleID, me$Station), , drop = FALSE]
rank_residual <- function(x, source_factor) {
  design <- model.matrix(~ source_factor)
  # Partial rank correlation: residualize ranks by Source.
  as.numeric(qr.resid(qr(design), rank(x, ties.method="average")))
}
source_perm_test <- function(x,y,source, nperm=9999) {
  sf <- factor(source)
  xr <- rank_residual(x,sf)
  yr <- rank_residual(y,sf)
  if (sd(xr) <= 0 || sd(yr) <= 0) return(c(rho=NA_real_,p=NA_real_))
  obs <- unname(cor(xr,yr,method="pearson"))
  blocks <- split(seq_along(source),sf)
  exceed <- 0L
  for (j in seq_len(nperm)) {
    ix <- seq_along(source)
    for (b in blocks) if (length(b)>1) ix[b] <- sample(b,length(b))
    rperm <- suppressWarnings(cor(xr[ix],yr))
    if (is.finite(rperm) && abs(rperm)>=abs(obs)-1e-12) exceed <- exceed + 1L
  }
  c(rho=obs, p=(exceed+1)/(nperm+1))
}
set.seed(20261119L)
cor_rows <- list()
for (cls in c("Generalist","Specialist")) for (v in vars) {
  z <- suppressWarnings(cor.test(md[[cls]],env[[v]],method="spearman",exact=FALSE))
  p <- source_perm_test(md[[cls]],env[[v]],env$Source, nperm=9999L)
  cor_rows[[length(cor_rows)+1L]] <- data.frame(
    N_samples=nrow(md), Class=cls, Variable=v,
    Raw_Spearman_rho=as.numeric(z$estimate), Raw_P=z$p.value,
    Source_adjusted_partial_rank_r=unname(p[["rho"]]),
    Source_blocked_permutation_P=unname(p[["p"]]),
    stringsAsFactors=FALSE
  )
}
class_cor <- do.call(rbind, cor_rows)
class_cor$Raw_BH_q <- p.adjust(class_cor$Raw_P,method="BH")
class_cor$Source_blocked_BH_q <- p.adjust(class_cor$Source_blocked_permutation_P,method="BH")
class_cor$Source_blocked_significant <- class_cor$Source_blocked_BH_q < 0.05
write_tsv(class_cor,file.path(D4,"Figure2D_direct_class_environment_correlations_BH.tsv"))
