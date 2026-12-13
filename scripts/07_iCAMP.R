#!/usr/bin/env Rscript

in_dir <- "data/iCAMP"
out_dir <- "results/iCAMP/recomputed"
if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Move the existing output directory before rerunning: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) {
  d <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                  quote = "", comment.char = "", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8")
  if (nrow(d) == 0L) stop("Empty input: ", path)
  d
}
write_tsv <- function(d, path) {
  write.table(as.data.frame(d, check.names = FALSE), file = path,
              sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = "NA")
}
numeric_matrix <- function(d, label) {
  x <- as.matrix(as.data.frame(lapply(d, function(col) {
    suppressWarnings(as.numeric(as.character(col)))
  }), check.names = FALSE))
  colnames(x) <- names(d)
  storage.mode(x) <- "double"
  if (any(!is.finite(x))) stop("Non-numeric or missing entries in ", label)
  if (any(x < 0)) stop("Negative entries in ", label)
  x
}
stop_if_duplicated <- function(x, label) {
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop("Missing/empty/duplicate identifiers in ", label)
  }
}
process_long <- c("Heterogeneous.Selection", "Homogeneous.Selection",
                  "Dispersal.Limitation", "Homogenizing.Dispersal", "Drift.and.Others")
process_short <- c("HeS", "HoS", "DL", "HD", "DR")
process_lookup <- setNames(process_short, process_long)

# Seven CCS libraries were sequenced under B-series original names.
# Explicit one-to-one mapping; any unmatched CCS station is a fatal error.
ccs_alias <- c(B10 = "C4_04_0m", B1 = "C8_09_0m", B12 = "C4_09_0m",
               B15 = "C3_09_0m", B17 = "C3_02_0m", B5 = "C8_02_0m",
               B9 = "C7_05_0m")

# Match the seven CCS libraries and their environmental metadata in group-file order.
g <- read_tsv(file.path(in_dir, "group.txt"))
if (!all(c("SampleID", "Group") %in% names(g))) stop("group file needs SampleID, Group")
g$SampleID <- trimws(as.character(g$SampleID))
g$Group <- trimws(as.character(g$Group))
stop_if_duplicated(g$SampleID, "group$SampleID")
gccs <- g[g$Group == "CCS", c("SampleID", "Group"), drop = FALSE]
if (nrow(gccs) != 7L) stop("Expected exactly seven CCS samples, got ", nrow(gccs))

e <- read_tsv(file.path(in_dir, "env_data.txt"))
needed <- c("Station", "Latitude", "Longitude", "Source")
if (!all(needed %in% names(e))) stop("env_data.txt is missing: ",
                                    paste(setdiff(needed, names(e)), collapse = ", "))
e$Station <- trimws(as.character(e$Station))
stop_if_duplicated(e$Station, "env_data$Station")
if (!all(gccs$SampleID %in% e$Station)) stop("Missing CCS station in env_data: ",
                                          paste(setdiff(gccs$SampleID, e$Station), collapse = ", "))
eccs <- e[match(gccs$SampleID, e$Station), , drop = FALSE]
meta <- cbind(gccs, eccs[, setdiff(names(eccs), "Station"), drop = FALSE])
rownames(meta) <- meta$SampleID
if (anyNA(meta$Source) || length(unique(meta$Source)) != 1L) {
  stop("CCS-only model requires one nonmissing source study")
}
for (nm in c("Latitude", "Longitude")) {
  meta[[nm]] <- suppressWarnings(as.numeric(meta[[nm]]))
  if (any(!is.finite(meta[[nm]]))) stop("Invalid coordinates: ", nm)
}
if (any(abs(meta$Latitude) > 90 | abs(meta$Longitude) > 180)) {
  stop("Latitude/Longitude outside geographical bounds")
}
env_cols <- c("thetao", "so", "no3")
if (!all(env_cols %in% names(meta))) stop("Missing environment field: ",
                                        paste(setdiff(env_cols, names(meta)), collapse = ", "))
for (nm in env_cols) {
  meta[[nm]] <- suppressWarnings(as.numeric(meta[[nm]]))
  if (any(!is.finite(meta[[nm]])) || sd(meta[[nm]]) == 0) {
    stop("Missing, invalid or constant CCS environmental variable: ", nm)
  }
}

raw <- read_tsv(file.path(in_dir, "02_MAG_relative_abundance_percent.tsv"))
mag_field <- if ("MAG_ID" %in% names(raw)) "MAG_ID" else names(raw)[1L]
mag_ids <- trimws(as.character(raw[[mag_field]]))
stop_if_duplicated(mag_ids, "CoverM MAG IDs")
raw <- raw[, setdiff(names(raw), mag_field), drop = FALSE]
raw_columns <- names(raw)
canonical <- raw_columns
idx <- match(canonical, names(ccs_alias))
canonical[!is.na(idx)] <- unname(ccs_alias[idx[!is.na(idx)]])
stop_if_duplicated(canonical, "CoverM sample IDs after mapping")
if (!all(gccs$SampleID %in% canonical)) {
  stop("CCS samples absent from CoverM: ", paste(setdiff(gccs$SampleID, canonical), collapse = ", "))
}
sel <- match(gccs$SampleID, canonical)
abund <- numeric_matrix(raw[, sel, drop = FALSE], "CCS CoverM abundance")
rownames(abund) <- mag_ids
colnames(abund) <- gccs$SampleID
tr_all <- ape::read.tree(file.path(in_dir, "CCS_MAG_dRep99_bacteria.unrooted.tree"))
if (!inherits(tr_all, "phylo") || anyDuplicated(tr_all$tip.label) ||
    any(!nzchar(tr_all$tip.label))) stop("Invalid/duplicate bacterial tree tips")
if (is.null(tr_all$edge.length) || any(!is.finite(tr_all$edge.length)) ||
    any(tr_all$edge.length < 0)) stop("Bacterial tree lacks valid edge lengths")

# Filter tree-matched MAGs on the original CoverM percentage scale.
shared <- intersect(tr_all$tip.label, rownames(abund))
sub_abund <- abund[shared, , drop = FALSE]
keep <- list(
  primary = shared[rowSums(sub_abund > 0) >= 1L],
  sensitivity = shared[rowSums(sub_abund > 0.05) >= 2L]
)
ids <- gccs$SampleID

# Use the final GTDB classification to link phylogenetic bins to taxonomy.
gtdb_raw <- read_tsv(file.path(in_dir, "CCS_MAG_dRep99.bac120.summary.tsv"))
required_gtdb <- c("user_genome", "classification")
if (!all(required_gtdb %in% names(gtdb_raw))) {
  stop("GTDB summary must contain columns: ",
       paste(required_gtdb, collapse=", "))
}
if (anyDuplicated(gtdb_raw$user_genome)) {
  stop("Duplicated MAG IDs in GTDB summary: user_genome is not unique.")
}

rank_prefix <- c(
  Domain="d__", Phylum="p__", Class="c__", Order="o__",
  Family="f__", Genus="g__", Species="s__"
)
parse_one_gtdb <- function(x) {
  pieces <- strsplit(as.character(x), ";", fixed=TRUE)[[1]]
  ans <- vapply(rank_prefix, function(prefix) {
    hit <- pieces[startsWith(pieces, prefix)]
    if (!length(hit)) return(NA_character_)
    value <- substring(hit[1], nchar(prefix) + 1L)
    if (!nzchar(value)) NA_character_ else value
  }, character(1))
  ans
}
parsed_tax <- as.data.frame(
  t(vapply(gtdb_raw$classification, parse_one_gtdb,
           FUN.VALUE=setNames(rep(NA_character_, length(rank_prefix)),
                              names(rank_prefix)))),
  stringsAsFactors=FALSE, check.names=FALSE
)
tax <- data.frame(
  MAG_ID = as.character(gtdb_raw$user_genome),
  parsed_tax,
  GTDB_full_classification = as.character(gtdb_raw$classification),
  GTDB_classification_method = if ("classification_method" %in% names(gtdb_raw))
    as.character(gtdb_raw$classification_method) else NA_character_,
  GTDB_note = if ("note" %in% names(gtdb_raw))
    as.character(gtdb_raw$note) else NA_character_,
  GTDB_msa_percent = if ("msa_percent" %in% names(gtdb_raw))
    suppressWarnings(as.numeric(gtdb_raw$msa_percent)) else NA_real_,
  GTDB_closest_genome_ANI = if ("closest_genome_ani" %in% names(gtdb_raw))
    suppressWarnings(as.numeric(gtdb_raw$closest_genome_ani)) else NA_real_,
  GTDB_closest_genome_AF = if ("closest_genome_af" %in% names(gtdb_raw))
    suppressWarnings(as.numeric(gtdb_raw$closest_genome_af)) else NA_real_,
  stringsAsFactors=FALSE, check.names=FALSE
)
tax_cols <- names(rank_prefix)
if (any(tax$Domain != "Bacteria", na.rm=TRUE)) {
  stop("The supplied bac120 summary contains non-bacterial MAGs; check the input file.")
}
rownames(tax) <- tax$MAG_ID
clas <- tax[,tax_cols,drop=FALSE]
rownames(clas) <- tax$MAG_ID

# Exhaustive conditional Freedman-Lane QAP over seven sample labels.
haversine <- function(lat,lon) {
  lat <- lat*pi/180; lon <- lon*pi/180
  n <- length(lat); d <- matrix(0,n,n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    h <- sin((lat[i]-lat[j])/2)^2 + cos(lat[i])*cos(lat[j])*sin((lon[i]-lon[j])/2)^2
    d[i,j] <- 6371*2*asin(min(1,sqrt(max(0,h))))
  }
  d
}
upper <- upper.tri(matrix(0,7,7))
geo <- haversine(meta$Latitude,meta$Longitude)
env <- as.matrix(stats::dist(scale(as.matrix(meta[,env_cols,drop=FALSE]))))
loggeo <- log1p(geo)
xg <- as.numeric(loggeo[upper]); xe <- as.numeric(env[upper])
X <- cbind(Intercept=1,Geographic_log1p_km=as.numeric(scale(xg)),
           Environmental_zEuclidean=as.numeric(scale(xe)))
if (qr(X)$rank<ncol(X)) stop("QAP predictors are collinear.")
all_permutations <- function(v) {
  if (length(v)==1L) return(matrix(v,nrow=1L))
  do.call(rbind,lapply(seq_along(v),function(i)cbind(v[i],all_permutations(v[-i]))))
}
perm <- all_permutations(seq_len(7))
if (nrow(perm)!=5040L) stop("Expected 5040 permutations.")

pair_matrix <- function(p,proc) {
  m <- matrix(NA_real_,7,7,dimnames=list(ids,ids))
  for (i in seq_len(nrow(p))) {
    a <- match(p$sample1[i],ids); b <- match(p$sample2[i],ids)
    if (is.na(a)||is.na(b)||a==b) stop("Invalid sample pair.")
    m[a,b] <- m[b,a] <- p[[proc]][i]
  }
  if (any(!is.finite(m[upper]))) stop("Missing pairwise process estimates.")
  diag(m) <- 0
  m
}
sym_upper <- function(v) {
  m <- matrix(0,7,7); m[upper] <- v; m+t(m)
}
qap_one <- function(p,run_name,metric_name) {
  out <- list()
  for (proc in process_long) {
    ymat <- pair_matrix(p,proc)
    y <- as.numeric(ymat[upper])
    for (pred in colnames(X)[-1L]) {
      if (sd(y)<1e-12) {
        out[[length(out)+1L]] <- data.frame(
          Analysis=run_name,Metric=metric_name,Process=proc,
          Abbreviation=process_lookup[[proc]],Predictor=pred,
          Beta_percentage_points_per_SD=NA_real_,P_QAP=NA_real_,BH_q=NA_real_,
          Status="Constant_process_not_testable",N_samples=7,N_pairs=21,
          N_label_permutations=5040)
        next
      }
      j <- match(pred,colnames(X))
      X0 <- X[,-j,drop=FALSE]
      fit <- stats::lm.fit(X,y)
      fit0 <- stats::lm.fit(X0,y)
      beta <- unname(fit$coefficients[j])
      fitted0 <- sym_upper(fit0$fitted.values)
      resid0 <- sym_upper(fit0$residuals)
      xres <- X[,j] - as.vector(X0 %*% stats::lm.fit(X0,X[,j])$coefficients)
      den <- sum(xres^2)
      nullb <- numeric(nrow(perm))
      for (k in seq_len(nrow(perm))) {
        o <- perm[k,]
        yperm <- as.numeric((fitted0+resid0[o,o,drop=FALSE])[upper])
        nullb[k] <- sum(xres*yperm)/den
      }
      pv <- mean(abs(nullb)>=abs(beta)-1e-12)
      out[[length(out)+1L]] <- data.frame(
        Analysis=run_name,Metric=metric_name,Process=proc,
        Abbreviation=process_lookup[[proc]],Predictor=pred,
        Beta_percentage_points_per_SD=100*beta,P_QAP=pv,BH_q=NA_real_,
        Status="TESTED",N_samples=7,N_pairs=21,N_label_permutations=5040)
    }
  }
  d <- do.call(rbind,out)
  ok <- d$Status=="TESTED"
  d$BH_q[ok] <- p.adjust(d$P_QAP[ok],method="BH")
  d$Model <- "Geographic log1p(km) + standardized Euclidean distance (thetao, so, no3)"
  d$Permutation <- "Exhaustive node-label QAP; conditional Freedman-Lane approximation"
  d
}


metric_labels <- c(CbMPDiCBraya = "bMPD_only", CbMNTDiCBraya = "bMNTD_only")

bin_num <- function(x) {
  x <- as.character(x)
  m <- regmatches(x,regexpr("[0-9]+$",x))
  ifelse(nzchar(m),m,x)
}
ptk_to_long <- function(ptk) {
  ptk <- as.data.frame(ptk,check.names=FALSE,stringsAsFactors=FALSE)
  meta_cols <- intersect(c("Method","GroupBasedOn","Group","Index"),names(ptk))
  if (!all(c("Method","Group","Index") %in% names(ptk))) stop("Unexpected Ptk structure.")
  bcols <- setdiff(names(ptk),meta_cols)
  do.call(rbind,lapply(seq_len(nrow(ptk)),function(i) {
    data.frame(Method=ptk$Method[i],Group=ptk$Group[i],Index=as.character(ptk$Index[i]),
      Bin=bin_num(bcols),
      Value=as.character(unlist(ptk[i,bcols,drop=FALSE],use.names=FALSE)),
      stringsAsFactors=FALSE)
  }))
}
matrix_to_long <- function(obj,value_name) {
  d <- as.data.frame(obj,check.names=FALSE,stringsAsFactors=FALSE)
  meta_cols <- intersect(c("Method","GroupBasedOn","Group","Process"),names(d))
  if (!all(c("Method","Group","Process") %in% names(d))) return(NULL)
  bcols <- setdiff(names(d),meta_cols)
  if (!length(bcols)) return(NULL)
  out <- do.call(rbind,lapply(seq_len(nrow(d)),function(i) {
    data.frame(Method=d$Method[i],Group=d$Group[i],Process=as.character(d$Process[i]),
      Bin=bin_num(bcols),
      Value=as.numeric(unlist(d[i,bcols,drop=FALSE],use.names=FALSE)),
      stringsAsFactors=FALSE)
  }))
  names(out)[names(out)=="Value"] <- value_name
  out
}
extract_bins <- function(res, bmap, run_name) {
  if (is.null(res$detail)) stop("Missing detail in ",run_name)
  ib <- iCAMP::icamp.bins(icamp.detail=res$detail,clas=clas,silent=TRUE,
                          boot=FALSE,between.group=FALSE)
  ptk <- ptk_to_long(ib$Ptk)
  pproc <- ptk[ptk$Index %in% c("HeS","HoS","DL","HD","DR"),,drop=FALSE]
  pw <- reshape(pproc[,c("Method","Group","Bin","Index","Value")],
                idvar=c("Method","Group","Bin"),timevar="Index",direction="wide")
  names(pw) <- sub("^Value\\.","Ptk_",names(pw))
  for (nm in grep("^Ptk_",names(pw),value=TRUE)) pw[[nm]] <- 100*as.numeric(pw[[nm]])
  dom <- ptk[ptk$Index=="DominantProcess",c("Method","Group","Bin","Value")]
  names(dom)[4] <- "Bin_dominant_process"
  imp <- ptk[ptk$Index=="DominantProcessImportance",c("Method","Group","Bin","Value")]
  names(imp)[4] <- "Bin_dominant_process_importance_percent"
  imp[[4]] <- 100*as.numeric(imp[[4]])
  bs <- merge(pw,dom,by=c("Method","Group","Bin"),all.x=TRUE)
  bs <- merge(bs,imp,by=c("Method","Group","Bin"),all.x=TRUE)

  bp <- matrix_to_long(ib$BPtk,"BPtk")
  brp <- matrix_to_long(ib$BRPtk,"BRPtk")
  if (!is.null(bp)) {
    bp$BPtk <- 100*bp$BPtk
    bpw <- reshape(bp,idvar=c("Method","Group","Bin"),timevar="Process",direction="wide")
    names(bpw) <- sub("^BPtk\\.","BPtk_",names(bpw))
    bs <- merge(bs,bpw,by=c("Method","Group","Bin"),all.x=TRUE)
  }
  if (!is.null(brp)) {
    brp$BRPtk <- 100*brp$BRPtk
    brpw <- reshape(brp,idvar=c("Method","Group","Bin"),timevar="Process",direction="wide")
    names(brpw) <- sub("^BRPtk\\.","BRPtk_",names(brpw))
    bs <- merge(bs,brpw,by=c("Method","Group","Bin"),all.x=TRUE)
  }
  write_tsv(bs, file.path(out_dir, paste0(run_name, "_bin_process_summary.tsv")))

  bmap$Bin <- as.character(bmap$bin.id.new)
  bs$Bin <- as.character(bs$Bin)
  magtab <- merge(bmap,bs,by="Bin",all.x=TRUE,sort=FALSE)
  tax2 <- tax
  rownames(tax2) <- NULL
  magtab <- merge(magtab,tax2,by="MAG_ID",all.x=TRUE,sort=FALSE)
  magtab$Interpretation <- "Bin-level process profile inherited by MAG membership; not an individual-MAG process estimate."
  if (run_name == "primary") {
    profile <- magtab[grepl("^CbMNTDiC", magtab$Method), , drop = FALSE]
    write_tsv(profile, file.path(out_dir, "primary_MAG_to_bin_process_bMNTD.tsv"))
  }
}

prepare_community <- function(keep_ids) {
  # Prune and normalize separately for each MAG set.
  tree <- ape::keep.tip(tr_all, keep_ids)
  selected <- t(abund[tree$tip.label, ids, drop = FALSE])
  if (any(rowSums(selected) <= 0)) stop("Zero retained abundance in a CCS sample")
  list(tree = tree, comm = sweep(selected, 1, rowSums(selected), "/"))
}

run_icamp <- function(run_name, tr, comm) {
  run_dir <- file.path(out_dir, run_name)
  work_dir <- file.path(run_dir, ".work")
  pd_dir <- file.path(work_dir, "pd_big")
  dir.create(pd_dir, recursive = TRUE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

  pd <- iCAMP::pdist.big(tree = tr, wd = pd_dir, nworker = 8L, memory.G = 16)
  set.seed(20261119L)
  result <- iCAMP::icamp.big(
    comm = comm, tree = tr, pd.desc = pd$pd.file, pd.spname = pd$tip.label,
    pd.wd = pd$pd.wd, rand = 1000L, prefix = paste0("CCS_", run_name),
    ds=0.2, pd.cut=NA, sp.check=TRUE,
    phylo.rand.scale="within.bin", taxa.rand.scale="across.all",
    phylo.metric="both", sig.index="Confidence",
    bin.size.limit=12L,
    nworker=8L,memory.G=16,
    rtree.save=FALSE, detail.save=TRUE, qp.save=FALSE,
    detail.null=FALSE, ignore.zero=TRUE, output.wd=work_dir,
    correct.special=TRUE, unit.sum=rowSums(comm),
    special.method="depend", ses.cut=1.96, rc.cut=0.95,
    conf.cut=0.975,omit.option="no",meta.ab=NULL,
    taxo.metric="bray",transform.method=NULL,logbase=2,dirichlet=TRUE,
    d.cut.method="maxpd",temp.save=TRUE,N.forloop=150
  )
  # Record the retained output location after removing the calculation scratch files.
  result$detail$setting$output.wd <- run_dir
  saveRDS(result, file.path(run_dir, "icamp_result.rds"))
  result
}

summarize_run <- function(res, run_name) {
  run_dir <- file.path(out_dir, run_name)
  spbin <- as.data.frame(res$detail$taxabin$sp.bin, check.names = FALSE)
  bmap <- data.frame(MAG_ID = rownames(spbin), spbin, check.names = FALSE)
  write_tsv(bmap, file.path(run_dir, "MAG_phylogenetic_bin_assignments.tsv"))
  extract_bins(res, bmap, run_name)

  # Summarize the two metric-specific, mutually exclusive process profiles.
  summaries <- list()
  tests <- list()
  for (mn in names(metric_labels)) {
    lab <- unname(metric_labels[mn])
    p <- as.data.frame(res[[mn]], check.names = FALSE, stringsAsFactors = FALSE)
    names(p)[1:2] <- c("sample1", "sample2")
    for (proc in process_long) p[[proc]] <- as.numeric(p[[proc]])
    contributions <- as.matrix(p[, process_long, drop = FALSE])
    p$Sum_of_five_process_contributions <- rowSums(contributions)
    p$Process_categories_mutually_exclusive <- TRUE
    if (nrow(p) != choose(length(ids), 2L) || any(!is.finite(contributions)) ||
        any(abs(p$Sum_of_five_process_contributions - 1) > 0.02)) {
      stop("Invalid pairwise process contributions for ", run_name, " / ", lab)
    }
    write_tsv(p, file.path(out_dir, paste0(run_name, "_", lab, "_pairwise_processes.tsv")))
    summaries[[lab]] <- data.frame(
      Analysis = run_name, Metric = lab, Metric_object = mn,
      Process = process_long, Abbreviation = process_short,
      Mean_percent = vapply(process_long, function(proc) 100 * mean(p[[proc]]), numeric(1)),
      Median_percent = 100 * apply(contributions, 2, median),
      Min_percent = 100 * apply(contributions, 2, min),
      Max_percent = 100 * apply(contributions, 2, max),
      Mean_sum_of_five_process_contributions_percent = 100 * mean(p$Sum_of_five_process_contributions),
      Median_sum_of_five_process_contributions_percent = 100 * median(p$Sum_of_five_process_contributions),
      Process_categories_mutually_exclusive = TRUE,
      N_pairs_with_sum_over_100 = sum(p$Sum_of_five_process_contributions > 1 + 1e-8),
      N_samples = length(ids), N_pairs = nrow(p), N_MAGs = nrow(bmap)
    )
    tests[[lab]] <- qap_one(p, run_name, lab)
  }
  list(summary = do.call(rbind, summaries), qap = do.call(rbind, tests))
}

runs <- lapply(names(keep), function(run_name) {
  prepared <- prepare_community(keep[[run_name]])
  res <- run_icamp(run_name, prepared$tree, prepared$comm)
  summarize_run(res, run_name)
})
write_tsv(do.call(rbind, lapply(runs, "[[", "summary")),
          file.path(out_dir, "ALL_metric_process_summaries.tsv"))
write_tsv(do.call(rbind, lapply(runs, "[[", "qap")),
          file.path(out_dir, "ALL_metric_QAP_results_BH.tsv"))
