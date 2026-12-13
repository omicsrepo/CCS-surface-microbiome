#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))
script_dir <- "data/functional"
output <- "results/functional/markers"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

read_input <- function(path, ...) fread(path, data.table = FALSE, ...)
write_table <- function(x, stage, name) {
  fwrite(x, file.path(output, name), sep = "\t", na = "NA", quote = "auto")
}
write_matrix <- function(x, stage, name, key) {
  d <- as.data.frame(x, check.names = FALSE)
  d[[key]] <- rownames(x)
  write_table(d[c(key, colnames(x))], stage, name)
}
check <- function(ok, msg) {
  if (!isTRUE(ok)) stop(msg, call. = FALSE)
}
unique_ids <- function(ids, context) {
  check(length(ids) > 0 && !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids),
        paste("Missing, blank, or duplicate IDs in", context))
}
same_ids <- function(left, right, context) {
  check(setequal(left, right), paste0(context, ". Missing: ",
        paste(setdiff(right, left), collapse = ", "), ". Extra: ",
        paste(setdiff(left, right), collapse = ", ")))
}

markers <- read_input(file.path(script_dir, "marker_genes_ccs.tsv"))
meta <- read_input(file.path(script_dir, "sample_mapping_audit.tsv"))
taxonomy <- read_input(file.path(script_dir, "MAG_taxonomy_audit.tsv"))

# Match the original CheckM2 selection, DRAM profiles and CoverM percentages.
inputs <- lapply(c(99L, 95L), function(ani) {
  label <- paste0(ani, "ANI")
  q <- read_input(file.path(script_dir, paste0(ani, "ANI_HQ90_5_MAG_manifest.tsv")))
  ids <- q$MAG_ID[q$Completeness >= 90 & q$Contamination < 5]
  tag <- paste0(label, "_HQ", length(ids))
  cover_file <- if (ani == 99L) {
    "data/iCAMP/02_MAG_relative_abundance_percent.tsv"
  } else {
    file.path(script_dir, "95ANI_02_MAG_relative_abundance_percent.tsv")
  }
  cover <- read_input(cover_file)
  A <- t(as.matrix(cover[match(ids, cover$MAG_ID), meta$raw_station]))
  colnames(A) <- ids
  folder <- file.path(script_dir, label)
  k <- read_input(file.path(folder, "05_MAG_KO_presence_absence.tsv"))
  ko <- as.matrix(k[match(ids, k$MAG_ID), -1L, drop = FALSE])
  rownames(ko) <- ids
  genes <- read_input(file.path(folder, "01_DRAM_all_genes.tsv.gz"), colClasses = "character")
  long <- read_input(file.path(folder, "03_MAG_KO_long.tsv.gz"))
  tax <- taxonomy[taxonomy$ANI == label, , drop = FALSE]
  stopifnot(!anyNA(A), !anyNA(ko), all(ids %in% tax$MAG_ID))
  list(ani = label, tag = tag, A = A, taxonomy = tax,
       annotation = list(genes = genes, long = long, ko = ko))
})
qc <- list(meta = meta, markers = markers, inputs = inputs)

match_markers <- function(qc) {
  rules <- read_input(file.path(script_dir, "marker_evidence_rules.tsv"), colClasses = "character")
  unique_ids(rules$Marker, "marker evidence rules")
  same_ids(rules$Marker, qc$markers$Marker, "Marker evidence rules vs definitions")
  rules <- rules[match(qc$markers$Marker, rules$Marker), ]
  check(nrow(rules) == 49L, "Missing marker evidence rule")
  write_table(cbind(qc$markers, rules[-1]), 2, "marker_evidence_rules_used.tsv")
  split <- function(x) strsplit(ifelse(is.na(x), "", x), ",", fixed = TRUE)[[1]]
  normalize <- function(x) trimws(gsub("[[:space:]]+", " ", gsub("-", " ", tolower(x), fixed = TRUE)))
  results <- lapply(qc$inputs, function(input) {
    an <- input$annotation
    genes <- as.data.table(an$genes)
    long <- as.data.table(an$long)
    pa <- matrix(0L, nrow(an$ko), nrow(qc$markers),
                 dimnames = list(rownames(an$ko), qc$markers$Marker))
    texts <- lapply(c("kegg_hit", "pfam_hits", "cazy_hits", "peptidase_hit"), function(field) {
      x <- genes[[field]]
      x[is.na(x)] <- ""
      tolower(x)
    })
    names(texts) <- c("kegg_hit", "pfam_hits", "cazy_hits", "peptidase_hit")
    # Strip trailing EC metadata only. Product comparisons still require complete names.
    products <- lapply(texts, function(x) normalize(sub(" *\\[ec:[^]]+\\] *$", "", x)))
    for (i in seq_len(nrow(qc$markers))) {
      m <- qc$markers[i, ]
      r <- rules[i, ]
      terms <- strsplit(m$Pattern, "|", fixed = TRUE)[[1]]
      input_KO <- grep("^K[0-9]{5}$", terms, value = TRUE)
      validated <- split(r$Verified_KOs)
      excluded <- split(r$Excluded_KOs)
      check(all(input_KO %in% c(validated, excluded)), paste("Unaudited input KO for", m$Marker))
      hit <- long[KO_ID %in% validated, .(MAG_ID, Gene_ID, Evidence = KO_ID,
                                        Description = DRAM_description)]
      hit[, Match_type := ifelse(Evidence %in% input_KO, "exact_pattern_KO", "verified_marker_KO")]
      # A symbol must occupy an annotation field or a formal leading symbol position.
      symbols <- terms[!terms %in% input_KO & !grepl(" ", terms, fixed = TRUE)]
      for (token in tolower(symbols)) {
        text_match <- lapply(texts, function(x) x == token | startsWith(x, paste0(token, "; ")))
        at <- which(Reduce("|", text_match))
        if (length(at)) {
          detail <- genes[at, .(MAG_ID, Gene_ID, Description = kegg_hit)]
          detail[, `:=`(Evidence = token, Match_type = if (token == tolower(m$Marker))
                         "exact_symbol" else "defined_synonym")]
          hit <- rbindlist(list(hit, detail), use.names = TRUE)
        }
      }
      # Only whole, subtype-specific supplied product names are used as fallback.
      # Broad family descriptions require orthology or explicit gene-symbol evidence.
      product_terms <- terms[grepl(" ", terms, fixed = TRUE)]
      if (m$Marker %in% c("SUOX", "phoA", "tonB", "phrB", "sodA", "cspA", "desA"))
        product_terms <- character()
      for (term in normalize(product_terms)) {
        at <- which(Reduce("|", lapply(products, function(x) x == term)))
        if (length(at)) {
          detail <- genes[at, .(MAG_ID, Gene_ID, Description = kegg_hit)]
          detail[, `:=`(Evidence = term, Match_type = "exact_product")]
          hit <- rbindlist(list(hit, detail), use.names = TRUE)
        }
      }
      bad <- unique(long[KO_ID %in% excluded, .(MAG_ID, Gene_ID, KO_ID, DRAM_description)])
      rejected <- hit[Match_type %in% c("exact_symbol", "defined_synonym", "exact_product")]
      if (nrow(bad) && nrow(rejected)) {
        hit <- hit[!(Match_type %in% c("exact_symbol", "defined_synonym", "exact_product") &
                       paste(MAG_ID, Gene_ID) %in% paste(bad$MAG_ID, bad$Gene_ID))]
      }
      priority <- c("exact_pattern_KO", "verified_marker_KO", "exact_symbol",
                    "defined_synonym", "exact_product")
      hit <- unique(hit[order(match(Match_type, priority), Evidence)], by = c("MAG_ID", "Gene_ID"))
      pa[unique(hit$MAG_ID), m$Marker] <- 1L
    }
    write_matrix(pa, 2, paste0("MAG_marker_presence_absence_", input$tag, ".tsv"), "MAG_ID")
    list(pa = pa, summary = data.frame(ANI = input$ani, qc$markers,
      Carrier_MAGs = colSums(pa), MAGs_screened = nrow(pa), row.names = NULL))
  })
  write_table(rbindlist(lapply(results, `[[`, "summary")), 2, "marker_annotation_summary.tsv")
  lapply(results, `[[`, "pa")
}

taxon_framework <- function(input, qc, pa) {
  ids <- rownames(pa)
  classes <- input$taxonomy$Class[match(ids, input$taxonomy$MAG_ID)]
  same_ids(colnames(input$A), ids, "Abundance and marker MAGs")
  A <- input$A[, ids, drop = FALSE]
  class_groups <- split(seq_along(ids), classes)
  occ <- rbindlist(lapply(names(class_groups), function(class_name) {
    i <- class_groups[[class_name]]
    data.frame(Class = class_name, Marker = colnames(pa), Class_MAGs = length(i),
               Carrier_MAGs = colSums(pa[i, , drop = FALSE]))
  }))
  occ[, `:=`(Occurrence = Carrier_MAGs / Class_MAGs, Main_figure = Class_MAGs >= 3L,
             Category = qc$markers$Category[match(Marker, qc$markers$Marker)])]
  sample <- rbindlist(lapply(names(class_groups), function(class_name) {
    i <- class_groups[[class_name]]
    potential <- A[, i, drop = FALSE] %*% pa[i, , drop = FALSE]
    data.frame(Class = class_name, SampleID = rep(rownames(A), ncol(pa)),
               Marker = rep(colnames(pa), each = nrow(A)), Weighted_potential = c(potential))
  }))
  sample[, `:=`(Station = qc$meta$Station[match(SampleID, qc$meta$raw_station)],
                Region = qc$meta$Region[match(SampleID, qc$meta$raw_station)],
                Source = qc$meta$Source[match(SampleID, qc$meta$raw_station)])]
  regional <- sample[, .(Mean_potential = mean(Weighted_potential), n_samples = .N),
                     by = .(Class, Marker, Region)]
  regional <- merge(regional, occ, by = c("Class", "Marker"))
  contrast <- sample[, .(CCS_mean = mean(Weighted_potential[Region == "CCS"]),
                         Reference_mean = mean(Weighted_potential[Region != "CCS"])),
                     by = .(Class, Marker)]
  contrast[, CCS_minus_reference := CCS_mean - Reference_mean]
  contrast <- merge(contrast, occ, by = c("Class", "Marker"))
  ref <- regional[Region != "CCS"]
  ref <- merge(ref, regional[Region == "CCS", .(Class, Marker, CCS_mean = Mean_potential)],
               by = c("Class", "Marker"))
  ref[, CCS_minus_region := CCS_mean - Mean_potential]
  for (name in c("occ", "sample", "regional", "contrast", "ref")) {
    prefix <- c(occ = "class_marker_occurrence", sample = "sample_class_marker_potential",
                regional = "region_class_marker_potential", contrast = "CCS_vs_pooled_reference_class_marker",
                ref = "CCS_vs_each_reference_region_class_marker")
    write_table(get(name), 3, paste0(prefix[name], "_", input$tag, ".tsv"))
  }
  expected <- A %*% pa
  summed <- sample[, .(Weighted_potential = sum(Weighted_potential)), by = .(SampleID, Marker)]
  reconstructed <- with(summed, Weighted_potential[match(
    paste(rep(rownames(expected), ncol(expected)), rep(colnames(expected), each = nrow(expected))),
    paste(SampleID, Marker))])
  check(max(abs(c(expected) - reconstructed)) < 1e-10, "Class totals do not reproduce marker potential")
  list(occ = occ, regional = regional, contrast = contrast)
}


presence <- match_markers(qc)
for (i in seq_along(inputs)) {
  input <- inputs[[i]]
  write_matrix(input$annotation$ko, 4, paste0("MAG_KO_presence_absence_", input$tag, ".tsv"), "MAG_ID")
  taxon_framework(input, qc, presence[[i]])
}
