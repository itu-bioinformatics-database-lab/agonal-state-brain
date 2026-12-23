#!/usr/bin/env Rscript
# 03c_mgp_scores.R - cell-type composition covariates by marker gene profiles (MGP; Mancarci et al. 2017, eNeuro).
#
# Why: bulk RNA-seq and snRNA-seq come from different tissue pieces of the same brain; measured snRNA proportions do not
# measure the composition of the bulk piece (03b: four methods plateaued at rho 0.15-0.50 against a sampling ceiling of
# 0.89-0.99). The covariate must describe the bulk sample itself, so methods are judged by internal consistency.
#
# For each cell group: candidate markers = top-N snRNA-specific genes (specificity = group CPM / max other group CPM,
# from all individuals). Within each bulk data set: log2 CPM, genes standardized; markers whose loading on the first
# principal component of the marker set is negative are removed (MGP rule); the score is PC1 of the remaining markers,
# signed to correlate positively with their mean expression.
# Choice of N per group (grid 10, 25, 50, 100, 200): the N that maximizes split-half reliability in ROSMAP DLPFC
# (markers randomly split in two halves 100 times; Spearman-Brown corrected correlation of the half-scores). This uses
# no measured proportions and no outcome.
# Reported (not used for choices): reliability in every data set; agreement with measured snRNA proportions (ROSMAP
# DLPFC individuals with both data types); agreement between methods.
# Output: data/<set>/cell_scores.tsv (one column per group), results/03c_mgp/ and results/03c_mgp.tar.gz
# Run from ~/pmbrain:  Rscript code/03c_mgp_scores.R

suppressPackageStartupMessages({ library(data.table) })
set.seed(20261015)
OUT <- "results/03c_mgp"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
REP <- file.path(OUT, "report.txt"); if (file.exists(REP)) invisible(file.remove(REP))
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = REP, append = TRUE) }

GROUPS <- list(Excitatory = "Excitatory_Neurons", Inhibitory = "Inhibitory_Neurons", Astrocyte = "Astrocyte",
               Oligodendrocyte = "Oligodendrocytes", OPC = "OPCs", Microglia = c("Microglia", "Macrophages", "Monocytes"),
               Vascular = c("Endothelial", "Pericytes", "Fibroblast", "SMC"))
MEASURED_COL <- c(Excitatory = "Excitatory Neurons", Inhibitory = "Inhibitory Neurons", Astrocyte = "Astrocyte",
                  Oligodendrocyte = "Oligodendrocytes", OPC = "OPCs", Microglia = "Microglia", Vascular = "Vascular Niche")
CORTICAL <- c("GTEx__Brain_Frontal_Cortex_BA9", "GTEx__Brain_Cortex", "GTEx__Brain_Anterior_cingulate_cortex_BA24",
              "ROSMAP__DLPFC", "ROSMAP__ACC", "ROSMAP__PCC", "Mayo__TCX",
              "MSBB__frontal_pole", "MSBB__inferior_frontal_gyrus", "MSBB__superior_temporal_gyrus", "MSBB__parahippocampal_gyrus")
NGRID <- c(10, 25, 50, 100, 200); NSPLIT <- 100; G <- names(GROUPS)

# ---------------------------------------------------------------- snRNA specificity ranking (all individuals)
map <- fread("data/genes/symbol_to_ensembl.tsv", na.strings = "")[!is.na(ensembl) & in_bulk_counts == TRUE]
read_pb <- function(ct) { x <- fread(sprintf("data/snrna/pseudobulk__%s.tsv.gz", ct), na.strings = ""); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }
prof <- sapply(GROUPS, function(cts) {
  tot <- Reduce(function(a, b) { g <- union(names(a), names(b)); x <- setNames(numeric(length(g)), g); x[names(a)] <- x[names(a)] + a; x[names(b)] <- x[names(b)] + b; x },
                lapply(cts, function(ct) rowSums(read_pb(ct))))
  tot <- tot[names(tot) %in% map$symbol]; names(tot) <- map$ensembl[match(names(tot), map$symbol)]; tot
}, simplify = FALSE)
genes_sn <- Reduce(intersect, lapply(prof, names))
R <- sapply(prof, function(x) { x <- x[genes_sn]; x / sum(x) * 1e6 })
spec <- sapply(G, function(k) R[, k] / (apply(R[, G != k, drop = FALSE], 1, max) + 1))
rank_k <- lapply(setNames(G, G), function(k) names(sort(spec[R[, k] >= 1, k], decreasing = TRUE)))   # expressed in the group (CPM >= 1)

# ---------------------------------------------------------------- MGP score
bulk_z <- function(set) {
  y <- readRDS(file.path("data", set, "dge.rds"))
  lib <- y$samples$lib.size * y$samples$norm.factors
  L <- t(log2(t(t(y$counts) / lib * 1e6) + 1))
  Z <- scale(L); Z[is.na(Z)] <- 0
  list(Z = Z, samples = y$samples)
}
mgp <- function(Z, markers) {
  m <- intersect(markers, colnames(Z)); if (length(m) < 3) return(list(score = rep(NA_real_, nrow(Z)), used = m))
  for (it in 1:5) {                                                    # MGP: drop markers with negative PC1 loading, refit
    p <- prcomp(Z[, m, drop = FALSE], center = TRUE, scale. = FALSE)
    ld <- p$rotation[, 1]; if (sum(ld) < 0) ld <- -ld
    keep <- names(ld)[ld > 0]; if (length(keep) == length(m) || length(keep) < 3) break; m <- keep
  }
  p <- prcomp(Z[, m, drop = FALSE], center = TRUE, scale. = FALSE); s <- p$x[, 1]
  if (cor(s, rowMeans(Z[, m, drop = FALSE])) < 0) s <- -s
  list(score = s, used = m)
}
split_half <- function(Z, markers) {
  m <- intersect(markers, colnames(Z)); if (length(m) < 6) return(NA_real_)
  r <- replicate(NSPLIT, { a <- sample(m, floor(length(m) / 2)); b <- setdiff(m, a)
                           cor(mgp(Z, a)$score, mgp(Z, b)$score, method = "spearman") })
  r <- mean(r, na.rm = TRUE); 2 * r / (1 + r)                         # Spearman-Brown
}

# ---------------------------------------------------------------- choose N per group by reliability in ROSMAP DLPFC
D <- bulk_z("ROSMAP__DLPFC")
rel <- rbindlist(lapply(G, function(k) rbindlist(lapply(NGRID, function(N) data.table(group = k, N = N, reliability = split_half(D$Z, rank_k[[k]][1:N]))))))
fwrite(rel, file.path(OUT, "reliability_by_N_ROSMAP_DLPFC.tsv"), sep = "\t")
best <- rel[, .SD[which.max(reliability)], by = group]
say("N per group (max split-half reliability, ROSMAP DLPFC): %s", paste(sprintf("%s N=%d (rel %.2f)", best$group, best$N, best$reliability), collapse = " | "))
NSEL <- setNames(best$N, best$group)

# ---------------------------------------------------------------- reported validation: agreement with measured proportions
measured <- fread("data/snrna/proportions_major.tsv"); setnames(measured, 1, "individual")
Pm <- as.matrix(measured[, MEASURED_COL, with = FALSE]); rownames(Pm) <- measured$individual; colnames(Pm) <- G
s2i <- setNames(as.character(D$samples$individualID), rownames(D$samples))
ov <- intersect(unname(s2i), rownames(Pm)); samp <- setNames(names(s2i), s2i)[ov]
agree <- sapply(G, function(k) cor(mgp(D$Z, rank_k[[k]][1:NSEL[k]])$score[match(samp, rownames(D$Z))], Pm[ov, k], method = "spearman"))
say("REPORTED: agreement with measured snRNA proportions (different tissue piece), ROSMAP DLPFC n=%d: %s", length(ov),
    paste(sprintf("%s %.2f", G, agree), collapse = " | "))
fwrite(data.table(group = G, rho_with_measured = agree), file.path(OUT, "agreement_with_measured.tsv"), sep = "\t")

# ---------------------------------------------------------------- every cortical set
allrel <- list(); used_out <- list()
for (set in CORTICAL) {
  if (!file.exists(file.path("data", set, "dge.rds"))) { say("  %s: not found, skipped", set); next }
  Ds <- if (set == "ROSMAP__DLPFC") D else bulk_z(set)
  res <- lapply(G, function(k) mgp(Ds$Z, rank_k[[k]][1:NSEL[k]]))
  S <- sapply(res, `[[`, "score"); colnames(S) <- G
  fwrite(data.table(sample = rownames(Ds$Z), S), file.path("data", set, "cell_scores.tsv"), sep = "\t")
  r <- sapply(G, function(k) split_half(Ds$Z, rank_k[[k]][1:NSEL[k]]))
  allrel[[set]] <- data.table(set = set, group = G, reliability = r, markers_used = sapply(res, function(x) length(x$used)), markers_candidate = NSEL[G])
  used_out[[set]] <- rbindlist(lapply(seq_along(G), function(i) data.table(set = set, group = G[i], gene = res[[i]]$used)))
  cc <- cor(S, method = "spearman"); off <- cc[upper.tri(cc)]
  say("  %-45s n=%4d | split-half reliability: %s | max |rho| between groups %.2f", set, nrow(S),
      paste(sprintf("%s %.2f", G, r), collapse = ", "), max(abs(off)))
}
fwrite(rbindlist(allrel), file.path(OUT, "reliability_all_sets.tsv"), sep = "\t")
fwrite(rbindlist(used_out), file.path(OUT, "markers_used.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
owd <- setwd("results"); tar("03c_mgp.tar.gz", files = "03c_mgp", compression = "gzip", tar = "internal"); setwd(owd)
say("ARCHIVE for upload: results/03c_mgp.tar.gz")
