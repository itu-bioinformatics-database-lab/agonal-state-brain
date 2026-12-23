#!/usr/bin/env Rscript
# 03b_deconvolution.R - cell-type composition of every cortical bulk data set, validated against measured proportions.
#
# Reference: ROSMAP DLPFC single-nucleus pseudobulk (02), 7 groups. Method: dtangle (primary), NNLS on markers (sensitivity).
# 1. SELF-CHECK on in-silico bulk: for held-out individuals, the sum of their pseudobulk over all groups is a bulk sample
#    whose true mRNA proportions are known; dtangle must recover them (Pearson r >= 0.5 for every group: an implementation
#    test - a misused call gives r near 0) or the job stops; r and mean absolute error are reported for every group.
# 2. LEAKAGE-FREE VALIDATION on real bulk: individuals split at random into two halves; reference from one half, estimates
#    for the other half's ROSMAP DLPFC bulk samples compared with their measured nuclei proportions; then swapped.
#    Primary metric: Spearman correlation across individuals (independent of the mRNA-to-nuclei conversion).
#    mRNA proportions are converted to nuclei proportions with the mean UMIs per nucleus of each group (from 02).
# 3. Final reference from all individuals applied to every cortical bulk set -> data/<set>/cell_props.tsv
# Sensitivity: number of markers per group over {25, 50, 100, 200, 500}; NNLS.
# Run from ~/pmbrain:  Rscript code/03b_deconvolution.R

suppressPackageStartupMessages({ library(data.table); library(dtangle); library(nnls) })
set.seed(20261014)
OUT <- "results/03b_deconv"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
REP <- file.path(OUT, "report.txt"); if (file.exists(REP)) file.remove(REP)
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = REP, append = TRUE) }

GROUPS <- list(Excitatory = "Excitatory_Neurons", Inhibitory = "Inhibitory_Neurons", Astrocyte = "Astrocyte",
               Oligodendrocyte = "Oligodendrocytes", OPC = "OPCs", Microglia = c("Microglia", "Macrophages", "Monocytes"),
               Vascular = c("Endothelial", "Pericytes", "Fibroblast", "SMC"))
MEASURED_COL <- c(Excitatory = "Excitatory Neurons", Inhibitory = "Inhibitory Neurons", Astrocyte = "Astrocyte",
                  Oligodendrocyte = "Oligodendrocytes", OPC = "OPCs", Microglia = "Microglia", Vascular = "Vascular Niche")
CORTICAL <- c("GTEx__Brain_Frontal_Cortex_BA9", "GTEx__Brain_Cortex", "GTEx__Brain_Anterior_cingulate_cortex_BA24",
              "ROSMAP__DLPFC", "ROSMAP__ACC", "ROSMAP__PCC", "Mayo__TCX",
              "MSBB__frontal_pole", "MSBB__inferior_frontal_gyrus", "MSBB__superior_temporal_gyrus", "MSBB__parahippocampal_gyrus")
MARKER_GRID <- c(25, 50, 100, 200, 500)

# ---------------------------------------------------------------- inputs
map <- fread("data/genes/symbol_to_ensembl.tsv", na.strings = "")
map <- map[!is.na(ensembl) & in_bulk_counts == TRUE]
read_pb <- function(ct) {
  f <- sprintf("data/snrna/pseudobulk__%s.tsv.gz", ct)
  x <- fread(f, na.strings = "")
  m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m
}
group_counts <- lapply(GROUPS, function(cts) {
  ms <- lapply(cts, read_pb)
  genes <- Reduce(union, lapply(ms, rownames)); inds <- Reduce(union, lapply(ms, colnames))
  out <- matrix(0, length(genes), length(inds), dimnames = list(genes, inds))
  for (m in ms) out[rownames(m), colnames(m)] <- out[rownames(m), colnames(m)] + m
  keep <- rownames(out) %in% map$symbol
  out <- out[keep, , drop = FALSE]
  rownames(out) <- map$ensembl[match(rownames(out), map$symbol)]
  out
})
genes_sn <- Reduce(intersect, lapply(group_counts, rownames))
group_counts <- lapply(group_counts, function(m) m[genes_sn, , drop = FALSE])
cells <- fread("data/snrna/cells_per_group.tsv")
cells <- cells[individual != "__unannotated__"]
cells_g <- rbindlist(lapply(names(GROUPS), function(g) cells[cell_type %in% GROUPS[[g]], .(n = sum(n_cells)), by = individual][, group := g]))
measured <- fread("data/snrna/proportions_major.tsv"); setnames(measured, 1, "individual")
inds_all <- Reduce(intersect, lapply(group_counts, colnames))
say("reference genes (mapped, shared by all groups): %d; individuals with every group: %d", length(genes_sn), length(inds_all))

ref_from <- function(inds) {
  # log2(CPM + 1) profile per group (rows = groups) and mean UMIs per nucleus per group
  prof <- sapply(group_counts, function(m) { s <- rowSums(m[, intersect(colnames(m), inds), drop = FALSE]); s / sum(s) * 1e6 })
  umi <- sapply(names(GROUPS), function(g) {
    tot <- sum(group_counts[[g]][, intersect(colnames(group_counts[[g]]), inds), drop = FALSE])
    tot / sum(cells_g[group == g & individual %in% inds, n])
  })
  list(log = t(log2(prof + 1)), lin = t(prof), umi = umi)
}
to_nuclei <- function(p, umi) { q <- sweep(p, 2, umi[colnames(p)], "/"); q / rowSums(q) }

run_dtangle <- function(Ylog, ref, n_markers = NULL) {
  g <- intersect(colnames(Ylog), colnames(ref$log))
  fit <- if (is.null(n_markers)) dtangle(Y = Ylog[, g, drop = FALSE], references = ref$log[, g], data_type = "rna-seq")
         else dtangle(Y = Ylog[, g, drop = FALSE], references = ref$log[, g], data_type = "rna-seq", n_markers = n_markers)
  est <- fit$estimates; colnames(est) <- rownames(ref$log); est
}
run_nnls <- function(Ylin, ref, n = 100) {
  g <- intersect(colnames(Ylin), colnames(ref$lin)); R <- ref$lin[, g]
  ratio <- sapply(rownames(R), function(k) R[k, ] / (apply(R[rownames(R) != k, , drop = FALSE], 2, max) + 1))
  mk <- unique(unlist(lapply(colnames(ratio), function(k) names(sort(ratio[, k], decreasing = TRUE))[1:n])))
  est <- t(apply(Ylin[, mk, drop = FALSE], 1, function(y) { b <- coef(nnls(t(R[, mk]), y)); b / max(sum(b), 1e-12) }))
  colnames(est) <- rownames(R); est
}
bulk_matrix <- function(set) {
  y <- readRDS(file.path("data", set, "dge.rds"))
  lib <- y$samples$lib.size * y$samples$norm.factors
  cpm <- t(t(y$counts) / lib * 1e6)
  list(log = t(log2(cpm + 1)), lin = t(cpm), samples = y$samples)
}

# ---------------------------------------------------------------- 1. self-check on in-silico bulk (known proportions)
half <- sample(inds_all, floor(length(inds_all) / 2)); other <- setdiff(inds_all, half)
refA <- ref_from(half)
insil <- sapply(other, function(i) rowSums(sapply(group_counts, function(m) m[, i])))
true_mrna <- t(sapply(other, function(i) { s <- sapply(group_counts, function(m) sum(m[, i])); s / sum(s) }))
insil_cpm <- t(t(insil) / colSums(insil) * 1e6)
est <- run_dtangle(t(log2(insil_cpm + 1)), refA)
chk <- sapply(colnames(true_mrna), function(k) cor(true_mrna[, k], est[other, k]))
mae <- sapply(colnames(true_mrna), function(k) mean(abs(true_mrna[, k] - est[other, k])))
say("SELF-CHECK in-silico bulk (%d held-out individuals): Pearson r per group: %s", length(other),
    paste(sprintf("%s %.3f", names(chk), chk), collapse = ", "))
say("SELF-CHECK mean absolute error of mRNA proportions per group: %s", paste(sprintf("%s %.3f", names(mae), mae), collapse = ", "))
fwrite(data.table(group = names(chk), r = chk, mean_abs_error = mae), file.path(OUT, "selfcheck_insilico.tsv"), sep = "\t")
# This check detects implementation errors (a misused call gives r near 0 or negative); performance is assessed in step 2.
if (any(chk < 0.5)) stop("SELF-CHECK FAILED: dtangle does not recover known proportions of in-silico bulk (r < 0.5)")

# ---------------------------------------------------------------- 2. leakage-free validation on real ROSMAP DLPFC bulk
B <- bulk_matrix("ROSMAP__DLPFC")
sid2ind <- setNames(as.character(B$samples$individualID), rownames(B$samples))
val <- list()
for (fold in 1:2) {
  ref_inds <- if (fold == 1) half else other
  test_inds <- setdiff(inds_all, ref_inds)
  ref <- ref_from(ref_inds)
  samp <- names(sid2ind)[sid2ind %in% test_inds]
  for (nm in c(list(NULL), as.list(MARKER_GRID))) {
    lab <- if (is.null(nm)) "dtangle_default" else sprintf("dtangle_%d_markers", nm)
    e <- to_nuclei(run_dtangle(B$log[samp, , drop = FALSE], ref, nm), ref$umi)
    val[[length(val) + 1]] <- data.table(fold = fold, method = lab, sample = samp, individual = sid2ind[samp], e)
  }
  e <- to_nuclei(run_nnls(B$lin[samp, , drop = FALSE], ref), ref$umi)
  val[[length(val) + 1]] <- data.table(fold = fold, method = "NNLS_100_markers", sample = samp, individual = sid2ind[samp], e)
}
val <- rbindlist(val)
fwrite(val, file.path(OUT, "validation_estimates.tsv"), sep = "\t")
mm <- merge(melt(val, id.vars = c("fold", "method", "sample", "individual"), variable.name = "group", value.name = "estimated"),
            melt(measured, id.vars = "individual", variable.name = "measured_col", value.name = "measured")[
              , group := names(MEASURED_COL)[match(measured_col, MEASURED_COL)]][, measured_col := NULL],
            by = c("individual", "group"))
metr <- mm[, .(n = .N, spearman = cor(estimated, measured, method = "spearman"), pearson = cor(estimated, measured),
               mean_abs_error = mean(abs(estimated - measured))), by = .(method, group)]
fwrite(metr, file.path(OUT, "validation_metrics.tsv"), sep = "\t")
say("VALIDATION (ROSMAP DLPFC bulk vs measured nuclei proportions, reference from the other half of individuals):")
for (m in unique(metr$method)) say("  %-22s %s", m, paste(sprintf("%s rho %.2f", metr[method == m, group], metr[method == m, spearman]), collapse = " | "))

# ---------------------------------------------------------------- 3. final reference, every cortical set
ref <- ref_from(inds_all)
fwrite(data.table(group = names(ref$umi), mean_umi_per_nucleus = ref$umi), file.path(OUT, "mean_umi_per_nucleus.tsv"), sep = "\t")
for (set in CORTICAL) {
  if (!file.exists(file.path("data", set, "dge.rds"))) { say("  %s: not found, skipped", set); next }
  Bs <- bulk_matrix(set)
  e_mrna <- run_dtangle(Bs$log, ref)
  e_nuc <- to_nuclei(e_mrna, ref$umi)
  e_nnls <- to_nuclei(run_nnls(Bs$lin, ref), ref$umi)
  out <- data.table(sample = rownames(e_mrna), setNames(as.data.table(e_mrna), paste0("mrna_", colnames(e_mrna))),
                    setNames(as.data.table(e_nuc), paste0("nuclei_", colnames(e_nuc))),
                    setNames(as.data.table(e_nnls), paste0("nnls_nuclei_", colnames(e_nnls))))
  fwrite(out, file.path("data", set, "cell_props.tsv"), sep = "\t")
  agree <- sapply(colnames(e_nuc), function(k) cor(e_nuc[, k], e_nnls[, k], method = "spearman"))
  say("  %-45s n=%4d | median nuclei proportions: %s | dtangle vs NNLS rho: %s", set, nrow(e_nuc),
      paste(sprintf("%s %.2f", colnames(e_nuc), apply(e_nuc, 2, median)), collapse = ", "),
      paste(sprintf("%.2f", agree), collapse = ","))
}
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
owd <- setwd("results"); tar("03b_deconv.tar.gz", files = "03b_deconv", compression = "gzip", tar = "internal"); setwd(owd)
say("ARCHIVE for upload: results/03b_deconv.tar.gz")
