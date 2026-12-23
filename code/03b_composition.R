#!/usr/bin/env Rscript
# 03b_composition.R - cell-type composition covariates for every cortical bulk data set.
#
# Why: reference deconvolution with single-nucleus profiles fails on bulk tissue RNA (run 1: neurons estimated at 0,
# vascular at ~20%), because nuclear and whole-tissue RNA differ gene by gene (intronic/long neuronal genes, blood RNA).
# Composition is used as a covariate, so what matters is the ranking of individuals (Spearman correlation with measured
# proportions), not absolute proportions.
#
# Candidate methods (each with markers per group N in {10, 25, 50, 100, 200}):
#   M1 marker score       : top-N snRNA-specific genes per group; score = mean within-data-set z of log2 CPM.
#   M2 concordant markers : among the top-200 snRNA-specific genes, the N whose bulk expression correlates most
#                           positively with the measured proportion in TRAINING individuals; score as M1.
#   M3 Bisque-style       : gene-wise calibration of bulk to the single-nucleus scale (mean and SD matched on TRAINING
#                           individuals with both data types; Jew et al. 2020), then NNLS on the union of top-N markers.
# Selection: nested cross-validation on ROSMAP DLPFC individuals with bulk RNA-seq and snRNA-seq. Outer 5 folds give
# honest out-of-fold estimates; inside each training set, 4-fold inner CV chooses method and N per cell group.
# Noise ceiling: sampling reliability of measured proportions (binomial variance given nuclei per individual).
# Final: method and N per group chosen by 5-fold CV on all individuals, fitted on all, applied to every cortical set.
# Run from ~/pmbrain:  Rscript code/03b_composition.R

suppressPackageStartupMessages({ library(data.table); library(nnls) })
set.seed(20261014)
OUT <- "results/03b_composition"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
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
NGRID <- c(10, 25, 50, 100, 200); M2_POOL <- 200; OUTER <- 5; INNER <- 4
G <- names(GROUPS)

# ---------------------------------------------------------------- inputs
map <- fread("data/genes/symbol_to_ensembl.tsv", na.strings = "")
map <- map[!is.na(ensembl) & in_bulk_counts == TRUE]
read_pb <- function(ct) { x <- fread(sprintf("data/snrna/pseudobulk__%s.tsv.gz", ct), na.strings = ""); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }
group_counts <- lapply(GROUPS, function(cts) {
  ms <- lapply(cts, read_pb)
  genes <- Reduce(union, lapply(ms, rownames)); inds <- Reduce(union, lapply(ms, colnames))
  out <- matrix(0, length(genes), length(inds), dimnames = list(genes, inds))
  for (m in ms) out[rownames(m), colnames(m)] <- out[rownames(m), colnames(m)] + m
  out <- out[rownames(out) %in% map$symbol, , drop = FALSE]
  rownames(out) <- map$ensembl[match(rownames(out), map$symbol)]
  out
})
cells <- fread("data/snrna/cells_per_group.tsv")[individual != "__unannotated__"]
cells_g <- rbindlist(lapply(G, function(g) cells[cell_type %in% GROUPS[[g]], .(n = sum(n_cells)), by = individual][, group := g]))
measured <- fread("data/snrna/proportions_major.tsv"); setnames(measured, 1, "individual")
Pm <- as.matrix(measured[, MEASURED_COL, with = FALSE]); rownames(Pm) <- measured$individual; colnames(Pm) <- G

bulk_logcpm <- function(set) {
  y <- readRDS(file.path("data", set, "dge.rds"))
  lib <- y$samples$lib.size * y$samples$norm.factors
  L <- t(log2(t(t(y$counts) / lib * 1e6) + 1))                       # samples x genes
  list(L = L, samples = y$samples)
}
B <- bulk_logcpm("ROSMAP__DLPFC")
s2i <- setNames(as.character(B$samples$individualID), rownames(B$samples))
genes <- Reduce(intersect, c(list(colnames(B$L)), lapply(group_counts, rownames)))
group_counts <- lapply(group_counts, function(m) m[genes, , drop = FALSE])
ov <- Reduce(intersect, list(unname(s2i), rownames(Pm), Reduce(intersect, lapply(group_counts, colnames))))
samp_of <- setNames(names(s2i), s2i)[ov]
Xb <- B$L[samp_of, genes]; rownames(Xb) <- ov                        # bulk, rows = individuals
say("individuals with bulk DLPFC RNA-seq, snRNA-seq and measured proportions: %d; genes: %d", length(ov), length(genes))

# ---------------------------------------------------------------- helpers
ref_lin <- function(ids) sapply(group_counts, function(m) { s <- rowSums(m[, intersect(colnames(m), ids), drop = FALSE]); s / sum(s) * 1e6 })
insilico_log <- function(ids) { S <- Reduce(`+`, lapply(group_counts, function(m) m[, ids, drop = FALSE])); log2(t(t(S) / colSums(S) * 1e6) + 1) }   # genes x individuals
umi_per_nucleus <- function(ids) sapply(G, function(g) sum(group_counts[[g]][, intersect(colnames(group_counts[[g]]), ids)]) /
                                                     sum(cells_g[group == g & individual %in% ids, n]))
spec_rank <- function(R) sapply(colnames(R), function(k) { r <- R[, k] / (apply(R[, colnames(R) != k, drop = FALSE], 1, max) + 1)
                                                            names(sort(r, decreasing = TRUE)) })
zscore <- function(X) { mu <- colMeans(X); s <- apply(X, 2, sd); s[s == 0] <- 1; sweep(sweep(X, 2, mu), 2, s, "/") }
score <- function(Z, mk) sapply(G, function(k) rowMeans(Z[, mk[[k]], drop = FALSE]))

fit_config <- function(method, N, train) {
  R <- ref_lin(train); rk <- spec_rank(R)
  if (method == "M1") return(list(method = method, mk = setNames(lapply(G, function(k) rk[1:N, k]), G)))
  if (method == "M2") {
    Xt <- Xb[train, , drop = FALSE]
    mk <- setNames(lapply(G, function(k) {
      pool <- rk[1:M2_POOL, k]
      rho <- suppressWarnings(apply(Xt[, pool, drop = FALSE], 2, function(x) cor(x, Pm[train, k], method = "spearman")))
      rho <- sort(rho[is.finite(rho) & rho > 0], decreasing = TRUE)
      if (length(rho) < 3) rk[1:N, k] else names(rho)[seq_len(min(N, length(rho)))]
    }), G)
    return(list(method = method, mk = mk))
  }
  gm <- unique(as.vector(rk[1:N, ]))
  Ssc <- insilico_log(train)[gm, , drop = FALSE]
  list(method = method, genes = gm, R = R[gm, , drop = FALSE], sc_mu = rowMeans(Ssc), sc_sd = apply(Ssc, 1, sd), umi = umi_per_nucleus(train),
       bulk_mu = colMeans(Xb[train, gm, drop = FALSE]), bulk_sd = apply(Xb[train, gm, drop = FALSE], 2, sd))
}
predict_config <- function(fit, X, own_stats = FALSE) {
  if (fit$method %in% c("M1", "M2")) return(score(zscore(X), fit$mk))
  g <- fit$genes
  mu <- if (own_stats) colMeans(X[, g, drop = FALSE]) else fit$bulk_mu
  sdv <- if (own_stats) apply(X[, g, drop = FALSE], 2, sd) else fit$bulk_sd
  sdv[sdv == 0] <- 1
  cal <- sweep(sweep(sweep(X[, g, drop = FALSE], 2, mu), 2, sdv, "/"), 2, fit$sc_sd, "*")
  cal <- sweep(cal, 2, fit$sc_mu, "+")
  lin <- pmax(2^cal - 1, 0)
  est <- t(apply(lin, 1, function(y) { b <- coef(nnls(fit$R, y)); b / max(sum(b), 1e-12) }))
  colnames(est) <- G
  q <- sweep(est, 2, fit$umi[G], "/"); q / rowSums(q)                  # nuclei proportions
}
CONFIGS <- CJ(method = c("M1", "M2", "M3"), N = NGRID)
rho_by_group <- function(P, ids) sapply(G, function(k) suppressWarnings(cor(P[ids, k], Pm[ids, k], method = "spearman")))
folds_of <- function(ids, k) split(sample(ids), rep_len(seq_len(k), length(ids)))

# ---------------------------------------------------------------- noise ceiling of measured proportions
ntot <- cells_g[, .(n = sum(n)), by = individual]; ntot <- setNames(ntot$n, ntot$individual)[ov]
ceil <- sapply(G, function(k) { p <- Pm[ov, k]; rel <- 1 - mean(p * (1 - p) / ntot) / var(p); sqrt(max(rel, 0)) })
fwrite(data.table(group = G, max_correlation_from_nuclei_sampling = ceil), file.path(OUT, "noise_ceiling.tsv"), sep = "\t")
say("NOISE CEILING (sampling of nuclei only; tissue-piece differences lower it further): %s",
    paste(sprintf("%s %.2f", G, ceil), collapse = " | "))

# ---------------------------------------------------------------- nested cross-validation
outer <- folds_of(ov, OUTER)
oof_sel <- matrix(NA, length(ov), length(G), dimnames = list(ov, G))
oof_all <- list(); chosen <- list()
for (o in seq_along(outer)) {
  test <- outer[[o]]; train <- setdiff(ov, test)
  inner <- folds_of(train, INNER)
  inner_rho <- rbindlist(lapply(seq_len(nrow(CONFIGS)), function(ci) {
    P <- matrix(NA, length(train), length(G), dimnames = list(train, G))
    for (f in inner) { tr <- setdiff(train, f); fit <- fit_config(CONFIGS$method[ci], CONFIGS$N[ci], tr); P[f, ] <- predict_config(fit, Xb[f, , drop = FALSE])[f, G] }
    data.table(config = ci, group = G, rho = rho_by_group(P, train))
  }))
  best <- inner_rho[, .SD[which.max(rho)], by = group]
  chosen[[o]] <- best[, .(fold = o, group, method = CONFIGS$method[config], N = CONFIGS$N[config], inner_rho = rho)]
  for (ci in seq_len(nrow(CONFIGS))) {
    fit <- fit_config(CONFIGS$method[ci], CONFIGS$N[ci], train)
    P <- predict_config(fit, Xb[test, , drop = FALSE])
    oof_all[[length(oof_all) + 1]] <- data.table(fold = o, config = ci, individual = test, P[test, G, drop = FALSE])
    for (k in best[config == ci, group]) oof_sel[test, k] <- P[test, k]
  }
}
chosen <- rbindlist(chosen); oof_all <- rbindlist(oof_all)
cand <- rbindlist(lapply(seq_len(nrow(CONFIGS)), function(ci) {
  P <- as.matrix(oof_all[config == ci, G, with = FALSE]); rownames(P) <- oof_all[config == ci, individual]
  data.table(method = CONFIGS$method[ci], N = CONFIGS$N[ci], group = G, oof_rho = rho_by_group(P, ov))
}))
fwrite(cand, file.path(OUT, "candidates_out_of_fold.tsv"), sep = "\t")
fwrite(chosen, file.path(OUT, "inner_cv_choices.tsv"), sep = "\t")
honest <- rho_by_group(oof_sel, ov)
fwrite(data.table(group = G, nested_cv_rho = honest, noise_ceiling = ceil), file.path(OUT, "nested_cv_performance.tsv"), sep = "\t")
say("CANDIDATES (out-of-fold Spearman rho with measured proportions; best N per method):")
for (m in c("M1", "M2", "M3")) { b <- cand[method == m, .SD[which.max(oof_rho)], by = group]
  say("  %s %s", m, paste(sprintf("%s %.2f (N=%d)", b$group, b$oof_rho, b$N), collapse = " | ")) }
say("NESTED CV (honest; method and N chosen inside each training set): %s", paste(sprintf("%s %.2f", G, honest), collapse = " | "))
say("  choices across outer folds: %s", paste(chosen[, .(m = paste(sprintf("%s/%d", method, N), collapse = ",")), by = group][, sprintf("%s [%s]", group, m)], collapse = "; "))

# ---------------------------------------------------------------- final model and application
cv5 <- folds_of(ov, OUTER)
final_rho <- rbindlist(lapply(seq_len(nrow(CONFIGS)), function(ci) {
  P <- matrix(NA, length(ov), length(G), dimnames = list(ov, G))
  for (f in cv5) { fit <- fit_config(CONFIGS$method[ci], CONFIGS$N[ci], setdiff(ov, f)); P[f, ] <- predict_config(fit, Xb[f, , drop = FALSE])[f, G] }
  data.table(config = ci, group = G, rho = rho_by_group(P, ov))
}))
final <- final_rho[, .SD[which.max(rho)], by = group][, .(group, method = CONFIGS$method[config], N = CONFIGS$N[config], cv_rho = rho)]
fwrite(final, file.path(OUT, "final_selection.tsv"), sep = "\t")
say("FINAL selection per group (5-fold CV on all %d individuals): %s", length(ov),
    paste(sprintf("%s %s/N=%d (rho %.2f)", final$group, final$method, final$N, final$cv_rho), collapse = " | "))
fits <- list()
for (i in seq_len(nrow(final))) { key <- paste(final$method[i], final$N[i]); if (is.null(fits[[key]])) fits[[key]] <- fit_config(final$method[i], final$N[i], ov) }
mk_out <- rbindlist(lapply(seq_len(nrow(final)), function(i) { f <- fits[[paste(final$method[i], final$N[i])]]
  g <- if (f$method == "M3") f$genes else f$mk[[final$group[i]]]; data.table(group = final$group[i], method = f$method, gene = g) }))
fwrite(mk_out, file.path(OUT, "final_marker_genes.tsv"), sep = "\t")
for (set in CORTICAL) {
  if (!file.exists(file.path("data", set, "dge.rds"))) { say("  %s: not found, skipped", set); next }
  Bs <- bulk_logcpm(set); X <- Bs$L[, intersect(colnames(Bs$L), genes), drop = FALSE]
  miss <- setdiff(genes, colnames(X)); if (length(miss)) X <- cbind(X, matrix(0, nrow(X), length(miss), dimnames = list(rownames(X), miss)))
  S <- sapply(seq_len(nrow(final)), function(i) predict_config(fits[[paste(final$method[i], final$N[i])]], X, own_stats = TRUE)[, final$group[i]])
  colnames(S) <- final$group
  fwrite(data.table(sample = rownames(X), S), file.path("data", set, "cell_props.tsv"), sep = "\t")
  say("  %-45s n=%4d | covariates written (%s)", set, nrow(S), paste(sprintf("%s:%s", final$group, final$method), collapse = ","))
}
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
owd <- setwd("results"); tar("03b_composition.tar.gz", files = "03b_composition", compression = "gzip", tar = "internal"); setwd(owd)
say("ARCHIVE for upload: results/03b_composition.tar.gz")
