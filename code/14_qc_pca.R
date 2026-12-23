#!/usr/bin/env Rscript
# 14_qc_pca.R - visual and quantitative quality control of the paired data (freeze run)
#
# For each cohort (ROSMAP DLPFC, Mayo TCX; individuals with both RNA-seq and metabolome) and each layer (metabolome:
# standardized log metabolites; transcriptome: standardized log CPM): principal components 1-5, variance explained, and
# the share of each PC's variance explained by each covariate (R2 from a one-variable linear model: batch, RIN, PMI, age,
# sex, diagnosis, TMM factor, library size). Individuals beyond 4 SD on any of PCs 1-5 are REPORTED, not removed
# (an exclusion rule applied earlier removed samples non-randomly with respect to diagnosis and mode of death).
# Output: PDF with PC1-PC2 and PC3-PC4 coloured by batch and by diagnosis, and tables.
# Run from ~/pmbrain:  Rscript code/14_qc_pca.R
source("code/lib_r1.R")
OUT <- "results/run1/QC_pca"; say <- reporter(OUT)
COHORTS <- c(ROSMAP = "ROSMAP__DLPFC", Mayo = "Mayo__TCX")
r2_of <- function(pc, v) { ok <- !is.na(v) & is.finite(pc); if (sum(ok) < 20 || length(unique(v[ok])) < 2) return(NA_real_)
  v <- if (is.character(v) || is.factor(v)) factor(v[ok]) else as.numeric(v[ok]); summary(lm(pc[ok] ~ v))$r.squared }
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
TAB <- list(); OUTL <- list()
pdf(file.path(OUT, "QC_pca.pdf"), width = 10, height = 9)
for (co in names(COHORTS)) {
  p <- paired(co, COHORTS[[co]], with_comp = FALSE); s <- p$s
  dxc <- if ("dx" %in% names(s)) "dx" else if ("diagnosis" %in% names(s)) "diagnosis" else NA
  covs <- list(batch = if ("batch" %in% names(s)) s$batch else NULL, RIN = s$RIN, PMI = suppressWarnings(as.numeric(s$pmi)), age = s$age, sex = s$sex,
               diagnosis = if (!is.na(dxc)) s[[dxc]] else NULL, TMM_factor = s$norm.factors, library_size = log(s$lib.size))
  covs <- covs[!sapply(covs, is.null)]
  for (layer in c("metabolome", "transcriptome")) {
    Z <- zcols(if (layer == "metabolome") p$M else p$G[, apply(p$G, 2, var) > 0])
    pc <- prcomp(Z, center = FALSE, scale. = FALSE, rank. = 5); ve <- pc$sdev[1:5]^2 / sum(pc$sdev^2)
    for (k in 1:5) TAB[[length(TAB) + 1]] <- data.table(cohort = co, layer = layer, PC = k, variance_explained = ve[k],
                                                          t(sapply(covs, function(v) r2_of(pc$x[, k], v))))
    zs <- abs(scale(pc$x[, 1:5])); out <- which(apply(zs, 1, max) > 4)
    OUTL[[length(OUTL) + 1]] <- data.table(cohort = co, layer = layer, individual = as.character(s$individualID[out]), max_abs_z = apply(zs, 1, max)[out],
                                           diagnosis = if (!is.na(dxc)) s[[dxc]][out] else NA)
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    for (col_by in c("batch", "diagnosis")) {
      v <- covs[[col_by]]; if (is.null(v)) { v <- rep("all", nrow(s)) }
      f <- factor(v); cols <- pal[(as.integer(f) - 1) %% length(pal) + 1]
      for (pp in list(c(1, 2), c(3, 4))) {
        plot(pc$x[, pp[1]], pc$x[, pp[2]], col = cols, pch = 16, cex = .6, xlab = sprintf("PC%d (%.1f%%)", pp[1], 100 * ve[pp[1]]),
             ylab = sprintf("PC%d (%.1f%%)", pp[2], 100 * ve[pp[2]]), main = sprintf("%s %s, coloured by %s", co, layer, col_by))
        if (length(out)) points(pc$x[out, pp[1]], pc$x[out, pp[2]], pch = 1, cex = 1.4)
        legend("topright", legend = levels(f), col = pal[(seq_along(levels(f)) - 1) %% length(pal) + 1], pch = 16, cex = .6, bty = "n")
      }
    }
  }
}
dev.off()
TAB <- rbindlist(TAB, fill = TRUE); fwrite(TAB, file.path(OUT, "QC_pc_covariate_r2.tsv"), sep = "\t")
OUTL <- rbindlist(OUTL); fwrite(OUTL, file.path(OUT, "QC_pc_outlying_individuals_reported_not_removed.tsv"), sep = "\t")
say("QC PCA (variance explained by PCs 1-5; for each PC the covariate explaining most of its variance; individuals beyond 4 SD are reported, not removed):")
for (k in seq_len(nrow(TAB))) { r <- TAB[k]; cv <- setdiff(names(r), c("cohort", "layer", "PC", "variance_explained")); v <- unlist(r[, cv, with = FALSE])
  say("   %-6s %-13s PC%d %4.1f%% | strongest covariate: %s (R2 %.2f)", r$cohort, r$layer, r$PC, 100 * r$variance_explained, cv[which.max(v)], max(v, na.rm = TRUE)) }
say("   individuals beyond 4 SD on PCs 1-5: %s", if (nrow(OUTL)) paste(OUTL[, .N, by = .(cohort, layer)][, sprintf("%s %s %d", cohort, layer, N)], collapse = "; ") else "none")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
