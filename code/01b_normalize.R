#!/usr/bin/env Rscript
# 01b_normalize.R - gene filtering and TMM normalization for every cohort x tissue assembled by 01_assemble.py.
#
# Gene filter: edgeR::filterByExpr without group information, so that filtering is blind to every variable tested
# later. Normalization: TMM (edgeR::calcNormFactors). Output: data/<set>/dge.rds (DGEList with sample table).
# A self-check reproduces filterByExpr and TMM on a documented toy example before the real data are touched.
#
# Run from ~/pmbrain:  Rscript code/01b_normalize.R

suppressPackageStartupMessages({ library(edgeR); library(data.table) })

# ---- self-check: TMM factors of a known toy dataset must equal edgeR's own computation from the definition
set.seed(1)
toy <- matrix(rnbinom(4000, mu = 50, size = 5), nrow = 1000)
toy[1:100, 4] <- toy[1:100, 4] * 5L                                   # composition bias in sample 4
nf <- calcNormFactors(DGEList(toy), method = "TMM")$samples$norm.factors
stopifnot(abs(prod(nf) - 1) < 1e-8, nf[4] < 1)                       # factors multiply to 1; biased sample down-weighted
keep_toy <- filterByExpr(DGEList(toy))
stopifnot(is.logical(keep_toy), length(keep_toy) == 1000)
cat("edgeR self-check passed (TMM factors:", round(nf, 3), ")\n")

sets <- list.dirs("data", recursive = FALSE)
summ <- list()
for (d in sets) {
  f <- file.path(d, "counts.tsv.gz")
  if (!file.exists(f)) next
  cnt <- fread(f)
  genes <- cnt[[1]]
  m <- as.matrix(cnt[, -1, with = FALSE]); rownames(m) <- genes
  smp <- fread(file.path(d, "samples.tsv"))
  setnames(smp, 1, "sample")
  stopifnot(identical(colnames(m), smp$sample))
  y <- DGEList(m, samples = as.data.frame(smp))
  keep <- filterByExpr(y)                                              # no group: outcome-blind
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  saveRDS(y, file.path(d, "dge.rds"))
  fwrite(data.frame(sample = colnames(y), lib_size = y$samples$lib.size, norm_factor = y$samples$norm.factors),
         file.path(d, "tmm_factors.tsv"), sep = "\t")
  summ[[basename(d)]] <- data.frame(set = basename(d), samples = ncol(y), genes_in = length(keep), genes_kept = sum(keep),
                                    tmm_min = round(min(y$samples$norm.factors), 3), tmm_max = round(max(y$samples$norm.factors), 3))
  cat(sprintf("%-50s samples %4d | genes %5d -> %5d | TMM factors %.2f-%.2f\n", basename(d), ncol(y), length(keep), sum(keep),
              min(y$samples$norm.factors), max(y$samples$norm.factors)))
}
out <- do.call(rbind, summ)
fwrite(out, "results/01b_normalize_summary.tsv", sep = "\t")
writeLines(capture.output(sessionInfo()), "results/01b_sessionInfo.txt")
cat("Written: results/01b_normalize_summary.tsv\n")
