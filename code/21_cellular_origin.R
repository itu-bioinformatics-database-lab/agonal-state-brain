#!/usr/bin/env Rscript
# 21_cellular_origin.R - is the terminal-state programme a within-cell response or a change in cell proportions? (run 2a)
#
# Data: ROSMAP DLPFC single-nucleus pseudobulk (7 groups), measured nuclei proportions, and for the same individuals bulk
# RNA-seq and the brain metabolome (different tissue pieces, so the comparisons below are not circular).
# A. Location: expression (CPM of the cell-type aggregate) of the programme genes in each cell group.
# B. Within-cell response: in each group, a within-cell state score = the GTEx slow-death signature (all genes, weights =
#    full-data t from S2B) applied to that group's pseudobulk (TMM log CPM, genes standardized across individuals).
#    Model per group: score ~ measured metabolic state + age + censoring + sex + PMI + diagnosis group + log(nuclei of the
#    group). Metabolic state: (i) the S2A axis metabolite score (ROSMAP weights), (ii) mean of acylcarnitine metabolites.
#    Sensitivity: measured proportions added as covariates. Also: correlation of the within-cell scores across groups.
# C. Proportions: each measured proportion ~ metabolic state + the same covariates.
# Individuals: pseudobulk groups with >= 5 nuclei (dreamlet default min.cells); genes by filterByExpr per group.
# Run from ~/pmbrain:  Rscript code/21_cellular_origin.R
source("code/lib_r1.R")
OUT <- "results/run2a/cellular_origin"
GROUPS <- list(Excitatory = "Excitatory_Neurons", Inhibitory = "Inhibitory_Neurons", Astrocyte = "Astrocyte",
               Oligodendrocyte = "Oligodendrocytes", OPC = "OPCs", Microglia = c("Microglia", "Macrophages", "Monocytes"),
               Vascular = c("Endothelial", "Pericytes", "Fibroblast", "SMC"))
KEY <- c("HSD11B2", "FKBP5", "TSC22D3", "KLF15", "PDK4", "ZBTB16", "PER1", "SGK1", "DDIT4", "TXNIP", "ANGPTL4", "PLIN2", "CPT1A",
         "SESN1", "AZGP1", "HIF3A", "CP")
MIN_CELLS <- 5

map <- fread("data/genes/symbol_to_ensembl.tsv", na.strings = "")[!is.na(ensembl) & in_bulk_counts == TRUE]
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
read_pb <- function(ct) { x <- fread(sprintf("data/snrna/pseudobulk__%s.tsv.gz", ct), na.strings = ""); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }
gc <- lapply(GROUPS, function(cts) {
  ms <- lapply(cts, read_pb); g <- Reduce(union, lapply(ms, rownames)); i <- Reduce(union, lapply(ms, colnames))
  out <- matrix(0, length(g), length(i), dimnames = list(g, i))
  for (m in ms) out[rownames(m), colnames(m)] <- out[rownames(m), colnames(m)] + m
  out <- out[rownames(out) %in% map$symbol, , drop = FALSE]
  rowsum(out, map$ensembl[match(rownames(out), map$symbol)]) })   # symbols mapping to the same Ensembl ID are summed
say <- reporter(OUT)
say("pseudobulk groups: %s", paste(sprintf("%s %d genes x %d individuals", names(gc), sapply(gc, nrow), sapply(gc, ncol)), collapse = " | "))
cells <- fread("data/snrna/cells_per_group.tsv")[individual != "__unannotated__"]
cells[, cell_type := gsub("[^A-Za-z0-9]+", "_", cell_type)]       # same spelling as the pseudobulk file names
ncell <- setNames(lapply(names(GROUPS), function(g) { x <- cells[cell_type %in% GROUPS[[g]], .(n = sum(n_cells)), by = individual]; setNames(x$n, x$individual) }), names(GROUPS))
n_ok <- sapply(names(GROUPS), function(g) sum(colnames(gc[[g]]) %in% names(which(ncell[[g]] >= MIN_CELLS))))
say("individuals with >= %d nuclei per group: %s", MIN_CELLS, paste(sprintf("%s %d", names(n_ok), n_ok), collapse = ", "))
if (any(n_ok < 30)) stop(sprintf("too few individuals for: %s. cell types in cells_per_group.tsv: %s",
                                 paste(names(n_ok)[n_ok < 30], collapse = ", "), paste(sort(unique(cells$cell_type)), collapse = ", ")))
meas <- fread("data/snrna/proportions_major.tsv"); setnames(meas, 1, "individual")
norm <- function(x) gsub("[^a-z]", "", tolower(x))
pat <- c(Excitatory = "excit", Inhibitory = "inhib", Astrocyte = "astro", Oligodendrocyte = "^oligo", OPC = "opc",
         Microglia = "microglia|immune", Vascular = "vascul|endoth")
MEASURED_COL <- sapply(names(pat), function(g) { hit <- grep(pat[[g]], norm(names(meas)[-1]))
  if (length(hit) != 1) stop(sprintf("measured proportion column for '%s' not found uniquely; columns in proportions_major.tsv: %s",
                                     g, paste(names(meas)[-1], collapse = ", ")))
  names(meas)[-1][hit] })
say("measured proportion columns used: %s", paste(sprintf("%s=%s", names(MEASURED_COL), MEASURED_COL), collapse = ", "))
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)

# ---------------------------------------------------------------- A. where is the programme expressed?
top_up <- de[adj.P.Val < 0.05 & t > 0][order(-t)][1:min(50, .N), ensembl]
prog <- unique(c(ann_g$ensembl[ann_g$symbol %in% KEY], top_up))
# groups carry different gene sets (a gene absent from a group's file had no counts there): build on the union, absent = 0
all_genes <- Reduce(union, lapply(gc, rownames))
agg_cpm <- matrix(0, length(all_genes), length(gc), dimnames = list(all_genes, names(gc)))
for (g in names(gc)) { s <- rowSums(gc[[g]]); agg_cpm[names(s), g] <- s / sum(s) * 1e6 }
A <- data.table(ensembl = prog, symbol = ann_g$symbol[match(prog, ann_g$ensembl)], key_gene = prog %in% ann_g$ensembl[ann_g$symbol %in% KEY])
A <- cbind(A, as.data.table(round(agg_cpm[match(prog, rownames(agg_cpm)), , drop = FALSE], 2)))
A[, top_group := names(GROUPS)[apply(as.matrix(A[, names(GROUPS), with = FALSE]), 1, function(x) if (all(is.na(x))) NA_integer_ else which.max(x))]]
fwrite(A, file.path(OUT, "A_programme_expression_by_cell_type.tsv"), sep = "\t")
say("A. programme genes expressed most in (key genes): %s", paste(A[key_gene == TRUE & !is.na(top_group), sprintf("%s:%s", symbol, top_group)], collapse = ", "))
say("A. top-50 GTEx slow-death genes by cell group of highest expression: %s", paste(A[ensembl %in% top_up & !is.na(top_group), .N, by = top_group][order(-N), sprintf("%s %d", top_group, N)], collapse = ", "))

# ---------------------------------------------------------------- metabolic state and covariates for the same individuals
p <- paired("ROSMAP", "ROSMAP__DLPFC", TRUE)
Y <- zcols(residualize(p$M, p$X))
w <- readRDS("results/run1/S2A_shared_axis/S2A_C1_weights.rds")$ROSMAP$v
axis <- as.vector(Y[, names(w)] %*% w); names(axis) <- rownames(Y)
ann_m <- fread("data/metab/ROSMAP_annotation.tsv")
acyl_m <- intersect(ann_m[grepl("Acyl Carnitine", sub_pathway), metabolite], colnames(Y))
acyl <- rowMeans(Y[, acyl_m, drop = FALSE]); names(acyl) <- rownames(Y)
cov <- p$s[, .(individual = individualID, age, age_censored, sex, pmi, dx)]
EXPOS <- c("axis", "acyl"); anchored <- setNames(rep(NA_real_, length(axis)), names(axis))
if (file.exists("results/run5/anchored_state_ROSMAP.tsv")) {                 # disease-independent GTEx-anchored score (43_strengthen.R)
  a5 <- fread("results/run5/anchored_state_ROSMAP.tsv"); anchored[] <- a5$score[match(names(anchored), a5$individual)]; EXPOS <- c(EXPOS, "anchored") }
say("metabolic state: S2A axis (%d metabolites) and acylcarnitine mean (%d metabolites); individuals with metabolome %d", length(w), length(acyl_m), length(axis))

# ---------------------------------------------------------------- B. within-cell response
scores <- list(); B <- list(); genes_tab <- list()
for (g in names(GROUPS)) {
  m <- gc[[g]]; ok <- names(which(ncell[[g]] >= MIN_CELLS)); m <- m[, intersect(colnames(m), ok), drop = FALSE]
  y <- DGEList(m); keep <- filterByExpr(y); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lc <- cpm(y, log = TRUE); z <- t(scale(t(lc))); z[!is.finite(z)] <- 0
  gg <- intersect(rownames(z), names(tsig))
  sc <- colSums(z[gg, , drop = FALSE] * tsig[gg]) / sum(abs(tsig[gg])); scores[[g]] <- sc
  ids <- Reduce(intersect, list(names(sc), names(axis), cov$individual))
  D <- cov[match(ids, individual)][, `:=`(score = as.vector(scale(sc[ids])), axis = as.vector(scale(axis[ids])), acyl = as.vector(scale(acyl[ids])),
                                          anchored = as.vector(scale(anchored[ids])), lognuc = log(ncell[[g]][ids]))]
  props <- paste0("prop_", names(MEASURED_COL)[-1])                  # 6 of 7 proportions (they sum to 1)
  D[, (props) := meas[match(ids, individual), MEASURED_COL[-1], with = FALSE]]
  for (expo in EXPOS) {
    rhs <- paste(expo, "+ age + age_censored + sex + pmi + dx + lognuc")
    f1 <- lm(as.formula(paste("score ~", rhs)), D)
    f2 <- lm(as.formula(paste("score ~", rhs, "+", paste(props, collapse = " + "))), D)
    B[[length(B) + 1]] <- data.table(group = g, exposure = expo, n = nrow(D), genes = length(gg), beta = coef(f1)[expo],
                                     P = summary(f1)$coefficients[expo, 4], beta_adj_props = coef(f2)[expo], P_adj_props = summary(f2)$coefficients[expo, 4])
  }
  for (k in intersect(ann_g$ensembl[ann_g$symbol %in% KEY], rownames(z))) {
    D$gene <- z[k, ids]; fk <- lm(gene ~ axis + age + age_censored + sex + pmi + dx + lognuc, D)
    genes_tab[[length(genes_tab) + 1]] <- data.table(group = g, symbol = ann_g$symbol[match(k, ann_g$ensembl)], beta = coef(fk)["axis"], P = summary(fk)$coefficients["axis", 4])
  }
}
B <- rbindlist(B)[, FDR := p.adjust(P, "BH"), by = exposure]
fwrite(B, file.path(OUT, "B_within_cell_response.tsv"), sep = "\t")
GT <- rbindlist(genes_tab)[, FDR := p.adjust(P, "BH")]; fwrite(GT, file.path(OUT, "B_key_genes_within_cell.tsv"), sep = "\t")
for (expo in EXPOS) { b <- B[exposure == expo]
  say("B. within-cell state score ~ %s (standardized beta, P; then with measured proportions as covariates): %s", expo,
      paste(sprintf("%s %+.2f P=%.2g | adj %+.2f P=%.2g (n=%d)", b$group, b$beta, b$P, b$beta_adj_props, b$P_adj_props, b$n), collapse = " ; ")) }
S <- Reduce(function(a, b) merge(a, b, by = "id", all = TRUE), lapply(names(scores), function(g) setnames(data.table(id = names(scores[[g]]), scores[[g]]), 2, g)))
cc <- cor(as.matrix(S[, -1]), use = "pairwise.complete.obs"); fwrite(as.data.table(cc, keep.rownames = "group"), file.path(OUT, "B_score_correlation_across_cell_types.tsv"), sep = "\t")
say("B. correlation of within-cell state scores across cell types (same individuals): median %.2f, range %.2f-%.2f", median(cc[upper.tri(cc)]), min(cc[upper.tri(cc)]), max(cc[upper.tri(cc)]))
sig_keys <- GT[FDR < 0.05][order(P)]
say("B. key genes with a within-cell association with the metabolic axis (FDR<0.05): %s", if (nrow(sig_keys)) paste(sig_keys[, sprintf("%s/%s %+.2f", symbol, group, beta)], collapse = ", ") else "none")

# ---------------------------------------------------------------- C. measured proportions vs metabolic state
C <- rbindlist(lapply(names(MEASURED_COL), function(g) {
  ids <- Reduce(intersect, list(meas$individual, names(axis), cov$individual))
  D <- cov[match(ids, individual)][, `:=`(prop = as.vector(scale(meas[match(ids, individual)][[MEASURED_COL[g]]])), axis = as.vector(scale(axis[ids])), acyl = as.vector(scale(acyl[ids])), anchored = as.vector(scale(anchored[ids])))]
  rbindlist(lapply(EXPOS, function(expo) { f <- lm(as.formula(paste("prop ~", expo, "+ age + age_censored + sex + pmi + dx")), D)
    data.table(group = g, exposure = expo, n = nrow(D), beta = coef(f)[expo], P = summary(f)$coefficients[expo, 4]) }))
}))[, FDR := p.adjust(P, "BH"), by = exposure]
fwrite(C, file.path(OUT, "C_measured_proportions_vs_state.tsv"), sep = "\t")
for (expo in EXPOS) { b <- C[exposure == expo]
  say("C. measured proportion ~ %s: %s", expo, paste(sprintf("%s %+.2f P=%.2g", b$group, b$beta, b$P), collapse = " | ")) }
say("READING: B positive and C null -> a within-cell response; C positive and B null -> a composition effect.")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
