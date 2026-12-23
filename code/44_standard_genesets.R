#!/usr/bin/env Rscript
# 44_standard_genesets.R - is the programme glucocorticoid and fatty-acid oxidation, and not hypoxia, with STANDARD gene sets? (run 6)
#
# The main analyses used small, curated gene sets (12-14 genes). Here the same competitive test (cameraPR) is applied with
# independently defined sets: all 50 MSigDB Hallmark sets, and GO biological-process sets for glucocorticoid response,
# fatty-acid beta-oxidation and hypoxia (MSigDB v2024.1, gene symbols). Applied to:
#   (a) the GTEx cortex slow-death signature (t statistics, frozen run-1 signature)
#   (b) the S2A C1 gene weights in ROSMAP and MayoRNAseq
#   (c) the slow-death t statistics of each GTEx body tissue (written by 31_gtex_body.R into results/run2b/gtex_body/tissue_t)
# Required files (download once on the login node, see run6.sbatch):
#   data/genes/msigdb/h.all.v2024.1.Hs.symbols.gmt   data/genes/msigdb/c5.go.bp.v2024.1.Hs.symbols.gmt
# PRE-SPECIFIED READING (written before running):
#   GO glucocorticoid-response and fatty-acid sets enriched upwards, Hallmark and GO hypoxia sets not enriched in the brain
#       signature and C1 -> the curated-set conclusion holds with standard definitions
#   hypoxia sets enriched upwards in brain -> the "not hypoxia" statement must be withdrawn
#   glucocorticoid sets not enriched -> the glucocorticoid interpretation rests on the curated set and must be softened
# Run from ~/pmbrain:  Rscript code/44_standard_genesets.R
source("code/lib_r1.R")
OUT <- "results/run6/standard_genesets"; dir.create("results/run6", showWarnings = FALSE); say <- reporter(OUT)
GMT <- c(hallmark = "data/genes/msigdb/h.all.v2024.1.Hs.symbols.gmt", gobp = "data/genes/msigdb/c5.go.bp.v2024.1.Hs.symbols.gmt")
miss <- GMT[!file.exists(GMT)]; if (length(miss)) stop("missing gene-set file(s): ", paste(miss, collapse = ", "), " (download them as described in run6.sbatch)")
read_gmt <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, function(x) unique(x[-(1:2)])), sapply(L, `[`, 1)) }
H <- read_gmt(GMT[["hallmark"]]); G <- read_gmt(GMT[["gobp"]])
GO_KEEP <- c("GOBP_RESPONSE_TO_GLUCOCORTICOID", "GOBP_CELLULAR_RESPONSE_TO_GLUCOCORTICOID_STIMULUS", "GOBP_FATTY_ACID_BETA_OXIDATION",
             "GOBP_FATTY_ACID_OXIDATION", "GOBP_RESPONSE_TO_HYPOXIA", "GOBP_CELLULAR_RESPONSE_TO_HYPOXIA", "GOBP_RESPONSE_TO_STARVATION")
go_found <- intersect(GO_KEEP, names(G)); if (length(go_found) < length(GO_KEEP)) say("GO sets not found in this release: %s", paste(setdiff(GO_KEEP, names(G)), collapse = ", "))
SETS <- c(H, G[go_found])
KEY <- c("GOBP_RESPONSE_TO_GLUCOCORTICOID", "GOBP_CELLULAR_RESPONSE_TO_GLUCOCORTICOID_STIMULUS", "HALLMARK_FATTY_ACID_METABOLISM", "GOBP_FATTY_ACID_BETA_OXIDATION",
         "HALLMARK_ADIPOGENESIS", "HALLMARK_HYPOXIA", "GOBP_RESPONSE_TO_HYPOXIA", "GOBP_CELLULAR_RESPONSE_TO_HYPOXIA", "GOBP_RESPONSE_TO_STARVATION",
         "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")
KEY <- intersect(KEY, names(SETS))
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
camera_on <- function(stat_by_ensembl, label) {
  sym <- ann_g$symbol[match(names(stat_by_ensembl), ann_g$ensembl)]; ok <- !is.na(sym) & !duplicated(sym) & is.finite(stat_by_ensembl)
  st <- setNames(stat_by_ensembl[ok], sym[ok]); idx <- lapply(SETS, function(g) which(names(st) %in% g)); idx <- idx[lengths(idx) >= 10]
  cm <- cameraPR(st, idx); cm$set <- rownames(cm); cm$collection <- ifelse(grepl("^HALLMARK_", cm$set), "Hallmark", "GO BP")
  cm$hallmark_rank <- NA_integer_; hm <- cm$collection == "Hallmark"; cm$hallmark_rank[hm] <- rank(cm$PValue[hm], ties.method = "first")
  cm$FDR <- p.adjust(cm$PValue, "BH"); data.table(analysis = label, cm)[order(PValue)]
}
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv")
RES <- list(camera_on(setNames(de$t, de$ensembl), "GTEx cortex slow-death signature"))
for (co in c("ROSMAP", "Mayo")) { gw <- fread(sprintf("results/run1/S2A_shared_axis/S2A_%s_C1_gene_weights.tsv", co))
  RES[[length(RES) + 1]] <- camera_on(setNames(gw$weight, gw$ensembl), sprintf("S2A C1 gene weights, %s", if (co == "Mayo") "MayoRNAseq" else co)) }
tdir <- "results/run2b/gtex_body/tissue_t"; tf <- if (dir.exists(tdir)) list.files(tdir, pattern = "\\.tsv\\.gz$", full.names = TRUE) else character(0)
for (f in tf) { x <- fread(f); RES[[length(RES) + 1]] <- camera_on(setNames(x$t, x$ensembl), paste("GTEx body:", sub("\\.tsv\\.gz$", "", basename(f)))) }
R <- rbindlist(RES); fwrite(R, file.path(OUT, "standard_genesets_cameraPR.tsv"), sep = "\t")
fmt <- function(x, s) { r <- x[set == s]; if (!nrow(r)) return(sprintf("%s: not tested", s))
  sprintf("%s %s P=%.2g FDR=%.2g%s", sub("^(HALLMARK|GOBP)_", "", s), r$Direction, r$PValue, r$FDR, if (!is.na(r$hallmark_rank)) sprintf(" (Hallmark rank %d/50)", r$hallmark_rank) else "") }
for (a in unique(R$analysis[!grepl("^GTEx body", R$analysis)])) { x <- R[analysis == a]
  say("%s:", a); for (s in KEY) say("   %s", fmt(x, s))
  say("   top 8 Hallmark sets: %s", paste(head(x[collection == "Hallmark", sprintf("%s %s (FDR %.1g)", sub("HALLMARK_", "", set), Direction, FDR)], 8), collapse = "; ")) }
if (length(tf)) {
  B <- R[grepl("^GTEx body", analysis)]; nt <- uniqueN(B$analysis)
  cnt <- B[set %in% KEY, .(tissues_up_FDR05 = sum(Direction == "Up" & FDR < .05), tissues_down_FDR05 = sum(Direction == "Down" & FDR < .05)), by = set][order(-tissues_up_FDR05)]
  fwrite(cnt, file.path(OUT, "standard_genesets_body_tissue_counts.tsv"), sep = "\t")
  say("GTEx body tissues (%d): number of tissues with each set up / down in slow death (FDR < 0.05): %s", nt,
      paste(cnt[, sprintf("%s %d/%d", sub("^(HALLMARK|GOBP)_", "", set), tissues_up_FDR05, tissues_down_FDR05)], collapse = "; "))
} else say("no per-tissue t files found in %s (run 31_gtex_body.R first); body-tissue part skipped", tdir)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
