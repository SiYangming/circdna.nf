# 14_rnaseq_assoc.R
# 新位点基因集 × RNA-seq 4 个对比（HZ/206 × 叶/根）
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
OUT  <- file.path(RES, "layers", "rnaseq_assoc.tsv")

gs <- fread(file.path(RES, "enrichment/gene_sets.tsv"))
sets <- split(gs$gene_id, gs$set)
sets <- sets[names(sets) != "all"]
conts <- c("HZ_Y","HZ_R","206_Y","206_R")

rd <- function(f) {
  x <- fread(file.path(RES, "layers", f))
  setnames(x, 1, "gene")
  x
}
res <- list()
for (ct in conts) {
  d <- rd(sprintf("DT4_vs_con_%s.csv", ct))
  d <- d[!is.na(log2FoldChange) & !is.na(padj)]
  bg <- intersect(unique(d$gene), unique(gs$gene_id))
  deg <- d[gene %in% bg & padj < 0.05, gene]
  dd <- d[gene %in% bg]
  for (s in names(sets)) {
    q <- intersect(sets[[s]], bg); M <- length(q)
    if (M < 20) next
    a <- sum(q %in% deg); K <- length(deg); N <- length(bg)
    ft <- fisher.test(matrix(c(a, M - a, K - a, N - K - (M - a)), 2))
    ql <- dd[gene %in% q, log2FoldChange]; bl <- dd[gene %in% setdiff(bg, q), log2FoldChange]
    w <- wilcox.test(ql, bl)
    res[[length(res) + 1]] <- data.table(
      contrast = ct, set = s, n_genes = M, n_deg = a,
      OR = unname(ft$estimate), p = ft$p.value,
      median_lfc_query = median(ql), median_lfc_bg = median(bl),
      delta_lfc = median(ql) - median(bl), mwu_p = w$p.value)
  }
}
out <- rbindlist(res)
out[, FDR := p.adjust(p, "BH"), by = contrast]
fwrite(out, OUT, sep = "\t")
cat(sprintf("[14] rows=%d, DEG-enrich FDR<0.05: %d\n", nrow(out), out[FDR < 0.05, .N]))
print(out[FDR < 0.05][order(contrast, p)][1:min(8, .N),
      .(contrast, set, n_genes, n_deg, OR, FDR, delta_lfc)])
