# 13_epi_fisher.R
# 新位点 × 表观特征（ATAC/WGBS/siRNA）的位点级 Fisher + 描述统计
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR  <- file.path(RES, "enrichment")
EPI  <- file.path(RES, "epigenome")
OUT  <- file.path(EPI, "feature_fisher.tsv")

rd <- function(f) if (grepl("\\.gz$", f)) fread(cmd = paste("gzip -dc", shQuote(f))) else fread(f)

lg <- fread(file.path(ENR, "locus_genes.tsv"), select = c("locus_id", "size"))
rt <- fread(file.path(DATA, "new/DB/region_table.tsv"))
lf <- fread(file.path(RES, "differential/new_DB_Leaf_drought.tsv"))
rf <- fread(file.path(RES, "differential/new_DB_Root_drought.tsv"))
cm <- fread(file.path(RES, "summary/cm881_to_db_map.tsv"))

sets <- list(
  all          = lg$locus_id,
  core         = rt[n_engines >= 2 & organelle == "nuclear", region_id],
  CE2          = rt[organelle == "nuclear" & grepl("CE2", engines), region_id],
  CF           = rt[organelle == "nuclear" & grepl("CF",  engines), region_id],
  FC           = rt[organelle == "nuclear" & grepl("FC",  engines), region_id],
  Leaf_Induced = lf[status == "Induced", region_id],
  Leaf_Lost    = lf[status == "Lost", region_id],
  Leaf_Shared  = lf[status == "Shared", region_id],
  Root_Induced = rf[status == "Induced", region_id],
  Root_Lost    = rf[status == "Lost", region_id],
  Root_Shared  = rf[status == "Shared", region_id]
)
BG <- lg$locus_id
SIZE <- setNames(lg$size, lg$locus_id)

atac <- rd(file.path(EPI, "epi_atac.tsv.gz"))
setnames(atac, c("feature","locus_id","n","bp","max_signal"))
dmr  <- rd(file.path(EPI, "epi_dmr.tsv.gz"))
setnames(dmr, c("feature","locus_id","n","sig_n","sum_diff","min_q"))
sir  <- rd(file.path(EPI, "epi_sirna.tsv.gz"))
setnames(sir, c("feature","locus_id","n_cluster","n_mirna",
                "con_206_R","con_206_Y","con_HZ_R","con_HZ_Y",
                "DT4_206_R","DT4_206_Y","DT4_HZ_R","DT4_HZ_Y"))

atac[, family := fifelse(grepl("^atac_ATAC", feature), "atac_sample",
                  fifelse(grepl("^atac_repro", feature), "atac_repro", "atac_ocr"))]
dmr[, family := "wgbs_dmr"]

fisher_row <- function(set_name, feature, family, ids, q_ids) {
  in_bg <- BG %in% ids
  in_q  <- q_ids %in% ids
  a <- sum(in_q); b <- length(q_ids) - a
  c <- sum(in_bg) - a; d <- length(BG) - sum(in_bg) - b
  ft <- fisher.test(matrix(c(a, b, c, d), 2), alternative = "two.sided")
  data.table(set = set_name, feature = feature, family = family,
             n_bg = sum(in_bg), n_query = length(q_ids),
             pct_bg = 100 * sum(in_bg) / length(BG),
             pct_query = 100 * a / length(q_ids),
             OR = unname(ft$estimate), p = ft$p.value)
}

res <- list()
for (s in names(sets)) {
  q <- intersect(sets[[s]], BG)
  if (length(q) < 20) next
  for (f in unique(atac$feature)) {
    res[[length(res) + 1]] <- fisher_row(s, f, atac[feature == f, family[1]],
                                         atac[feature == f, locus_id], q)
  }
  for (f in unique(dmr$feature)) {
    # 主口径：仅显著 DMR（sig_n>0）；另存 all-DMR 的 n
    res[[length(res) + 1]] <- fisher_row(s, f, "wgbs_dmr_sig",
                                         dmr[feature == f & sig_n > 0, locus_id], q)
  }
}
# siRNA：任一组有 reads 即阳性
for (s in names(sets)) {
  q <- intersect(sets[[s]], BG)
  if (length(q) < 20) next
  res[[length(res) + 1]] <- fisher_row(s, "sirna_24nt", "sirna", sir$locus_id, q)
}
out <- rbindlist(res)
out[, FDR := p.adjust(p, "BH"), by = family]
setorder(out, family, p)
fwrite(out, OUT, sep = "\t")
cat(sprintf("[13] tests=%d, FDR<0.05: %d\n", nrow(out), out[FDR < 0.05, .N]))
print(out[FDR < 0.05][order(family, p)][1:min(10, .N),
      .(set, feature, family, pct_query, pct_bg, OR, FDR)])
cat("[13] ->", OUT, "\n")
