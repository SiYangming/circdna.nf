# 22_network_multi_evidence.R
# 模块富集 + 多证据位点 + eccDNA-TF-GRN 子网络
suppressPackageStartupMessages({ library(data.table); library(igraph) })
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
source(local({
  .ec_theme <- c(file.path(HERE, "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
L <- file.path(RES, "layers")
EPI <- file.path(RES, "epigenome")

# ---- DEG（任一对比） ----
deg <- unique(unlist(lapply(c("HZ_Y","HZ_R","206_Y","206_R"), function(ct) {
  d <- fread(file.path(L, sprintf("DT4_vs_con_%s.csv", ct)))
  setnames(d, 1, "gene")
  d[!is.na(padj) & padj < 0.05, gene]
})))

# ---- 模块 ----
mod <- fread(file.path(L, "module_assignments.tsv"))
setnames(mod, c("gene","module"))
hub <- fread(file.path(L, "module_hubs.tsv"))

# ---- 位点基因展开 ----
lg <- fread(file.path(RES, "enrichment/locus_genes.tsv"), select = c("locus_id","gene_ids","n_genes"))
ex <- lg[, .(gene = unlist(strsplit(gene_ids, ";", fixed = TRUE))), by = locus_id]
ex <- ex[grepl("^Os[0-9]{2}g[0-9]{7}$", gene)]
ex[, `:=`(is_deg = gene %in% deg, is_hub = gene %in% hub$gene_id)]
flag_gene <- ex[, .(deg = as.integer(any(is_deg)), hub = as.integer(any(is_hub))), by = locus_id]

# ---- 其他层 ----
cnv <- fread(file.path(L, "cnv_coupling.tsv"), select = c("locus_id","class","cpm_mean"))
lf <- fread(file.path(RES, "differential/new_DB_Leaf_drought.tsv"), select = c("region_id","status"))
rf <- fread(file.path(RES, "differential/new_DB_Root_drought.tsv"), select = c("region_id","status"))
te <- fread(file.path(EPI, "te_locus.tsv"))
te[, te_flag := as.integer(te_LTR + te_TIR + te_Helitron + te_LINE + te_SINE > 0)]
sir <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_sirna.tsv.gz"))), select = 1:3)
setnames(sir, c("feature","locus_id","n_cluster")); sir[, si_flag := as.integer(n_cluster > 0)]
dmr <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_dmr.tsv.gz"))))
setnames(dmr, c("feature","locus_id","n","sig_n","sum_diff","min_q"))
chh <- unique(dmr[grepl("CHH", feature) & sig_n > 0, locus_id])

d <- Reduce(function(a, b) merge(a, b, by = "locus_id", all.x = TRUE), list(
  cnv, flag_gene, te[, .(locus_id, te_flag)], sir[, .(locus_id, si_flag)]))
d <- merge(d, lf, by.x = "locus_id", by.y = "region_id", all.x = TRUE)
setnames(d, "status", "Leaf")
d <- merge(d, rf, by.x = "locus_id", by.y = "region_id", all.x = TRUE)
setnames(d, "status", "Root")
d[, `:=`(diff_flag = as.integer((!is.na(Leaf) & Leaf != "Absent") |
                                (!is.na(Root) & Root != "Absent")),
         chh_flag = as.integer(locus_id %in% chh),
         cnv_flag = as.integer(class == "CNV_coupled"))]
d[is.na(deg), deg := 0L]; d[is.na(hub), hub := 0L]
d[is.na(te_flag), te_flag := 0L]; d[is.na(si_flag), si_flag := 0L]; d[is.na(chh_flag), chh_flag := 0L]
d[, score := diff_flag + cnv_flag + te_flag + si_flag + chh_flag + deg + hub]
fwrite(d, file.path(L, "multi_evidence_loci.tsv"), sep = "\t")
cat("[22] score distribution:\n"); print(table(d$score))

# ---- 模块富集 ----
bg <- unique(mod$gene)
gst <- fread(file.path(RES, "enrichment/gene_sets.tsv"))
sm <- rbindlist(lapply(setdiff(unique(gst$set), "all"), function(s) {
  q <- intersect(gst[set == s, gene_id], bg); M <- length(q); N <- length(bg)
  rbindlist(lapply(unique(mod$module), function(m) {
    a <- sum(q %in% mod[module == m, gene]); K <- sum(bg %in% mod[module == m, gene])
    ft <- fisher.test(matrix(c(a, M - a, K - a, N - K - (M - a)), 2))
    data.table(set = s, module = m, OR = unname(ft$estimate), p = ft$p.value,
               pct_q = 100 * a / M, pct_bg = 100 * K / N)
  }))
}))
sm[, FDR := p.adjust(p, "BH"), by = set]
fwrite(sm, file.path(L, "module_enrichment_new.tsv"), sep = "\t")

# 基因共表达网络（network）已移除：节点为基因，非 ecc 位点层统计
