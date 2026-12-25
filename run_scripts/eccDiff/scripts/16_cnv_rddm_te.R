# 16_cnv_rddm_te.R
# 新位点 × CNV / RdDM(CHH-24nt) / TE
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
L <- file.path(RES, "layers")
EPI <- file.path(RES, "epigenome")
OUT <- file.path(L, "cnv_rddm_te.tsv")

gs <- fread(file.path(RES, "enrichment/gene_sets.tsv"))
lg <- fread(file.path(RES, "enrichment/locus_genes.tsv"))
bg <- fread(file.path(RES, "enrichment/background_genes.tsv"))$gene
sets <- split(gs$gene_id, gs$set); sets <- sets[names(sets) != "all"]

# ---- CNV ----
cnv <- fread(cmd = paste("gzip -dc", shQuote(file.path(L, "cnv_bins.tsv.gz"))))
cnv[, start := as.integer(start)]
cnv2 <- cnv[, .(chrom, start, end, log2r)]
loci <- unique(gs[, .(gene_id, locus_id)])
rt <- fread(file.path(DATA, "new/DB/region_table.tsv"), select = c("region_id","chrom","start","end"))
rt <- rt[region_id %in% lg$locus_id]
rt[, chrom := paste0("chr", chrom)]
setkey(rt, chrom, start, end); setkey(cnv2, chrom, start, end)
ov <- foverlaps(cnv2, rt, by.x = c("chrom","start","end"), nomatch = 0L)
ov[, w := pmax(0, pmin(end, i.end) - pmax(start, i.start))]
cnv_locus <- ov[, .(log2r = weighted.mean(log2r, pmax(w, 1))), by = region_id]

# ---- RdDM：CHH hypo 显著 DMR × siRNA ----
dmr <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_dmr.tsv.gz"))))
setnames(dmr, c("feature","locus_id","n","sig_n","sum_diff","min_q"))
chh <- unique(dmr[grepl("CHH", feature) & sig_n > 0, locus_id])
sir <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_sirna.tsv.gz"))), select = 1:3)
setnames(sir, c("feature","locus_id","n_cluster"))

# ---- TE ----
te_ids <- lg[repeat_bp > 0, locus_id]
te_class <- lg[repeat_bp > 0, .(locus_id, repeat_classes)]

res <- rbindlist(lapply(names(sets), function(s) {
  q <- intersect(sets[[s]], bg)
  m <- unique(loci[gene_id %in% q, locus_id])
  if (length(m) < 20) return(NULL)
  # CNV
  cq <- cnv_locus[region_id %in% m, log2r]
  cb <- cnv_locus[!region_id %in% m, log2r]
  cw <- if (length(cq) > 10) wilcox.test(cq, cb)$p.value else NA_real_
  # RdDM coupling
  a <- sum(m %in% chh & m %in% sir$locus_id); b <- sum(m %in% chh) - a
  c <- sum(m %in% sir$locus_id) - a; d <- length(m) - a - b - c
  rp <- tryCatch(fisher.test(matrix(c(a, b, c, d), 2))$p.value, error = function(e) NA_real_)
  ror <- tryCatch(unname(fisher.test(matrix(c(a, b, c, d), 2))$estimate), error = function(e) NA_real_)
  # TE
  ta <- sum(m %in% te_ids); tb <- length(m) - ta
  tc_ <- sum(bg_loci <- unique(loci$locus_id) %in% te_ids) - ta
  N <- length(unique(loci$locus_id))
  tp <- tryCatch(fisher.test(matrix(c(ta, tb, tc_, N - ta - tb - tc_), 2))$p.value,
                 error = function(e) NA_real_)
  tor <- tryCatch(unname(fisher.test(matrix(c(ta, tb, tc_, N - ta - tb - tc_), 2))$estimate),
                  error = function(e) NA_real_)
  data.table(set = s, n_loci = length(m),
             cnv_delta = mean(cq, na.rm = TRUE) - mean(cb, na.rm = TRUE), cnv_p = cw,
             rddm_OR = ror, rddm_p = rp,
             te_pct = 100 * ta / length(m), te_OR = tor, te_p = tp)
}))
res[, `:=`(cnv_FDR = p.adjust(cnv_p, "BH"), rddm_FDR = p.adjust(rddm_p, "BH"),
           te_FDR = p.adjust(te_p, "BH"))]
fwrite(res, OUT, sep = "\t")
print(res[order(te_p)][1:6, .(set, n_loci, cnv_delta, cnv_FDR, rddm_OR, rddm_FDR, te_OR, te_FDR)])
cat("[16] ->", OUT, "\n")
