# 18_cnv_coupling.R
# CNV 耦合 vs CNV 独立位点分类
suppressPackageStartupMessages(library(data.table))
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

cnv <- fread(file.path(L, "cnv_locus.tsv"))
lg  <- fread(file.path(RES, "enrichment/locus_genes.tsv"), select = "locus_id")
rt  <- fread(file.path(DATA, "new/DB/region_table.tsv"), select = c("region_id","n_engines"))
lf  <- fread(file.path(RES, "differential/new_DB_Leaf_drought.tsv"), select = c("region_id","status"))
rf  <- fread(file.path(RES, "differential/new_DB_Root_drought.tsv"), select = c("region_id","status"))

d <- cnv[locus_id %in% lg$locus_id]
d <- merge(d, rt, by.x = "locus_id", by.y = "region_id", all.x = TRUE)
d <- merge(d, lf, by.x = "locus_id", by.y = "region_id", all.x = TRUE)
setnames(d, "status", "Leaf")
d <- merge(d, rf, by.x = "locus_id", by.y = "region_id", all.x = TRUE)
setnames(d, "status", "Root")

q75 <- quantile(d$cpm_mean, 0.75, na.rm = TRUE)
d[, class := "other"]
d[cnv_like == 1 & ((lfc_Leaf > 0 & mean_log2r > 0) | (lfc_Root > 0 & mean_log2r > 0)),
  class := "CNV_coupled"]
d[cnv_like == 0 & cpm_mean >= q75, class := "CNV_independent"]
d[, class := factor(class, levels = c("CNV_coupled","CNV_independent","other"))]
fwrite(d, file.path(L, "cnv_coupling.tsv"), sep = "\t")

tab <- d[, .N, by = .(class)]; tab[, pct := 100 * N / sum(N)]
fwrite(tab, file.path(L, "cnv_class_summary.tsv"), sep = "\t")
cat(sprintf("[18] n=%d, q75 CPM=%.4f, Spearman=%.3f\n", nrow(d), q75,
            cor(d$cpm_mean, d$mean_log2r, method = "spearman", use = "complete.obs")))
print(tab)

# 统计检验
sp <- cor.test(d$cpm_mean, d$mean_log2r, method = "spearman")
kw <- kruskal.test(cpm_mean ~ cnv_like, data = d)
tab_leaf <- table(d$Leaf, d$class); tab_root <- table(d$Root, d$class)
ch_leaf <- suppressWarnings(chisq.test(tab_leaf, simulate.p.value = TRUE, B = 2000))
ch_root <- suppressWarnings(chisq.test(tab_root, simulate.p.value = TRUE, B = 2000))
st <- data.table(
  test = c("Spearman CPM vs CNV log2R", "Kruskal CPM ~ CNV-like",
           "Chi-square Leaf status x class", "Chi-square Root status x class"),
  statistic = c(unname(sp$estimate), unname(kw$statistic), unname(ch_leaf$statistic), unname(ch_root$statistic)),
  p = c(sp$p.value, kw$p.value, ch_leaf$p.value, ch_root$p.value))
fwrite(st, file.path(L, "cnv_stats.tsv"), sep = "\t")
print(st)

bx <- rbind(
  d[, .(class, metric = "eccDNA CPM (log10)", value = log10(cpm_mean + 1e-3))],
  d[, .(class, metric = "CNV |log2R|", value = abs(mean_log2r))])
bx <- bx[is.finite(value)]
bx[, metric := factor(metric, levels = c("eccDNA CPM (log10)", "CNV |log2R|"))]

kw <- bx[, .(p = kruskal.test(value ~ class)$p.value), by = metric]
pw <- rbindlist(lapply(levels(bx$metric), function(m) {
  x <- bx[metric == m]
  cmb <- combn(levels(bx$class), 2, simplify = FALSE)
  rbindlist(lapply(cmb, function(g) {
    w <- wilcox.test(x[class == g[1], value], x[class == g[2], value])
    data.table(metric = factor(m, levels = levels(bx$metric)),
               pair = paste(g[1], "vs", g[2]), p = w$p.value)
  }))
}))
fwrite(kw, file.path(L, "cnv_class_kw.tsv"), sep = "\t")
fwrite(pw, file.path(L, "cnv_class_pairwise.tsv"), sep = "\t")


print(kw); print(pw[p < 0.05])
