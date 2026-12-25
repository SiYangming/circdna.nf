# 19_te_breakpoint.R
# TE 超家族富集 + 断点窗口 + 断点序列特征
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
EPI <- file.path(RES, "epigenome")

lg <- fread(file.path(RES, "enrichment/locus_genes.tsv"), select = c("locus_id","size"))
lf <- fread(file.path(RES, "differential/new_DB_Leaf_drought.tsv"), select = c("region_id","status"))
rf <- fread(file.path(RES, "differential/new_DB_Root_drought.tsv"), select = c("region_id","status"))
rt <- fread(file.path(DATA, "new/DB/region_table.tsv"), select = c("region_id","n_engines"))

sets <- list()
for (nm in c("Leaf","Root")) {
  d <- if (nm == "Leaf") lf else rf
  for (st in c("Induced","Lost","Shared")) sets[[paste(nm, st, sep = "_")]] <- d[status == st, region_id]
}

te <- fread(file.path(EPI, "te_locus.tsv"))
te <- merge(te, lg, by = "locus_id")
sf <- grep("^te_", names(te), value = TRUE)
BG <- nrow(te)

res <- rbindlist(lapply(names(sets), function(s) {
  q <- intersect(sets[[s]], te$locus_id)
  rbindlist(lapply(sf, function(f) {
    a <- sum(te[locus_id %in% q, get(f)] > 0); M <- length(q)
    K <- sum(te[[f]] > 0); N <- BG
    ft <- fisher.test(matrix(c(a, M - a, K - a, N - K - (M - a)), 2))
    data.table(set = s, feature = sub("^te_", "", f),
               pct_query = 100 * a / M, pct_bg = 100 * K / N,
               OR = unname(ft$estimate), p = ft$p.value)
  }))
}))
res[, FDR := p.adjust(p, "BH"), by = feature]
fwrite(res, file.path(RES, "layers/te_enrichment.tsv"), sep = "\t")

# 断点序列特征（boxplot + Wilcoxon 检验）
bs <- fread(file.path(EPI, "breakpoint_seq.tsv"))
bs[, type := factor(type, levels = c("locus","random"))]
feat <- c("microhomology","IR_len","GC_pct","G_run")
long <- melt(bs, id.vars = c("locus_id","type"), measure.vars = feat,
             variable.name = "feature", value.name = "value")
long[, feature := factor(feature, levels = feat)]

st <- long[, {
  w <- wilcox.test(value ~ type)
  .(p = w$p.value,
    med_locus = median(value[type == "locus"], na.rm = TRUE),
    med_random = median(value[type == "random"], na.rm = TRUE),
    delta = median(value[type == "locus"], na.rm = TRUE) - median(value[type == "random"], na.rm = TRUE))
}, by = feature]
st[, star := fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "ns")]
st[, lab := sprintf("%s\n%s  (%s)", feature,
                    ifelse(p < 1e-300, "P < 1e-300", paste("P =", formatC(p, format = "e", digits = 1))), star)]
lab_map <- setNames(st$lab, st$feature)
long[, feat_lab := factor(lab_map[as.character(feature)], levels = lab_map[feat])]
fwrite(st, file.path(RES, "layers/breakpoint_features_stats.tsv"), sep = "\t")

cat("[19] breakpoint features stats:\n"); print(st)

cat("[19] TE enrichment rows:", nrow(res), " sig:", res[FDR < 0.05, .N], "\n")
print(res[FDR < 0.05][order(feature, p)][1:min(8, .N)])
