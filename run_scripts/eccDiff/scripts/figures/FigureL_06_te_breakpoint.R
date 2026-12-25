# 图 L06：TE 超家族富集 + 断点窗口 + 断点序列特征（只读 02/eccDiff/results）
.get_here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  dirname(normalizePath(f))
}
source(local({
  .ec_theme <- c(file.path(.get_here(), "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
L   <- file.path(RES, "layers")
EPI <- file.path(RES, "epigenome")

res <- fread(file.path(L, "te_enrichment.tsv"))
lf  <- fread(file.path(RES, "differential", "new_DB_Leaf_drought.tsv"), select = c("region_id","status"))
rf  <- fread(file.path(RES, "differential", "new_DB_Root_drought.tsv"), select = c("region_id","status"))
sets <- list()
for (nm in c("Leaf","Root")) {
  d <- if (nm == "Leaf") lf else rf
  for (stt in c("Induced","Lost","Shared")) sets[[paste(nm, stt, sep = "_")]] <- d[status == stt, region_id]
}

p1 <- ggplot(res[feature != "Other" & set != "core"], aes(feature, set, fill = log2(pmax(OR, 0.01)))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up, midpoint = 0, name = "log2 OR") +
  labs(x = "TE superfamily", y = NULL) +
  theme_d(x_angle = 35)
save3(p1, "te_superfamily", "integration", w = 110, h = 82)

bp <- fread(file.path(EPI, "te_breakpoint.tsv"))
bpl <- melt(bp, id.vars = c("wid","locus_id","endpoint","window"),
            variable.name = "feature", value.name = "n")
bpl[, sf := sub("^te_", "", feature)]
bpl[, set := NA_character_]
for (s in names(sets)) bpl[locus_id %in% sets[[s]], set := s]
bpl[, grp := fifelse(is.na(set), "background", set)]
agg <- bpl[sf != "Other", .(mean_n = mean(n)), by = .(grp, window, endpoint, sf)]
agg[, grp := factor(grp, levels = c("background", names(sets)))]
p2 <- ggplot(agg[endpoint == "start"], aes(grp, mean_n, fill = sf)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_manual(values = ncs_pal(6, "npg"), name = NULL) +
  labs(x = NULL, y = "Mean TE count in breakpoint window") +
  theme_d(x_angle = 45, legend_pos = "bottom") +
  guides(fill = guide_legend(ncol = 3))
save3(p2, "te_breakpoint_windows", "integration", w = 140, h = 90)

bs <- fread(file.path(EPI, "breakpoint_seq.tsv"))
bs[, type := factor(type, levels = c("locus","random"))]
feat <- c("microhomology","IR_len","GC_pct","G_run")
long <- melt(bs, id.vars = c("locus_id","type"), measure.vars = feat,
             variable.name = "feature", value.name = "value")
long[, feature := factor(feature, levels = feat)]
st <- fread(file.path(L, "breakpoint_features_stats.tsv"))
st[, star := fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "ns")]
st[, lab := sprintf("%s\n%s  (%s)", feature,
                    ifelse(p < 1e-300, "P < 1e-300", paste("P =", formatC(p, format = "e", digits = 1))), star)]
lab_map <- setNames(st$lab, st$feature)
long[, feat_lab := factor(lab_map[as.character(feature)], levels = lab_map[feat])]
p3 <- ggplot(long, aes(type, value, fill = type)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.55) +
  facet_wrap(~ feat_lab, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(locus = COL$treat, random = COL$ns), guide = "none") +
  labs(x = NULL, y = "Value",
       subtitle = sprintf("eccDNA breakpoints (n = %s) vs size-matched random (n = %s) | Wilcoxon rank-sum, *** P<0.001, ** P<0.01, * P<0.05",
                          format(sum(bs$type == "locus"), big.mark = ","),
                          format(sum(bs$type == "random"), big.mark = ","))) +
  theme_d() + theme(strip.text = element_text(size = 5.5))
save3(p3, "breakpoint_features", "integration", w = 160, h = 85)
