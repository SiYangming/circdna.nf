# 图 S04：ecc 断点 ±2 kb 多组学信号（按 detail_cat 分类，start / end 断点分开）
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

prof <- fread(file.path(RES, "epigenome", "breakpoint_profiles_multitrack.tsv"))
prof[, signal := signal_mean]                       # 位点间均值（覆盖度类信号可直接解释）
prof[, x := bin * 100 - 1950]                       # bin 中心相对断点 (bp)
CAT <- c("Exon", "Intron", "Intergenic", "Other")
prof[, cat := factor(cat, levels = CAT)]
prof[, endpoint := factor(endpoint, levels = c("start", "end"),
                          labels = c("start breakpoint", "end breakpoint"))]
cat_col <- setNames(ncs_pal(length(CAT), "npg"), CAT)
n_cat <- prof[bin == 0, .(n = max(n_loci)), by = cat]
sub_n <- paste(sprintf("%s n=%s", n_cat$cat, format(n_cat$n, big.mark = ",")), collapse = " | ")

# ---- 1) ATAC：4 组 × 2 断点，按分类着色 ----
a <- prof[grepl("^ATAC_", track)]
a[, group := factor(group, levels = c("Leaf_CT","Leaf_DT4","Root_CT","Root_DT4"))]
p1 <- ggplot(a, aes(x, pmax(signal, 0.01), colour = cat)) +
  geom_line(linewidth = 0.45) +
  facet_grid(group ~ endpoint) +
  scale_y_log10() +
  scale_colour_manual(values = cat_col, name = "Locus class") +
  labs(x = "Distance to breakpoint (bp)", y = "Mean ATAC signal (CPM, log10)",
       subtitle = paste0("ATAC-seq around eccDNA breakpoints | ", sub_n)) +
  theme_d(legend_pos = "bottom")
save3(p1, "bp_atac_category", "integration", w = 170, h = 150)

# ---- 2) 其他组学：siRNA / DMR(CHH,CHG,CpG) / TE（400 bp 平滑） ----
e <- prof[!grepl("^ATAC_", track)]
e[, bin2 := bin %/% 4L]
e <- e[, .(signal = mean(signal), x = mean(x)), by = .(track, group, cat, endpoint, bin2)]
# 各 track 的样本维度不同：siRNA 为 8 样本合并的 cluster，TE 为注释（无样本维度），DMR 分叶/根
e[, tlab := fcase(
  track == "siRNA24nt", "24nt siRNA clusters (8-sample pooled)",
  track == "TE",        "TE annotation (sample-free)",
  default = paste0(sub("^DMR_", "", track), " DMR (", tolower(group), ")"))]
LV2 <- c("24nt siRNA clusters (8-sample pooled)",
         "CHH DMR (leaf)", "CHH DMR (root)",
         "CHG DMR (leaf)", "CHG DMR (root)",
         "CpG DMR (leaf)", "CpG DMR (root)",
         "TE annotation (sample-free)")
e[, tlab := factor(tlab, levels = LV2)]
p2 <- ggplot(e, aes(x, signal, colour = cat)) +
  geom_line(linewidth = 0.45) +
  facet_grid(tlab ~ endpoint, scales = "free_y") +
  scale_colour_manual(values = cat_col, name = "Locus class") +
  labs(x = "Distance to breakpoint (bp, 400 bp bins)",
       y = "Mean signal (coverage / cluster count)",
       subtitle = paste0("siRNA clusters / DNA methylation DMR / TE around eccDNA breakpoints | ", sub_n)) +
  theme_d(legend_pos = "bottom")
save3(p2, "bp_epigenome_category", "integration", w = 175, h = 235)

# ---- 3) 热图：起点 vs 终点信号形状对比 ----
h <- prof[, .(signal = mean(signal)), by = .(track, group, cat, endpoint, bin, x)]
h[, rowlab := paste0(track, " | ", group, " | ", cat)]
ord <- h[grepl("^start", endpoint) & bin == 20][order(-signal), rowlab]
h[, rowlab := factor(rowlab, levels = rev(ord))]
h[, z := as.numeric(scale(signal)), by = .(track, group, cat, endpoint)]
h[is.na(z), z := 0]                                  # 恒定行（sd=0）置 0，保证所有 track 都画出
p3 <- ggplot(h, aes(x, rowlab, fill = z)) +
  geom_tile() +
  facet_wrap(~ endpoint, ncol = 1) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                       midpoint = 0, name = "z-score") +
  labs(x = "Distance to breakpoint (bp)", y = NULL,
       subtitle = sprintf("%d track×group×class rows; z-score across bins", uniqueN(h$rowlab))) +
  theme_d() + theme(axis.text.y = element_text(size = 3.6), axis.ticks.y = element_blank(),
                    panel.spacing.y = unit(3, "pt"))
save3(p3, "bp_multitrack_heatmap", "integration", w = 180, h = 240)
