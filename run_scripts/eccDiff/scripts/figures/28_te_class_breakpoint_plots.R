# =============================================================================
# 28_te_class_breakpoint_plots.R
# 按 ecc 位点的 TE 类别（LTR_Gypsy / LTR_Copia / LTR_Other / DNA_TIR / Other_TE / No_TE）
# 分组，绘制断点 ±2 kb（start / end 分开）多组学信号分布 + 中心 vs 侧翼 + 类别富集
# 输入: results/epigenome/breakpoint_profiles_multitrack_te.tsv
#       results/epigenome/te_class_center_summary.tsv
#       results/epigenome/te_class_breakpoint_stats.tsv
#       results/epigenome/te_class_kruskal_stats.tsv
#       results/epigenome/te_class_enrichment_vs_bg.tsv
# 输出: figures/te_breakpoint/bp_atac_te_class, bp_epigenome_te_class,
#       bp_multitrack_heatmap_te, bp_center_mean_te_class,
#       te_class_enrichment_vs_bg, bp_center_vs_flank_tile  (png/svg/pdf)
# =============================================================================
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

TE_LEVELS <- c("LTR_Gypsy", "LTR_Copia", "LTR_Other", "DNA_TIR", "Other_TE", "No_TE")
TE_LAB <- c(LTR_Gypsy = "LTR/Gypsy", LTR_Copia = "LTR/Copia", LTR_Other = "LTR/other",
            DNA_TIR = "DNA transposon (TIR/MITE)", Other_TE = "Other TE", No_TE = "No TE")
TE_SHORT <- c(LTR_Gypsy = "LTR/Gypsy", LTR_Copia = "LTR/Copia", LTR_Other = "LTR/other",
              DNA_TIR = "DNA-TE", Other_TE = "Other TE", No_TE = "No TE")
te_col <- setNames(ncs_pal(6, "npg"), TE_LEVELS)
te_col[["No_TE"]] <- "#8C8C8C"

prof <- fread(file.path(RES, "epigenome", "breakpoint_profiles_multitrack_te.tsv"))
prof[, te_class := factor(te_class, levels = TE_LEVELS)]
prof[, x := bin * 100 - 1950]                 # bin 中心相对断点 (bp)
prof[, endpoint := factor(endpoint, levels = c("start", "end"),
                          labels = c("start breakpoint", "end breakpoint"))]
n_cls <- prof[bin == 0, .(n = max(n_loci)), by = te_class]
sub_n <- paste(sprintf("%s n=%s", TE_SHORT[as.character(n_cls$te_class)],
                       format(n_cls$n, big.mark = ",")), collapse = " | ")

# ---- 1) ATAC：4 组 × 2 断点，按 TE 类别着色（中位数，避免少数极端位点主导均值） ----
a <- prof[grepl("^ATAC_", track)]
a[, group := factor(group, levels = c("Leaf_CT", "Leaf_DT4", "Root_CT", "Root_DT4"))]
p1 <- ggplot(a, aes(x, pmax(signal_median, 0.01), colour = te_class)) +
  geom_line(linewidth = 0.4) +
  facet_grid(group ~ endpoint) +
  scale_y_log10() +
  scale_colour_manual(values = te_col, labels = TE_LAB, name = "TE class") +
  labs(x = "Distance to breakpoint (bp)", y = "Median ATAC signal (CPM, log10)",
       subtitle = paste0("ATAC-seq around eccDNA breakpoints (by locus TE class) | ", sub_n)) +
  theme_d(legend_pos = "bottom") +
  theme(plot.subtitle = element_text(size = 5.6)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
save3(p1, "bp_atac_te_class", "te_breakpoint", w = 170, h = 155)

# ---- 2) siRNA24nt / DMR / TE 覆盖（400 bp 平滑，按 TE 类别着色） ------------
e <- prof[!grepl("^ATAC_", track)]
e[, bin2 := bin %/% 4L]
e <- e[, .(signal = mean(signal_mean), x = mean(x)), by = .(track, group, te_class, endpoint, bin2)]
e[, tlab := fcase(
  track == "siRNA24nt", "24nt siRNA clusters (8-sample pooled)",
  track == "TE",        "TE annotation (MSU7, TE classes union)",
  grepl("^DMR_", track), paste0(sub("^DMR_[A-Za-z]+_", "", track), " DMR (",
                                tolower(sub("^DMR_([A-Za-z]+)_.*$", "\\1", track)), ")"))]
LV2 <- c("24nt siRNA clusters (8-sample pooled)",
         "CHH DMR (leaf)", "CHH DMR (root)",
         "CHG DMR (leaf)", "CHG DMR (root)",
         "CpG DMR (leaf)", "CpG DMR (root)",
         "TE annotation (MSU7, TE classes union)")
e[, tlab := factor(tlab, levels = LV2)]
p2 <- ggplot(e, aes(x, signal, colour = te_class)) +
  geom_line(linewidth = 0.4) +
  facet_grid(tlab ~ endpoint, scales = "free_y") +
  scale_colour_manual(values = te_col, labels = TE_LAB, name = "TE class") +
  labs(x = "Distance to breakpoint (bp, 400 bp bins)",
       y = "Mean signal (coverage / cluster count)",
       subtitle = paste0("siRNA / DNA methylation DMR / TE coverage around eccDNA breakpoints | ", sub_n)) +
  theme_d(legend_pos = "bottom") +
  theme(plot.subtitle = element_text(size = 5.6)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
save3(p2, "bp_epigenome_te_class", "te_breakpoint", w = 175, h = 240)

# ---- 3) 热图：track × TE class 的信号形状（z-score across bins） ------------
h <- prof[, .(signal = mean(signal_mean)), by = .(track, group, te_class, endpoint, bin, x)]
h[, rowlab := paste0(track, " | ", te_class)]
ord <- h[grepl("^start", endpoint) & bin == 20][order(-signal), rowlab]
h[, rowlab := factor(rowlab, levels = rev(ord))]
h[, z := as.numeric(scale(signal)), by = .(track, group, te_class, endpoint)]
h[is.na(z), z := 0]
p3 <- ggplot(h, aes(x, rowlab, fill = z)) +
  geom_tile() +
  facet_wrap(~ endpoint, ncol = 1) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                       midpoint = 0, name = "z-score") +
  labs(x = "Distance to breakpoint (bp)", y = NULL,
       subtitle = sprintf("%d track×TE-class rows; z-score across bins", uniqueN(h$rowlab))) +
  theme_d() + theme(axis.text.y = element_text(size = 4.2), axis.ticks.y = element_blank(),
                    panel.spacing.y = unit(3, "pt"))
save3(p3, "bp_multitrack_heatmap_te", "te_breakpoint", w = 175, h = 260)

# ---- 4) 中心 ±100 bp 平均信号（按 TE 类别）+ Kruskal-Wallis FDR ------------
summ <- fread(file.path(RES, "epigenome", "te_class_center_summary.tsv"))
kw <- fread(file.path(RES, "epigenome", "te_class_kruskal_stats.tsv"))
SEL <- c("ATAC_Leaf_CT", "ATAC_Leaf_DT4", "ATAC_Root_CT", "ATAC_Root_DT4",
         "siRNA24nt", "TE", "DMR_Leaf_CHH", "DMR_Root_CHH")
TRK_LAB <- c(ATAC_Leaf_CT = "ATAC Leaf CT", ATAC_Leaf_DT4 = "ATAC Leaf DT4",
             ATAC_Root_CT = "ATAC Root CT", ATAC_Root_DT4 = "ATAC Root DT4",
             siRNA24nt = "24nt siRNA clusters", TE = "TE coverage",
             DMR_Leaf_CHH = "CHH DMR (leaf)", DMR_Root_CHH = "CHH DMR (root)")
s <- summ[track %in% SEL]
# ATAC 的 mean 受少数极端位点主导（见 md 10.4 注 2），改用中位数；其余覆盖度类信号用均值
s[, val := fifelse(grepl("^ATAC_", track), median, mean)]
s[, te_class := factor(te_class, levels = TE_LEVELS)]
s[, track_f := factor(TRK_LAB[track], levels = unname(TRK_LAB[SEL]))]
s[, endpoint := factor(endpoint, levels = c("start", "end"),
                       labels = c("start breakpoint", "end breakpoint"))]
fmt_p <- function(p) ifelse(!is.finite(p) | p == 0, "<1e-300",
                     ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))
kw2 <- kw[track %in% SEL][, lab := paste0("KW FDR=", fmt_p(fdr)), by = .(track, endpoint)]
kw2[, track_f := factor(TRK_LAB[track], levels = unname(TRK_LAB[SEL]))]
kw2[, endpoint := factor(endpoint, levels = c("start", "end"),
                         labels = c("start breakpoint", "end breakpoint"))]
p4 <- ggplot(s, aes(te_class, val, fill = te_class)) +
  geom_col(width = 0.7, colour = NA) +
  geom_text(data = kw2, aes(x = 3.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.25, size = 1.75, family = FONT, colour = "grey25") +
  facet_grid(track_f ~ endpoint, scales = "free_y") +
  scale_fill_manual(values = te_col, labels = TE_LAB, name = "TE class") +
  scale_x_discrete(labels = TE_LAB[TE_LEVELS]) +
  labs(x = NULL, y = "Breakpoint-centered signal (±100 bp): median (ATAC) / mean (coverage tracks)",
       subtitle = "Center (±100 bp) signal by TE class; Kruskal-Wallis across 6 classes on all loci") +
  theme_d(x_angle = 35, legend_pos = "bottom") +
  theme(plot.subtitle = element_text(size = 5.6)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2))
save3(p4, "bp_center_mean_te_class", "te_breakpoint", w = 180, h = 205)

# ---- 5) ecc vs 背景：TE 类别分布富集 ----------------------------------------
en <- fread(file.path(RES, "epigenome", "te_class_enrichment_vs_bg.tsv"))
en[, te_class := factor(te_class, levels = TE_LEVELS)]
enl <- melt(en[, .(te_class, ecc = pct_ecc, bg = pct_bg)], id.vars = "te_class",
            variable.name = "set", value.name = "pct")
n_ecc_set <- format(sum(en$n_ecc), big.mark = ",")
n_bg_set <- format(sum(en$n_bg), big.mark = ",")
lbl_ecc <- paste0("ecc loci (n=", n_ecc_set, ")")
lbl_bg <- paste0("no-ecc background (n=", n_bg_set, ")")
enl[, set := factor(set, levels = c("ecc", "bg"), labels = c(lbl_ecc, lbl_bg))]
en[, lab := sprintf("OR=%.2f\nFDR=%s", OR, fmt_p(fdr))]
p5 <- ggplot(enl, aes(te_class, pct, fill = set)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  geom_text(data = en, aes(x = te_class, y = pmax(pct_ecc, pct_bg) + 2.5, label = lab),
            inherit.aes = FALSE, size = 1.7, family = FONT, lineheight = 0.85, vjust = 0) +
  scale_fill_manual(values = setNames(c(COL$treat, COL$ctrl), c(lbl_ecc, lbl_bg)), name = NULL) +
  scale_x_discrete(labels = TE_LAB[TE_LEVELS]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Locus TE class", y = "Loci (%)",
       subtitle = sprintf("TE class composition: ecc loci vs no-ecc background (χ²=%.0f, P<1e-300)",
                          unique(en$chi2_overall_all_classes))) +
  theme_d(x_angle = 25, legend_pos = "bottom") +
  theme(plot.subtitle = element_text(size = 5.6))
save3(p5, "te_class_enrichment_vs_bg", "te_breakpoint", w = 150, h = 105)

# ---- 6) 中心 vs 侧翼 配对差异概览（frac center > flank，星号=FDR） ----------
st <- fread(file.path(RES, "epigenome", "te_class_breakpoint_stats.tsv"))
st[, te_class := factor(te_class, levels = TE_LEVELS)]
st[, endpoint := factor(endpoint, levels = c("start", "end"),
                        labels = c("start breakpoint", "end breakpoint"))]
st[, track := factor(track, levels = rev(c(SEL, "DMR_Leaf_CHG", "DMR_Leaf_CpG",
                                           "DMR_Root_CHG", "DMR_Root_CpG")))]
st[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
p6 <- ggplot(st, aes(te_class, track, fill = frac_center_gt_flank)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = star), size = 2.2, family = FONT, vjust = 0.75) +
  facet_wrap(~ endpoint, nrow = 1) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up, midpoint = 0.5,
                       limits = c(0, 1), name = "frac center > flank") +
  scale_x_discrete(labels = TE_LAB[TE_LEVELS]) +
  labs(x = "TE class", y = NULL,
       subtitle = "Paired center(±100 bp) vs flank(0.5–2 kb) Wilcoxon: fraction of loci with center > flank (*FDR<0.05, **<0.01, ***<0.001)") +
  theme_d(x_angle = 30, legend_pos = "right") +
  theme(plot.subtitle = element_text(size = 5.6))
save3(p6, "bp_center_vs_flank_tile", "te_breakpoint", w = 175, h = 120)

cat("== 28_te_class_breakpoint_plots.R done ==\n")
