# 26_region_vs_background.R —— 有 ecc 区域 vs 无 ecc 背景区域的多样组学信号比较
# 输入 : results/layers/background_random_regions.tsv (25_build_background.R)
#        results/epigenome/ecc_bg_multitrack_signals.tsv.gz (lab65 s09_background_multitrack.py)
#        results/layers/cnv_bins.tsv.gz
# 输出 : results/layers/region_vs_background_stats.tsv
#        figures/background/* (png/svg/pdf)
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

SIG_F <- file.path(RES, "epigenome", "ecc_bg_multitrack_signals.tsv.gz")
sig <- fread(cmd = paste("gzip -dc", shQuote(SIG_F)))
cat(sprintf("[26] signals rows=%d\n", nrow(sig)))

# ---- 1. CNV（50 kb bin 重叠加权均值） ---------------------------------------
cnv <- fread(cmd = paste("gzip -dc", shQuote(file.path(RES, "layers", "cnv_bins.tsv.gz"))))
cnv[, chrom := sub("^chr", "", as.character(chrom))]
cnv <- cnv[, .(chrom = as.character(chrom), start = as.integer(start),
               end = as.integer(end), log2r = as.numeric(log2r))]
regs <- sig[, .(region_id, chrom = as.character(chrom), start = as.integer(start), end = as.integer(end))]
setkey(regs, chrom, start, end); setkey(cnv, chrom, start, end)
ov <- foverlaps(cnv, regs, by.x = c("chrom", "start", "end"), nomatch = 0L)
ov[, w := pmax(0, pmin(end, i.end) - pmax(start, i.start))]
cnv_agg <- ov[, .(cnv_log2r = sum(log2r * w) / sum(w),
                  cnv_abslog2r = sum(abs(log2r) * w) / sum(w)), by = region_id]
sig <- merge(sig, cnv_agg, by = "region_id", all.x = TRUE)
sig[is.na(cnv_log2r), `:=`(cnv_log2r = 0, cnv_abslog2r = 0)]
cat(sprintf("[26] CNV merged: missing=%d\n", sum(is.na(sig$cnv_log2r))))

# ---- 2. 特征清单 ------------------------------------------------------------
FEAT <- data.table(
  var = c("ATAC_Leaf_CT", "ATAC_Leaf_DT4", "ATAC_Root_CT", "ATAC_Root_DT4",
          "ATAC_Leaf_CT_cov", "ATAC_Leaf_DT4_cov", "ATAC_Root_CT_cov", "ATAC_Root_DT4_cov",
          "cov_sirna", "n_sirna", "cov_TE",
          "cov_DMR_HZ_Y_CHH", "cov_DMR_HZ_Y_CHG", "cov_DMR_HZ_Y_CpG",
          "cov_DMR_HZ_R_CHH", "cov_DMR_HZ_R_CHG", "cov_DMR_HZ_R_CpG",
          "cov_RdDM",
          "cov_OCR_ct_L", "cov_OCR_dt4_L", "cov_OCR_ct_R", "cov_OCR_dt4_R", "cov_OCR_any",
          "cnv_log2r", "cnv_abslog2r"),
  family = c(rep("ATAC", 8), "siRNA", "siRNA", "TE", rep("DMR", 6), "RdDM",
             rep("OCR", 5), "CNV", "CNV"),
  label = c("ATAC Leaf CT", "ATAC Leaf DT4", "ATAC Root CT", "ATAC Root DT4",
            "ATAC Leaf CT cov", "ATAC Leaf DT4 cov", "ATAC Root CT cov", "ATAC Root DT4 cov",
            "24nt siRNA cov", "24nt siRNA clusters", "TE cov",
            "DMR leaf CHH", "DMR leaf CHG", "DMR leaf CpG",
            "DMR root CHH", "DMR root CHG", "DMR root CpG",
            "RdDM (siRNA\u2229CHH)",
            "OCR ct leaf", "OCR dt4 leaf", "OCR ct root", "OCR dt4 root", "OCR any",
            "CNV log2R", "CNV |log2R|")
)
FEAT[, fun := factor(family, levels = c("ATAC", "OCR", "siRNA", "TE", "DMR", "RdDM", "CNV"))]
for (v in FEAT$var) stopifnot(v %in% names(sig))

# ---- 3. 统计比较函数 --------------------------------------------------------
add_compare <- function(dat, comparison, stratum) {
  rbindlist(lapply(seq_len(nrow(FEAT)), function(i) {
    v <- FEAT$var[i]
    x <- as.numeric(dat[group == "ecc", get(v)]); x <- x[!is.na(x)]
    y <- as.numeric(dat[group == "bg", get(v)]);  y <- y[!is.na(y)]
    n1 <- length(x); n2 <- length(y)
    if (n1 < 5 || n2 < 5) return(NULL)
    wx <- suppressWarnings(wilcox.test(x, y, exact = FALSE, correct = TRUE))
    W <- unname(wx$statistic); auc <- W / (as.numeric(n1) * as.numeric(n2))
    mx <- mean(x); my <- mean(y)
    l2r <- if (mx + my > 0) log2((mx + 1e-6) / (my + 1e-6)) else NA_real_
    px <- sum(x > 0); py <- sum(y > 0)
    ft <- fisher.test(matrix(c(px, n1 - px, py, n2 - py), nrow = 2))
    data.table(
      comparison = comparison, stratum = stratum,
      feature = v, family = as.character(FEAT$family[i]), label = FEAT$label[i],
      n_ecc = n1, n_bg = n2,
      med_ecc = median(x), q25_ecc = as.numeric(quantile(x, 0.25)), q75_ecc = as.numeric(quantile(x, 0.75)),
      med_bg = median(y), q25_bg = as.numeric(quantile(y, 0.25)), q75_bg = as.numeric(quantile(y, 0.75)),
      mean_ecc = mx, mean_bg = my, log2_mean_ratio = l2r,
      AUC = auc, p_wilcox = wx$p.value,
      pct_pos_ecc = 100 * px / n1, pct_pos_bg = 100 * py / n2,
      OR_presence = unname(ft$estimate), p_fisher = ft$p.value)
  }))
}

sig[, matched := (group == "bg") | (group == "ecc" & size <= 5000L)]
blocks <- list(
  list(name = "matched_le5kb", stratum = "all", data = sig[matched == TRUE]),
  list(name = "all_ecc", stratum = "all", data = sig),
  list(name = "matched_le5kb_by_annot", stratum = "Exon", data = sig[matched == TRUE & annot_class == "Exon"]),
  list(name = "matched_le5kb_by_annot", stratum = "Intron", data = sig[matched == TRUE & annot_class == "Intron"]),
  list(name = "matched_le5kb_by_annot", stratum = "Intergenic", data = sig[matched == TRUE & annot_class == "Intergenic"]),
  list(name = "matched_le5kb_by_annot", stratum = "Other", data = sig[matched == TRUE & annot_class == "Other"])
)
res <- rbindlist(lapply(blocks, function(b) add_compare(b$data, b$name, b$stratum)))
res[, FDR := p.adjust(p_wilcox, "BH"), by = .(comparison, stratum)]
res[, FDR_fisher := p.adjust(p_fisher, "BH"), by = .(comparison, stratum)]
OUT_STAT <- file.path(RES, "layers", "region_vs_background_stats.tsv")
fwrite(res, OUT_STAT, sep = "\t")
cat("[26] stats rows:", nrow(res), "->", OUT_STAT, "\n")

# ---- 4. 绘图数据 ------------------------------------------------------------
prim <- res[comparison == "matched_le5kb"]
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-300, "<1e-300", formatC(p, format = "e", digits = 1)))
star <- function(fdr) ifelse(is.na(fdr), "", ifelse(fdr < 1e-3, "***", ifelse(fdr < 1e-2, "**", ifelse(fdr < 0.05, "*", "ns"))))

# (A) 连续特征箱线图（匹配子集）
BOX_VARS <- c("ATAC_Leaf_CT", "ATAC_Leaf_DT4", "ATAC_Root_CT", "ATAC_Root_DT4",
              "cov_sirna", "cov_TE", "cov_OCR_any", "cnv_log2r", "cnv_abslog2r")
BOX <- FEAT[var %in% BOX_VARS]
BOX[, lab := c(
  ATAC_Leaf_CT = "ATAC Leaf CT\n(log10 CPM+0.01)", ATAC_Leaf_DT4 = "ATAC Leaf DT4\n(log10 CPM+0.01)",
  ATAC_Root_CT = "ATAC Root CT\n(log10 CPM+0.01)", ATAC_Root_DT4 = "ATAC Root DT4\n(log10 CPM+0.01)",
  cov_sirna = "24nt siRNA\ncoverage", cov_TE = "TE\ncoverage",
  cov_OCR_any = "OCR union\ncoverage", cnv_log2r = "CNV\nlog2 ratio", cnv_abslog2r = "CNV\n|log2 ratio|")[var]]
BOX[, is_log := grepl("^ATAC", var)]
boxd <- sig[matched == TRUE, c("group", "region_id", BOX_VARS), with = FALSE]
boxd <- melt(boxd, id.vars = c("group", "region_id"), variable.name = "var", value.name = "val", variable.factor = FALSE)
boxd <- merge(boxd, BOX[, .(var, lab, is_log)], by = "var")
boxd[, val_plot := ifelse(is_log, log10(pmax(val, 0) + 0.01), val)]
boxd[, lab := factor(lab, levels = BOX$lab)]
boxd[, grp := factor(group, levels = c("ecc", "bg"), labels = c("ecc", "no ecc"))]
ann_box <- merge(BOX[, .(var, lab)], prim[feature %in% BOX_VARS, .(feature, p_wilcox, FDR, AUC)], by.x = "var", by.y = "feature")
ann_box[, lab := factor(lab, levels = BOX$lab)]
ann_box[, txt := sprintf("%s\nAUC=%.2f", star(FDR), AUC)]
p_box <- ggplot(boxd, aes(grp, val_plot, fill = grp)) +
  geom_violin(colour = NA, alpha = 0.35, scale = "width", width = 0.85, trim = TRUE) +
  geom_boxplot(width = 0.28, outlier.size = 0.12, outlier.alpha = 0.12, linewidth = 0.25,
               colour = "black", fill = "white") +
  facet_wrap(~ lab, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(ecc = COL$treat, `no ecc` = COL$ctrl), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.22))) +
  geom_text(data = ann_box, aes(x = 1.5, y = Inf, label = txt), inherit.aes = FALSE,
            vjust = 1.15, size = 1.75, family = FONT, lineheight = 0.9) +
  labs(x = NULL, y = "Signal",
       subtitle = "ecc loci (size <= 5 kb, n = 112,162) vs matched no-ecc background (n = 20,000); Wilcoxon rank-sum") +
  theme_d() +
  theme(strip.text = element_text(size = 6.2), plot.subtitle = element_text(size = 6),
        axis.text.x = element_text(size = 6.2), legend.position = "bottom")

# (B) 稀疏特征：阳性比例柱状图（DMR / RdDM）
SP_VARS <- c("cov_DMR_HZ_Y_CHH", "cov_DMR_HZ_Y_CHG", "cov_DMR_HZ_Y_CpG",
             "cov_DMR_HZ_R_CHH", "cov_DMR_HZ_R_CHG", "cov_DMR_HZ_R_CpG", "cov_RdDM")
SP_LAB <- c(cov_DMR_HZ_Y_CHH = "DMR leaf CHH", cov_DMR_HZ_Y_CHG = "DMR leaf CHG", cov_DMR_HZ_Y_CpG = "DMR leaf CpG",
            cov_DMR_HZ_R_CHH = "DMR root CHH", cov_DMR_HZ_R_CHG = "DMR root CHG", cov_DMR_HZ_R_CpG = "DMR root CpG",
            cov_RdDM = "RdDM (siRNA\u2229CHH)")
spd <- sig[matched == TRUE, c("group", SP_VARS), with = FALSE]
spd <- melt(spd, id.vars = "group", variable.name = "var", value.name = "val", variable.factor = FALSE)
sp_agg <- spd[, .(pct = 100 * mean(val > 0)), by = .(var, group)]
sp_agg[, grp := factor(group, levels = c("ecc", "bg"), labels = c("ecc", "no ecc"))]
sp_agg[, lab := factor(SP_LAB[var], levels = SP_LAB)]
ann_sp <- prim[feature %in% SP_VARS, .(feature, OR_presence, FDR_fisher, FDR, pct_pos_ecc, pct_pos_bg)]
ann_sp[, lab := factor(SP_LAB[feature], levels = SP_LAB)]
ann_sp[, txt := sprintf("OR=%.2f\n%s", OR_presence, star(FDR_fisher))]
p_sparse <- ggplot(sp_agg, aes(lab, pct, fill = grp)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.66) +
  geom_text(aes(label = ifelse(pct > 0, sprintf("%.1f", pct), "")),
            position = position_dodge(width = 0.75), vjust = -0.25, size = 1.6, family = FONT) +
  geom_text(data = ann_sp, aes(x = lab, y = Inf, label = txt), inherit.aes = FALSE,
            vjust = 1.15, size = 1.6, family = FONT, lineheight = 0.9) +
  scale_fill_manual(values = c(ecc = COL$treat, `no ecc` = COL$ctrl), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = NULL, y = "% regions with any overlap", subtitle = "Zero-inflated features (Fisher exact, presence; FDR)") +
  theme_d(x_angle = 30) +
  theme(axis.text.x = element_text(size = 6.2), plot.subtitle = element_text(size = 6),
        legend.position = "bottom")

# (C) 效应量总览：AUC 点图（全部 25 个特征）
aucd <- copy(prim)
aucd[, label := factor(label, levels = FEAT$label)]
aucd[, fam := factor(as.character(FEAT$fun[match(feature, FEAT$var)]),
                     levels = c("ATAC", "OCR", "siRNA", "TE", "DMR", "RdDM", "CNV"))]
p_auc <- ggplot(aucd, aes(AUC, label, colour = fam)) +
  geom_vline(xintercept = 0.5, linewidth = 0.25, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.7) +
  facet_grid(fam ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(breaks = seq(0.2, 0.9, 0.1)) +
  scale_colour_manual(values = c(ATAC = "#E64B35", OCR = "#F39B7F", siRNA = "#4DBBD5",
                                 TE = "#00A087", DMR = "#3C5488", RdDM = "#8491B4", CNV = "#B09C85"),
                      guide = "none") +
  labs(x = "AUC (ecc > no ecc)", y = NULL,
       subtitle = "Wilcoxon effect size (AUC = P(ecc > bg) + 0.5 P(tie))") +
  theme_d() +
  theme(axis.text.y = element_text(size = 5.6), strip.text.y = element_text(size = 6, angle = 0),
        plot.subtitle = element_text(size = 6))

# ---- 5. 保存图件 ------------------------------------------------------------
save3(p_box, "bg_signal_boxplots", "background", w = 180, h = 155)
save3(p_sparse, "bg_sparse_presence", "background", w = 155, h = 100)
save3(p_auc, "bg_effect_auc", "background", w = 128, h = 135)

# 组合总览
ov <- wrap_plots(p_box, p_sparse, p_auc, ncol = 1, heights = c(1.5, 1, 1.2)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = FONT, face = "bold", size = 9))
save3(ov, "bg_multitrack_overview", "background", w = 185, h = 300)

# ---- 6. annot_class 分层 AUC 热图 -------------------------------------------
strat <- res[comparison == "matched_le5kb_by_annot"]
strat[, label := factor(label, levels = FEAT$label)]
strat[, stratum := factor(stratum, levels = c("Exon", "Intron", "Intergenic", "Other"))]
p_strat <- ggplot(strat, aes(stratum, label, fill = AUC)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", AUC)), size = 1.45, family = FONT) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up, midpoint = 0.5,
                       limits = c(0.35, 0.65), oob = scales::squish, name = "AUC") +
  labs(x = "Genomic annotation class (uniform midpoint rule)", y = NULL,
       subtitle = "ecc (<=5 kb) vs no-ecc background, stratified by annot_class") +
  theme_d() +
  theme(axis.text.y = element_text(size = 5.4), plot.subtitle = element_text(size = 6))
save3(p_strat, "bg_annot_class_auc", "background", w = 96, h = 135)

# ---- 7. 控制台核心结果 ------------------------------------------------------
cat("\n[26] === matched_le5kb core ===\n")
print(prim[order(family, p_wilcox), .(feature, med_ecc, med_bg, AUC, p_wilcox, FDR, pct_pos_ecc, pct_pos_bg, OR_presence, FDR_fisher)])
cat("\n[26] DONE\n")
