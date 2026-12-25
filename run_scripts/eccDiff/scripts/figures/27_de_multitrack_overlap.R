# 27_de_multitrack_overlap.R —— 差异 ecc 位点 × 差异多组学（DMR / ATAC OCR）关联
# 输入 : results/differential/deseq2_new/DB_{Leaf,Root}_drought.tsv
#        results/epigenome/ecc_bg_multitrack_signals.tsv.gz (s09 n_* 列)
# 输出 : results/epigenome/de_multitrack_overlap_stats.tsv
#        results/epigenome/de_multitrack_prevalence_by_size.tsv
#        figures/de_overlap/*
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
ecc <- sig[group == "ecc"]
bg  <- sig[group == "bg"]
cat(sprintf("[27] ecc=%d bg=%d\n", nrow(ecc), nrow(bg)))

# ---- 差异多组学特征定义（按组织） -------------------------------------------
make_feat <- function(d, tissue) {
  tag <- ifelse(tissue == "Leaf", "Y", "R")
  L <- substr(tissue, 1, 1)
  dmr_cols <- paste0("n_dmr_HZ_", tag, "_", c("CHH", "CHG", "CpG"))
  stopifnot(all(c(dmr_cols, paste0("n_dmr_HZ_", tag, "_hyperDT4"), paste0("n_dmr_HZ_", tag, "_hypoDT4"),
                  paste0("n_ocr_gain_", L), paste0("n_ocr_loss_", L),
                  paste0("n_atac_repro_gain_", L), paste0("n_atac_repro_loss_", L)) %in% names(d)))
  f <- list(
    DMR_any       = rowSums(as.matrix(d[, ..dmr_cols])) > 0,
    DMR_CHH       = d[[dmr_cols[1]]] > 0,
    DMR_CHG       = d[[dmr_cols[2]]] > 0,
    DMR_CpG       = d[[dmr_cols[3]]] > 0,
    DMR_hyperDT4  = d[[paste0("n_dmr_HZ_", tag, "_hyperDT4")]] > 0,
    DMR_hypoDT4   = d[[paste0("n_dmr_HZ_", tag, "_hypoDT4")]] > 0,
    ATAC_OCR_gain = d[[paste0("n_ocr_gain_", L)]] > 0,
    ATAC_OCR_loss = d[[paste0("n_ocr_loss_", L)]] > 0,
    ATAC_repro_gain = d[[paste0("n_atac_repro_gain_", L)]] > 0,
    ATAC_repro_loss = d[[paste0("n_atac_repro_loss_", L)]] > 0
  )
  f$ATAC_OCR_any <- f$ATAC_OCR_gain | f$ATAC_OCR_loss
  f$ATAC_repro_any <- f$ATAC_repro_gain | f$ATAC_repro_loss
  for (nm in names(f)) d[[nm]] <- as.integer(f[[nm]])
  d
}
FEAT_META <- data.table(
  feature = c("DMR_any", "DMR_CHH", "DMR_CHG", "DMR_CpG", "DMR_hyperDT4", "DMR_hypoDT4",
              "ATAC_OCR_gain", "ATAC_OCR_loss", "ATAC_OCR_any",
              "ATAC_repro_gain", "ATAC_repro_loss", "ATAC_repro_any"),
  family = c(rep("DMR", 6), rep("ATAC", 6)),
  flab = c("DMR any", "DMR CHH", "DMR CHG", "DMR CpG", "DMR hyperDT4", "DMR hypoDT4",
           "ATAC OCR gain", "ATAC OCR loss", "ATAC OCR any",
           "ATAC repro gain", "ATAC repro loss", "ATAC repro any")
)
FEAT_META[, flab := factor(flab, levels = flab)]

# ---- 统计工具函数 -----------------------------------------------------------
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-300, "<1e-300", formatC(p, format = "e", digits = 1)))
star <- function(fdr) ifelse(is.na(fdr), "", ifelse(fdr < 1e-3, "***", ifelse(fdr < 1e-2, "**", ifelse(fdr < 0.05, "*", "ns"))))

two_by_two <- function(xA, xB) {
  a <- sum(xA); b <- length(xA) - a; cc <- sum(xB); d <- length(xB) - cc
  a1 <- a; b1 <- b; c1 <- cc; d1 <- d
  if (a == 0 || b == 0 || cc == 0 || d == 0) { a1 <- a + .5; b1 <- b + .5; c1 <- cc + .5; d1 <- d + .5 }
  OR <- a1 * d1 / (b1 * c1)
  se <- sqrt(1 / a1 + 1 / b1 + 1 / c1 + 1 / d1)
  ft <- fisher.test(matrix(c(a, b, cc, d), nrow = 2))
  list(a_yes = a, a_no = b, b_yes = cc, b_no = d,
       pct_a = 100 * a / length(xA), pct_b = 100 * cc / length(xB),
       OR = OR, OR_low = exp(log(OR) - 1.96 * se), OR_high = exp(log(OR) + 1.96 * se),
       p_fisher = ft$p.value)
}

mh_test <- function(dat, A, B, var) {
  mats <- list()
  for (s in levels(dat$size_bin)) {
    sel <- dat$size_bin == s
    a <- sum(A & sel & dat[[var]] > 0); b <- sum(A & sel & dat[[var]] == 0)
    cc <- sum(B & sel & dat[[var]] > 0); dd <- sum(B & sel & dat[[var]] == 0)
    if ((a + b) == 0 || (cc + dd) == 0) next
    mats[[length(mats) + 1L]] <- matrix(c(a, b, cc, dd), nrow = 2, byrow = TRUE)
  }
  if (!length(mats)) return(c(NA_real_, NA_real_))
  arr <- array(unlist(mats), dim = c(2, 2, length(mats)))
  mt <- tryCatch(mantelhaen.test(arr, exact = FALSE, correct = TRUE), error = function(e) NULL)
  if (is.null(mt)) return(c(NA_real_, NA_real_))
  c(unname(mt$estimate), mt$p.value)
}

# ---- 组织逐个分析 -----------------------------------------------------------
stat_list <- list(); prev_list <- list()
for (tissue in c("Leaf", "Root")) {
  de <- fread(file.path(RES, "differential", "deseq2_new", sprintf("DB_%s_drought.tsv", tissue)))
  de <- de[, .(region_id, padj, log2FoldChange)]
  d <- merge(ecc, de, by = "region_id", all.x = TRUE)
  stopifnot(nrow(d) == nrow(ecc))
  d[, cls := fifelse(!is.na(padj) & padj < 0.05 & log2FoldChange > 0, "up",
             fifelse(!is.na(padj) & padj < 0.05 & log2FoldChange < 0, "down",
             fifelse(!is.na(padj), "ns_tested", "untested")))]
  d <- make_feat(d, tissue)
  d[, size_bin := cut(size, c(0, 100, 500, 1000, 5000, 1e6),
                      labels = c("1-100", "101-500", "501-1000", "1001-5000", ">5000"))]
  b <- bg
  b <- make_feat(b, tissue)
  b[, size_bin := cut(size, c(0, 100, 500, 1000, 5000, 1e6),
                      labels = c("1-100", "101-500", "501-1000", "1001-5000", ">5000"))]
  # 背景对比时限制在 size <= 5 kb（与背景窗口同大小范围）
  b[, is5k := size <= 5000L]
  cat(sprintf("[27] %s classes: %s\n", tissue, paste(names(table(d$cls)), table(d$cls), collapse = " | ")))

  comps <- list(
    list(name = "up_vs_ns_tested",   A = d$cls == "up", B = d$cls == "ns_tested"),
    list(name = "down_vs_ns_tested", A = d$cls == "down", B = d$cls == "ns_tested"),
    list(name = "de_vs_ns_tested",   A = d$cls %in% c("up", "down"), B = d$cls == "ns_tested"),
    list(name = "up_vs_down",        A = d$cls == "up", B = d$cls == "down"),
    list(name = "up_vs_ns_all",      A = d$cls == "up", B = d$cls != "up" & d$cls != "down"),
    list(name = "down_vs_ns_all",    A = d$cls == "down", B = d$cls != "up" & d$cls != "down"),
    list(name = "de_vs_ns_all",      A = d$cls %in% c("up", "down"), B = !(d$cls %in% c("up", "down"))),
    list(name = "up_le5k_vs_bg",     A = d$cls == "up" & d$size <= 5000L, B = NULL),
    list(name = "down_le5k_vs_bg",   A = d$cls == "down" & d$size <= 5000L, B = NULL),
    list(name = "de_le5k_vs_bg",     A = d$cls %in% c("up", "down") & d$size <= 5000L, B = NULL)
  )
  for (cp in comps) {
    is_bg <- is.null(cp$B)
    if (!is_bg) {
      A <- cp$A; B <- cp$B
      dat <- d
    } else {
      # 拼接 ecc + bg，A 为 ecc 子集，B 为 bg
      dat <- rbindlist(list(d, b), fill = TRUE)
      dat[is.na(cls), cls := "bg"]
      A <- c(cp$A, rep(FALSE, nrow(b)))
      B <- c(rep(FALSE, nrow(d)), rep(TRUE, nrow(b)))
    }
    # MH 分层：仅使用两组都有观测的 strata；对 bg 对比仅 4 个 <=5kb strata
    for (i in seq_len(nrow(FEAT_META))) {
      v <- FEAT_META$feature[i]
      xA <- dat[[v]][A]; xB <- dat[[v]][B]
      st <- two_by_two(xA, xB)
      mh <- mh_test(dat, A, B, v)
      stat_list[[length(stat_list) + 1L]] <- data.table(
        tissue = tissue, family = as.character(FEAT_META$family[i]), feature = v,
        comparison = cp$name,
        n_a = length(xA), n_b = length(xB),
        a_yes = st$a_yes, a_no = st$a_no, b_yes = st$b_yes, b_no = st$b_no,
        pct_a = st$pct_a, pct_b = st$pct_b,
        OR = st$OR, OR_low = st$OR_low, OR_high = st$OR_high,
        p_fisher = st$p_fisher,
        MH_OR = mh[1], MH_p = mh[2])
    }
  }
  # 尺寸分层阳性率（说明 size 混杂）
  for (cl in c("up", "down", "ns_tested", "bg")) {
    dd <- if (cl == "bg") b[is5k == TRUE] else d[cls == cl]
    for (i in seq_len(nrow(FEAT_META))) {
      v <- FEAT_META$feature[i]
      tmp <- dd[, .(n = .N, pct = 100 * mean(get(v) > 0)), by = size_bin]
      tmp[, `:=`(tissue = tissue, cls = cl, feature = v,
                 family = as.character(FEAT_META$family[i]))]
      prev_list[[length(prev_list) + 1L]] <- tmp
    }
  }
}
res <- rbindlist(stat_list)
res[, FDR := p.adjust(p_fisher, "BH"), by = .(tissue, comparison)]
res[, MH_FDR := p.adjust(MH_p, "BH"), by = .(tissue, comparison)]
res[, flab := FEAT_META$flab[match(feature, FEAT_META$feature)]]
OUT <- file.path(RES, "epigenome", "de_multitrack_overlap_stats.tsv")
fwrite(res, OUT, sep = "\t")
cat("[27] stats rows:", nrow(res), "->", OUT, "\n")

prev <- unique(rbindlist(prev_list, fill = TRUE))
fwrite(prev, file.path(RES, "epigenome", "de_multitrack_prevalence_by_size.tsv"), sep = "\t")

cat("\n[27] core: up/down vs ns_tested ===\n")
print(res[comparison %in% c("up_vs_ns_tested", "down_vs_ns_tested"),
          .(tissue, comparison, feature, pct_a, pct_b, OR, OR_low, OR_high, p_fisher, FDR, MH_OR, MH_p, MH_FDR)])
cat("\n[27] core: le5k vs bg ===\n")
print(res[grepl("_le5k_vs_bg", comparison),
          .(tissue, comparison, feature, pct_a, pct_b, OR, OR_low, OR_high, p_fisher, FDR, MH_OR, MH_p, MH_FDR)])

# ---- 出图 -------------------------------------------------------------------
# (1) 分组柱状图：DE up / DE down / ns (tested) / no-ecc bg 的阳性比例
pl <- list()
for (tissue in c("Leaf", "Root")) {
  tt <- tissue
  gu <- res[tissue == tt & comparison == "up_vs_ns_tested"][match(FEAT_META$feature, feature)]
  gd <- res[tissue == tt & comparison == "down_vs_ns_tested"][match(FEAT_META$feature, feature)]
  gg <- res[tissue == tt & comparison == "up_le5k_vs_bg"][match(FEAT_META$feature, feature)]
  dd <- data.frame(
    tissue = tissue,
    feature = rep(FEAT_META$feature, 4),
    flab = rep(as.character(FEAT_META$flab), 4),
    group = rep(c("DE up", "DE down", "ns (tested)", "no-ecc bg"), each = nrow(FEAT_META)),
    pct = c(gu$pct_a, gd$pct_a, gu$pct_b, gg$pct_b),
    stringsAsFactors = FALSE)
  pl[[tissue]] <- dd
}
pctd <- rbindlist(pl)
# 显著性星号（up/down vs ns_tested；仅列在相应组上方）
st_up <- res[comparison == "up_vs_ns_tested", .(tissue, feature, star_u = star(FDR))]
st_dn <- res[comparison == "down_vs_ns_tested", .(tissue, feature, star_d = star(FDR))]
pctd <- merge(pctd, st_up, by = c("tissue", "feature"), all.x = TRUE)
pctd <- merge(pctd, st_dn, by = c("tissue", "feature"), all.x = TRUE)
pctd[, star_lab := fifelse(group == "DE up", star_u, fifelse(group == "DE down", star_d, ""))]
pctd[star_lab == "ns", star_lab := ""]
pctd[, flab := factor(flab, levels = levels(FEAT_META$flab))]
pctd[, group := factor(group, levels = c("DE up", "DE down", "ns (tested)", "no-ecc bg"))]
p_pct <- ggplot(pctd, aes(flab, pct, fill = group)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(aes(label = star_lab), position = position_dodge(width = 0.78), vjust = -0.2,
            size = 2.0, family = FONT) +
  facet_wrap(~ tissue, nrow = 1) +
  scale_fill_manual(values = c(`DE up` = COL$up, `DE down` = COL$down,
                               `ns (tested)` = COL$ns, `no-ecc bg` = COL$ctrl), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "% loci overlapping differential feature",
       subtitle = "Differential DMR (HZ, q<0.05 & |diff|>=0.1) / ATAC OCR gain·loss (DT4 vs CT); stars: Fisher FDR vs ns (tested)") +
  theme_d(x_angle = 35) +
  theme(axis.text.x = element_text(size = 5.8), plot.subtitle = element_text(size = 5.8),
        legend.position = "bottom")
save3(p_pct, "de_multitrack_pct_bar", "de_overlap", w = 185, h = 92)

# (2) OR 森林图（up vs ns / down vs ns；raw OR 95% CI + size-adjusted MH OR）
fd <- res[comparison %in% c("up_vs_ns_tested", "down_vs_ns_tested")]
fd[, dir := factor(fifelse(comparison == "up_vs_ns_tested", "up vs ns", "down vs ns"),
                   levels = c("up vs ns", "down vs ns"))]
fd[, flab := factor(as.character(flab), levels = rev(levels(FEAT_META$flab)))]
fd[, star_lab := ifelse(FDR < 0.05, star(FDR), "")]
fd[, xstar := OR_high * 1.15]
p_forest <- ggplot(fd, aes(OR, flab, colour = dir)) +
  geom_vline(xintercept = 1, linewidth = 0.25, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = OR_low, xmax = OR_high), width = 0.28, linewidth = 0.35, orientation = "y") +
  geom_point(size = 1.35) +
  geom_point(aes(x = MH_OR), shape = 21, fill = "white", size = 1.1, colour = "grey20", na.rm = TRUE) +
  geom_text(aes(x = xstar, label = star_lab), hjust = 0, size = 2.0, family = FONT, show.legend = FALSE) +
  facet_grid(tissue ~ dir) +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4), labels = c("0.1", "0.3", "0.5", "1", "2", "4")) +
  scale_colour_manual(values = c(`up vs ns` = COL$up, `down vs ns` = COL$down), name = NULL) +
  labs(x = "Odds ratio (log scale) vs ns (tested ecc)", y = NULL,
       subtitle = "Filled circle: raw OR (95% CI, Woolf); open circle: size-stratified MH OR; stars: Fisher FDR") +
  theme_d() +
  theme(plot.subtitle = element_text(size = 5.8), strip.text.y = element_text(angle = 0),
        legend.position = "bottom")
save3(p_forest, "de_multitrack_forest", "de_overlap", w = 160, h = 130)

# (3) 补充：size 分层阳性率（up/down vs ns_tested）显示 size 混杂
ps <- prev[cls %in% c("up", "down", "ns_tested") & size_bin != "all"]
ps <- ps[feature %in% c("DMR_any", "ATAC_OCR_gain", "ATAC_OCR_loss")]
ps[, size_bin := factor(size_bin, levels = c("1-100", "101-500", "501-1000", "1001-5000", ">5000"))]
ps[, flab := FEAT_META$flab[match(feature, FEAT_META$feature)]]
ps[, cls := factor(cls, levels = c("ns_tested", "up", "down"), labels = c("ns (tested)", "DE up", "DE down"))]
p_size <- ggplot(ps, aes(size_bin, pct, group = cls, colour = cls)) +
  geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
  facet_grid(flab ~ tissue, scales = "free_y") +
  scale_colour_manual(values = c(`ns (tested)` = COL$ns, `DE up` = COL$up, `DE down` = COL$down), name = NULL) +
  labs(x = "ecc locus size (bp)", y = "% loci positive",
       subtitle = "Size-stratified prevalence of differential DMR/ATAC overlap") +
  theme_d(x_angle = 30) + theme(legend.position = "bottom", plot.subtitle = element_text(size = 6))
save3(p_size, "de_multitrack_by_size", "de_overlap", w = 150, h = 105)

cat("\n[27] DONE\n")
