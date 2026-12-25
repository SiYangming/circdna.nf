#!/usr/bin/env Rscript
# 14_combined_bar_charts.R -- 把 Arabidopsis 和 Oryza 的柱状图合并成一张图（每图一个文件）
# 用法：
#   Rscript scripts/14_combined_bar_charts.R <root> <outdir>
# root 默认 /home/siyangming/PlanteccDNADB/eccEvolution

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(forcats)
  library(stringr)
  library(scales)
})

# ---- 路径：输入数据留在 02 萃取/eccEvolution，图件输出到 03 整合草稿/eccEvolution ----
.evo_roots <- function(start) {
  find_dir <- function(pred) {
    d <- normalizePath(start, mustWork = FALSE)
    for (i in seq_len(10)) {
      if (pred(d)) return(d)
      if (dirname(d) == d) break
      d <- dirname(d)
    }
    NA_character_
  }
  proj <- find_dir(function(d) dir.exists(file.path(d, "03 整合草稿")) && file.exists(file.path(d, "00_theme.R")))
  if (is.na(proj)) proj <- find_dir(function(d) file.exists(file.path(d, "00_theme.R")))
  if (is.na(proj)) proj <- normalizePath(start, mustWork = FALSE)
  in_default <- file.path(proj, "02 萃取", "eccEvolution")
  if (!dir.exists(in_default) && dir.exists("/home/siyangming/PlanteccDNADB/eccEvolution"))
    in_default <- "/home/siyangming/PlanteccDNADB/eccEvolution"
  in_root <- Sys.getenv("ECCEVO_ROOT", unset = in_default)
  out_default <- file.path(proj, "03 整合草稿", "eccEvolution")
  if (!dir.exists(out_default)) out_default <- in_root
  out_root <- Sys.getenv("ECCEVO_OUT_ROOT", unset = out_default)
  list(proj = proj, in_root = in_root, out_root = out_root)
}
EROOTS <- .evo_roots(local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}))
PROJ_ROOT <- EROOTS$proj
IN_ROOT   <- EROOTS$in_root
OUT_ROOT  <- EROOTS$out_root
IN_CONS   <- file.path(IN_ROOT, "out", "conservation")
OUT_CONS  <- file.path(OUT_ROOT, "figures", "conservation")

args <- commandArgs(trailingOnly = TRUE)
root   <- if (length(args) >= 1) args[1] else IN_CONS
outdir <- if (length(args) >= 2) args[2] else file.path(OUT_CONS, "combined_bars")
score_type <- if (length(args) >= 3) args[3] else "phylop"
if (score_type == "phastcons") {
  suffix <- "_phastcons"
  metric_frac <- "frac_ge_0.8"; metric_mean <- "mean_phastcons"
  frac_lab <- "Delta median frac_ge_0.8 (eccDNA - background)"
  mean_lab <- "Delta median mean phastCons (eccDNA - background)"
  mean_short <- "Mean phastCons"
  sp_use <- c("Ath", "Oryza")
} else if (score_type == "gerp") {
  suffix <- "_gerp"
  metric_frac <- "frac_gt_0"; metric_mean <- "mean_gerp"
  frac_lab <- "Delta median frac (eccDNA - background)"
  mean_lab <- "Delta median mean GERP (eccDNA - background)"
  mean_short <- "Mean GERP"
  sp_use <- c("Oryza")
} else {
  suffix <- ""
  metric_frac <- "frac_gt_0"; metric_mean <- "mean_phylop"
  frac_lab <- "Delta median frac (eccDNA - background)"
  mean_lab <- "Delta median mean PhyloP (eccDNA - background)"
  mean_short <- "Mean PhyloP"
  sp_use <- c("Ath", "Oryza")
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"
COL <- c("A. thaliana" = "#5e81ac", "O. sativa" = "#b2182b")
SP_LAB <- c(Ath = "A. thaliana", Oryza = "O. sativa")

theme_comb <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
      axis.line = element_line(colour = "black", linewidth = 0.35),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      legend.text = element_text(size = 8, face = "bold", family = FONT, colour = "black"),
      legend.title = element_blank(),
      legend.key = element_blank(),
      legend.background = element_blank(),
      axis.title = element_text(size = 9.5, face = "bold", family = FONT, colour = "black"),
      axis.text = element_text(size = 8, face = "bold", family = FONT, colour = "black"),
      plot.title = element_text(size = 10, face = "bold", family = FONT, colour = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 7.5, family = FONT, colour = "grey25", hjust = 0.5),
      plot.margin = margin(6, 6, 8, 6, unit = "pt")
    )
}

save_one <- function(p, name, w = 150, h = 90) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

stars <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 1e-3, "***",
                ifelse(p < 1e-2, "**",
                       ifelse(p < 5e-2, "*", "ns"))))
}
fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 2.2e-16, "<2.2e-16", format.pval(p, digits = 3, eps = 2.2e-16)))
}
star_note <- "* p<0.05, ** p<0.01, *** p<0.001, ns = not significant"

rd <- function(species, pat) {
  read_tsv(file.path(root, species, pat), show_col_types = FALSE)
}

anno <- bind_rows(lapply(sp_use, function(sp) {
  rd(paste0("annotation_matched_", sp, suffix), "anno_matched_stats.tsv") %>%
    mutate(species = SP_LAB[[sp]])
}))
len <- bind_rows(lapply(sp_use, function(sp) {
  rd(paste0("full_", sp, suffix), "length_bin_stats.tsv") %>%
    mutate(species = SP_LAB[[sp]])
}))

# 共同注释类别，固定顺序
common_anno <- c("promoter", "TTS", "exon", "Intergenic")
anno <- anno %>% filter(scope == "anno", anno_class %in% common_anno)

# ---- 1. observed median mean PhyloP by annotation ---------------------------
d1 <- anno %>% filter(metric == metric_mean, !is.na(p), n_bg >= 10, n_obs >= 100) %>%
  mutate(anno_class = factor(anno_class, levels = common_anno),
         stars = stars(p))
p1 <- ggplot(d1, aes(anno_class, med_obs, fill = species)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  geom_text(aes(label = stars), position = position_dodge(width = 0.8),
            vjust = -0.35, size = 2.4, family = FONT, colour = "grey20") +
  scale_fill_manual(values = COL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = paste0("Median ", mean_short, " (eccDNA)"),
       title = paste0("Annotation composition of conservation (", mean_short, ")")) +
  theme_comb() +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))
save_one(p1, "Combined_BarSig_annotation", 150, 90)

# ---- 2/3. length-bin delta bars -------------------------------------------
len <- len %>% mutate(length_bin = factor(length_bin, levels = unique(len$length_bin)))

plot_len <- function(y, pcol, cliffcol, ylab, name, color) {
  d <- len %>% mutate(y = .data[[y]], stars = stars(.data[[pcol]]),
                      lab = paste0(stars, "\nδ ", sprintf("%+.2f", .data[[cliffcol]])))
  rng <- diff(range(d$y, na.rm = TRUE)); off <- 0.03 * rng
  p <- ggplot(d, aes(length_bin, y, fill = species)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_hline(yintercept = 0, linewidth = 0.35) +
    geom_text(data = d %>% filter(y >= 0), aes(label = stars),
              position = position_dodge(width = 0.8), vjust = 0, size = 1.8,
              family = FONT, colour = "grey20") +
    geom_text(data = d %>% filter(y < 0), aes(label = stars),
              position = position_dodge(width = 0.8), vjust = 1, size = 1.8,
              family = FONT, colour = "grey20") +
    scale_fill_manual(values = COL) +
    scale_y_continuous(expand = expansion(mult = c(0.14, 0.10))) +
    labs(x = NULL, y = ylab, title = "Length-stratified conservation difference",
         subtitle = star_note) +
    theme_comb() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_one(p, name, 160, 92)
}
plot_len("delta_frac", "p_frac", "cliff_frac",
         frac_lab, "Combined_BarSig_length_delta_frac", "#b2182b")
plot_len("delta_mean", "p_mean", "cliff_mean",
         mean_lab, "Combined_BarSig_length_delta_mean", "#5e81ac")

# ---- 4/5. annotation delta bars with p/delta/stars -------------------------
plot_anno_delta <- function(metric_name, ylab, name) {
  d <- anno %>% filter(metric == .env$metric_name, !is.na(p), n_bg >= 10, n_obs >= 100) %>%
    mutate(anno_class = factor(anno_class, levels = common_anno),
           stars = stars(p),
           lab = paste0(stars, "\n p ", fmt_p(p), "\nδ ", sprintf("%+.2f", cliff)))
  rng <- diff(range(d$delta_med, na.rm = TRUE)); off <- 0.03 * rng
  p <- ggplot(d, aes(anno_class, delta_med, fill = species)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_hline(yintercept = 0, linewidth = 0.35) +
    geom_text(data = d %>% filter(delta_med >= 0), aes(label = lab),
              position = position_dodge(width = 0.8), vjust = 0, size = 2.0,
              lineheight = 0.9, family = FONT, colour = "grey20") +
    geom_text(data = d %>% filter(delta_med < 0), aes(label = lab),
              position = position_dodge(width = 0.8), vjust = 1, size = 2.0,
              lineheight = 0.9, family = FONT, colour = "grey20") +
    scale_fill_manual(values = COL) +
    scale_y_continuous(expand = expansion(mult = c(0.25, 0.35))) +
    labs(x = NULL, y = ylab, title = "Annotation-matched delta vs background") +
    theme_comb()
  save_one(p, name, 155, 95)
}
plot_anno_delta(metric_frac, frac_lab,
                "Combined_AnnoMatched_frac_delta_by_anno")
plot_anno_delta(metric_mean, mean_lab,
                "Combined_AnnoMatched_mean_delta_by_anno")

cat("[done] ->", outdir, "\n")
