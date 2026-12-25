#!/usr/bin/env Rscript
# 13b_bar_significance.R -- 给所有柱状图加显著性（p / Cliff's delta / stars）
# 输出新文件名（*_sig），不覆盖旧图。
# 用法：
#   Rscript scripts/13b_bar_significance.R <full_dir> <prefix> <anno_stats> <length_stats> <outdir> <label> <tag>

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
dir          <- if (length(args) >= 1) args[1] else file.path(IN_CONS, "full_Ath")
prefix       <- if (length(args) >= 2) args[2] else "Ath_allchr_phyloP"
anno_stats_f <- if (length(args) >= 3) args[3] else file.path(IN_CONS, "annotation_matched_Ath", "anno_matched_stats.tsv")
length_stats_f <- if (length(args) >= 4) args[4] else file.path(dir, "length_bin_stats.tsv")
outdir       <- if (length(args) >= 5) args[5] else file.path(OUT_CONS, "full_Ath")
label        <- if (length(args) >= 6) args[6] else "Arabidopsis all chromosomes, <=1 Mb"
tag          <- if (length(args) >= 7) args[7] else "Ath"
score_type   <- if (length(args) >= 8) args[8] else "phylop"
if (score_type == "phastcons") {
  frac_col <- "frac_ge_0.8"; mean_col <- "mean_phastcons"
  frac_lab <- "Delta median frac_ge_0.8 (eccDNA - background)"
  mean_lab <- "Delta median mean phastCons (eccDNA - background)"
  mean_short <- "Mean phastCons"
} else if (score_type == "gerp") {
  frac_col <- "frac_gt_0"; mean_col <- "mean_gerp"
  frac_lab <- "Delta median frac (eccDNA - background)"
  mean_lab <- "Delta median mean GERP (eccDNA - background)"
  mean_short <- "Mean GERP"
} else {
  frac_col <- "frac_gt_0"; mean_col <- "mean_phylop"
  frac_lab <- "Delta median frac (eccDNA - background)"
  mean_lab <- "Delta median mean PhyloP (eccDNA - background)"
  mean_short <- "Mean PhyloP"
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"

theme_bar <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
      axis.line = element_line(colour = "black", linewidth = 0.35),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      axis.title = element_text(size = 9.5, face = "bold", family = FONT, colour = "black"),
      axis.text = element_text(size = 8, face = "bold", family = FONT, colour = "black"),
      plot.title = element_text(size = 10, face = "bold", family = FONT, colour = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 7.5, family = FONT, colour = "grey25", hjust = 0.5),
      plot.margin = margin(6, 6, 8, 6, unit = "pt")
    )
}

save_one <- function(p, name, w = 100, h = 80) {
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

star_note <- "Significance vs length-matched background: * p<0.05, ** p<0.01, *** p<0.001, ns = not significant"

# ---- 1. annotation bar (observed median mean PhyloP, annotated vs background) ----
ast <- read_tsv(anno_stats_f, show_col_types = FALSE) %>%
  filter(scope == "anno", metric == mean_col,
         !is.na(p), n_bg >= 10, n_obs >= 100) %>%
  mutate(stars = stars(p),
         lab = paste0(stars, "\np ", fmt_p(p), "\nδ ", sprintf("%+.2f", cliff)),
         anno_class = factor(anno_class, levels = anno_class[order(med_obs)]))
p1 <- ggplot(ast, aes(med_obs, anno_class)) +
  geom_col(fill = "#5e81ac", width = 0.65) +
  geom_text(aes(label = lab), hjust = -0.05, size = 2.2, lineheight = 0.9,
            family = FONT, colour = "grey25") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.55))) +
  labs(x = paste0("Median ", mean_short, " (eccDNA)"), y = NULL, title = label,
       subtitle = paste0("Bar = observed median; labels = vs HOMER-annotated background within class\n",
                         "stars: * p<0.05, ** p<0.01, *** p<0.001, ns = not significant")) +
  theme_bar()
save_one(p1, paste0("BarSig_", tag, "_annotation"), 105, 80)

# ---- 2. length-bin delta bars with stars ----
ls <- read_tsv(length_stats_f, show_col_types = FALSE) %>%
  mutate(length_bin = factor(length_bin, levels = length_bin))

make_len_bar <- function(y, pcol, cliffcol, ylab, fname, color) {
  st <- ls %>% mutate(
    stars = stars(.data[[pcol]]),
    y = .data[[y]],
    lab = stars,
    ytext = y + ifelse(y >= 0, 0.02 * diff(range(y, na.rm = TRUE)),
                       -0.02 * diff(range(y, na.rm = TRUE))),
    vj = ifelse(y >= 0, 0, 1)
  )
  p <- ggplot(st, aes(length_bin, y)) +
    geom_col(fill = color, width = 0.68) +
    geom_hline(yintercept = 0, linewidth = 0.35) +
    geom_text(data = st %>% filter(y >= 0), aes(label = lab),
              vjust = 0, size = 2.4, family = FONT, colour = "grey20") +
    geom_text(data = st %>% filter(y < 0), aes(label = lab),
              vjust = 1, size = 2.4, family = FONT, colour = "grey20") +
    scale_y_continuous(expand = expansion(mult = c(0.14, 0.10))) +
    labs(x = NULL, y = ylab, title = label, subtitle = star_note) +
    theme_bar() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_one(p, fname, 120, 82)
}

make_len_bar("delta_frac", "p_frac", "cliff_frac",
             frac_lab,
             paste0("BarSig_", tag, "_length_delta_frac"), "#b2182b")
make_len_bar("delta_mean", "p_mean", "cliff_mean",
             mean_lab,
             paste0("BarSig_", tag, "_length_delta_mean"), "#5e81ac")

cat("[done] ->", outdir, "\n")
