#!/usr/bin/env Rscript
# 11d_plot_annotation_matched.R -- 画 HOMER 注释匹配后的分层比较图
# 每张图一个文件（png/svg/pdf）；输出到新目录，不覆盖旧图。
#
# 用法：
#   Rscript scripts/11d_plot_annotation_matched.R <dir> <prefix> <anno_dir> <outdir> <label> <tag>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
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
dir      <- if (length(args) >= 1) args[1] else file.path(OUT_CONS, "full_Ath")
prefix   <- if (length(args) >= 2) args[2] else "Ath_allchr_phyloP"
anno_dir <- if (length(args) >= 3) args[3] else file.path(OUT_CONS, "annotation_matched_Ath")
outdir   <- if (length(args) >= 4) args[4] else file.path(OUT_CONS, "annotation_matched_Ath")
label    <- if (length(args) >= 5) args[5] else "Arabidopsis all chromosomes, <=1 Mb"
tag      <- if (length(args) >= 6) args[6] else "Ath"
score_type <- if (length(args) >= 7) args[7] else "phylop"
if (score_type == "phastcons") {
  frac_col <- "frac_ge_0.8"; mean_col <- "mean_phastcons"
  frac_lab <- "Fraction of bases with phastCons \u2265 0.8"; mean_lab <- "Mean phastCons"
} else if (score_type == "gerp") {
  frac_col <- "frac_gt_0"; mean_col <- "mean_gerp"
  frac_lab <- "Fraction of bases with GERP > 0"; mean_lab <- "Mean GERP"
} else {
  frac_col <- "frac_gt_0"; mean_col <- "mean_phylop"
  frac_lab <- "Fraction of bases with PhyloP > 0"; mean_lab <- "Mean PhyloP"
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"

theme_am <- function(base_size = 7) {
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

save_one <- function(p, name, w = 100, h = 80) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

obs <- read_tsv(file.path(dir, paste0(prefix, "_locus_scores.tsv.gz")),
                show_col_types = FALSE,
                col_select = c(Annotation, any_of(c(frac_col, mean_col)), length)) %>%
  mutate(anno_class = str_extract(as.character(Annotation), "^[A-Za-z_]+") %>% replace_na("NA"))
bg <- read_tsv(file.path(anno_dir, "bg_homer_annotated.tsv.gz"),
               show_col_types = FALSE,
               col_select = c(anno_class, any_of(c(frac_col, mean_col)), length))

stats <- read_tsv(file.path(anno_dir, "anno_matched_stats.tsv"),
                  show_col_types = FALSE) %>%
  filter(scope == "anno")

cls_tab <- obs %>% count(anno_class) %>% filter(n >= 1000) %>%
  inner_join(bg %>% count(anno_class) %>% filter(n >= 1000), by = "anno_class",
             suffix = c("_obs", "_bg"))
cls_keep <- cls_tab$anno_class

plot_box_by_anno <- function(metric_name, ylab, fname, ylim = NULL) {
  d <- bind_rows(
    obs %>% filter(anno_class %in% cls_keep) %>%
      transmute(anno_class, group = "eccDNA loci", value = .data[[metric_name]]),
    bg %>% filter(anno_class %in% cls_keep) %>%
      transmute(anno_class, group = "Length-matched background", value = .data[[metric_name]])
  ) %>% filter(!is.na(value)) %>%
    mutate(anno_class = factor(anno_class, levels = cls_keep),
           group = factor(group, levels = c("Length-matched background", "eccDNA loci")))
  if (is.null(ylim)) {
    yr <- quantile(d$value, c(0.002, 0.995), na.rm = TRUE)
    ylim <- c(yr[1] - 0.05 * diff(yr), yr[2] + 0.12 * diff(yr))
  }
  p <- ggplot(d, aes(anno_class, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.62, linewidth = 0.3,
                 position = position_dodge(width = 0.8)) +
    scale_fill_manual(values = c("Length-matched background" = "#92c5de",
                                 "eccDNA loci" = "#b2182b")) +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = ylab, title = label,
         subtitle = "Background is HOMER-annotated and compared within annotation class") +
    theme_am() +
    theme(legend.position = "bottom", legend.direction = "horizontal")
  save_one(p, fname, 105, 90)
}

plot_delta <- function(metric_name, ylab, fname) {
  st <- stats %>% filter(metric == metric_name, anno_class %in% cls_keep) %>%
    mutate(anno_class = factor(anno_class, levels = cls_keep)) %>%
    arrange(delta_med) %>%
    mutate(anno_class = factor(anno_class, levels = anno_class))
  st <- st %>% mutate(
    p_lab = ifelse(is.na(p), "NA",
                   ifelse(p < 2.2e-16, "<2.2e-16",
                          ifelse(p < 0.05, format.pval(p, digits = 2, eps = 2.2e-16), "ns"))),
    star = ifelse(is.na(p), "NA",
                  ifelse(p < 1e-3, "***",
                         ifelse(p < 1e-2, "**",
                                ifelse(p < 5e-2, "*", "ns")))),
    lab = paste0(star, "  p ", p_lab, "\nδ ", sprintf("%+.2f", cliff)))
  p <- ggplot(st, aes(delta_med, anno_class)) +
    geom_col(fill = "#5e81ac", width = 0.65) +
    geom_vline(xintercept = 0, linewidth = 0.35) +
    geom_text(aes(label = lab), hjust = -0.08, size = 2.1, lineheight = 0.9,
              family = FONT, colour = "grey25") +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.35))) +
    labs(x = ylab, y = NULL, title = label,
         subtitle = "Stars: * p<0.05, ** p<0.01, *** p<0.001, ns = not significant") +
    theme_am()
  save_one(p, fname, 100, 75)
}

plot_box_by_anno(frac_col, frac_lab,
                 paste0("AnnoMatched_", tag, "_frac_box_by_anno"), c(0, 1))
plot_box_by_anno(mean_col, mean_lab,
                 paste0("AnnoMatched_", tag, "_mean_box_by_anno"))
plot_delta(frac_col, "Delta median frac (eccDNA - background)",
           paste0("AnnoMatched_", tag, "_frac_delta_by_anno"))
plot_delta(mean_col, paste0("Delta median ", sub("^Mean ", "mean ", mean_lab), " (eccDNA - background)"),
           paste0("AnnoMatched_", tag, "_mean_delta_by_anno"))

cat("[done] ->", outdir, "\n")
