#!/usr/bin/env Rscript
# 15b_ggpubr_three_forms.R -- 用 ggpubr 输出三种形式：
#   1) boxplot + pairwise p (p.format) + global p
#   2) violin + boxplot inside + pairwise p (p.format) + global p
#   3) violin + boxplot inside + pairwise p.signif 星号 + global p
# 数据：Ath + Oryza 合并，全部为下采样绘图数据（p 由 stat_compare_means 在绘图数据上计算）
# 用法：
#   Rscript scripts/15b_ggpubr_three_forms.R [root] [datadir] [outdir]

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(readr)
  library(stringr)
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
root    <- if (length(args) >= 1) args[1] else IN_CONS
datadir <- if (length(args) >= 2) args[2] else file.path(IN_ROOT, "out", "conservation", "ggpubr_three_forms", "data")
outdir  <- if (length(args) >= 3) args[3] else file.path(OUT_CONS, "ggpubr_three_forms")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
only <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else NULL
want <- function(f) is.null(only) || f %in% only
score_type <- if (length(args) >= 5) args[5] else "phylop"
if (score_type == "phastcons") {
  frac_col <- "frac_ge_0.8"; mean_col <- "mean_phastcons"
  frac_lab <- "Fraction of bases with phastCons \u2265 0.8"; mean_lab <- "Mean phastCons"
  assay_lab <- "phastCons"; score_prefix <- "PhastCons"
} else if (score_type == "gerp") {
  frac_col <- "frac_gt_0"; mean_col <- "mean_gerp"
  frac_lab <- "Fraction of bases with GERP > 0"; mean_lab <- "Mean GERP"
  assay_lab <- "GERP"; score_prefix <- "GERP"
} else {
  frac_col <- "frac_gt_0"; mean_col <- "mean_phylop"
  frac_lab <- "Fraction of bases with PhyloP > 0"; mean_lab <- "Mean PhyloP"
  assay_lab <- "PhyloP"; score_prefix <- ""
}
family_prefix <- if (score_type == "phylop") "" else paste0(score_prefix, "_")
metric_labs <- setNames(c(frac_lab, mean_lab), c(frac_col, mean_col))

FONT <- "Times New Roman"
PAL_GROUP <- c(background = "#92c5de", eccDNA = "#b2182b")
PAL_SRC <- c(background = "#92c5de", CIRCexplorer2 = "#b2182b",
             CircleFinder = "#ef8a62", find_circ = "#67a9cf")

theme_gg <- function(base_size = 8) {
  theme_pubr(base_size = base_size, base_family = FONT) +
    theme(
      axis.text = element_text(size = 7.5, face = "bold", family = FONT, colour = "black"),
      axis.title = element_text(size = 9, face = "bold", family = FONT, colour = "black"),
      plot.title = element_text(size = 10, face = "bold", family = FONT, colour = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 7, family = FONT, colour = "grey30", hjust = 0.5),
      legend.text = element_text(size = 7.5, face = "bold", family = FONT),
      legend.title = element_blank(),
      plot.margin = margin(6, 8, 8, 6, unit = "pt")
    )
}

save_one <- function(p, name, w = 165, h = 105) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

fmt_p <- function(p, global = FALSE) {
  if (is.na(p)) return("NA")
  if (p < 2e-16) return(if (global) "p < 2e-16" else "<2e-16")
  s <- if (p < 1e-4) formatC(p, format = "e", digits = 1) else as.character(signif(p, 2))
  if (global) paste0("p = ", s) else s
}

fmt_stars <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 1e-2) "**" else
    if (p < 0.05) "*" else "ns"
}

# 按每个分面（子图）各自的数据范围计算：两两比较括号 / p 标签 / 全局 p 的 y 坐标
build_ann <- function(d, comps, facet, xlevels, box) {
  sp_vals <- if (facet) unique(as.character(d$species)) else "__all__"
  out_b <- list(); out_g <- list()
  grp_top <- function(v) {
    if (!box) return(max(v))
    q <- quantile(v, c(0.25, 0.75), names = FALSE)
    min(max(v), q[2] + 1.5 * (q[2] - q[1]))
  }
  for (sp in sp_vals) {
    dd <- if (facet) d[as.character(d$species) == sp, , drop = FALSE] else d
    rng <- diff(range(dd$y, na.rm = TRUE))
    if (!is.finite(rng) || rng <= 0) rng <- 1
    placed <- NULL
    for (cm in comps) {
      a <- cm[1]; b <- cm[2]
      ya <- dd$y[dd$x == a]; yb <- dd$y[dd$x == b]
      if (!length(ya) || !length(yb)) next
      pv <- suppressWarnings(wilcox.test(ya, yb)$p.value)
      ta <- grp_top(ya); tb <- grp_top(yb)
      y <- max(ta, tb) + 0.05 * rng
      ia <- match(a, xlevels); ib <- match(b, xlevels)
      if (!is.null(placed)) {
        for (k in seq_len(nrow(placed))) {
          if (max(min(ia, ib), placed$i1[k]) <= min(max(ia, ib), placed$i2[k]))
            y <- max(y, placed$y[k] + 0.09 * rng)
        }
      }
      placed <- rbind(placed, data.frame(i1 = min(ia, ib), i2 = max(ia, ib), y = y))
      out_b[[length(out_b) + 1]] <- data.frame(
        species = if (facet) sp else NA_character_,
        x1 = factor(a, levels = xlevels), x2 = factor(b, levels = xlevels),
        y = y, t1 = ta, t2 = tb, ylab = y + 0.022 * rng,
        lab = fmt_p(pv), pv = pv, stringsAsFactors = FALSE
      )
    }
    if (!is.null(placed) && length(out_b)) {
      pglob <- if (nlevels(droplevels(dd$x)) > 1)
        suppressWarnings(kruskal.test(dd$y ~ dd$x)$p.value) else NA_real_
      out_g[[length(out_g) + 1]] <- data.frame(
        species = if (facet) sp else NA_character_,
        x = factor(xlevels[1], levels = xlevels),
        y = max(placed$y) + 0.10 * rng,
        lab = fmt_p(pglob, global = TRUE), stringsAsFactors = FALSE
      )
    }
  }
  list(b = if (length(out_b)) do.call(rbind, out_b) else NULL,
       g = if (length(out_g)) do.call(rbind, out_g) else NULL)
}

add_ann <- function(p, ann, stars, global_p, facet) {
  b <- ann$b
  if (!is.null(b)) {
    p <- p +
      geom_segment(data = b, aes(x = x1, xend = x2, y = y, yend = y),
                   inherit.aes = FALSE, linewidth = 0.32, colour = "black") +
      geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = t1),
                   inherit.aes = FALSE, linewidth = 0.32, colour = "black") +
      geom_segment(data = b, aes(x = x2, xend = x2, y = y, yend = t2),
                   inherit.aes = FALSE, linewidth = 0.32, colour = "black")
    if (stars) {
      b$lab <- vapply(b$pv, fmt_stars, character(1))
      p <- p + geom_text(data = b, aes(x = x1, y = ylab, label = lab),
                         inherit.aes = FALSE, size = 3.2, family = FONT,
                         vjust = 0, nudge_x = 0.5)
    } else {
      p <- p + geom_text(data = b, aes(x = x1, y = ylab, label = lab),
                         inherit.aes = FALSE, size = 2.3, family = FONT,
                         vjust = 0, nudge_x = 0.5)
    }
  }
  if (global_p && !is.null(ann$g)) {
    p <- p + geom_text(data = ann$g, aes(x = x, y = y, label = lab),
                       inherit.aes = FALSE, size = 2.5, family = FONT,
                       hjust = 0, vjust = 0)
  }
  p
}

make_three <- function(d, family, metric, xlevels, xlabels, comps,
                       fillcol, pal, facet = TRUE, legend = "none",
                       title = "", w = 165, h = 105, global_p = FALSE) {
  d$y <- d[[metric]]
  d <- d[!is.na(d$y), , drop = FALSE]
  d$x <- factor(as.character(d$x), levels = xlevels)

  common <- list(
    data = d, x = "x", y = "y", fill = fillcol,
    palette = pal, ggtheme = theme_gg(),
    xlab = "",
    ylab = unname(metric_labs[[metric]]),
    legend = legend
  )
  if (facet) {
    common$facet.by <- "species"
    common$scales <- "free_y"
  }

  # 1) boxplot + p.format + global p
  ann1 <- build_ann(d, comps, facet, xlevels, box = TRUE)
  p1 <- do.call(ggboxplot, c(common, list(
    outlier.shape = NA, width = 0.62, linewidth = 0.3, title = title
  ))) +
    scale_x_discrete(labels = xlabels) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.05))) +
    theme_gg() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_one(add_ann(p1, ann1, FALSE, global_p, facet),
           paste0(family_prefix, family, "_", metric, "_box_p"), w, h)

  # 2) violin + boxplot inside + p.format + global p
  ann2 <- build_ann(d, comps, facet, xlevels, box = FALSE)
  p2 <- do.call(ggviolin, c(common, list(
    add = "boxplot",
    add.params = list(fill = "white", width = 0.14, outlier.shape = NA, linewidth = 0.25),
    trim = FALSE, scale = "width", linewidth = 0.3, title = title
  ))) +
    scale_x_discrete(labels = xlabels) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.05))) +
    theme_gg() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_one(add_ann(p2, ann2, FALSE, global_p, facet),
           paste0(family_prefix, family, "_", metric, "_violin_p"), w, h)

  # 3) violin + boxplot inside + p.signif + global p
  ann3 <- build_ann(d, comps, facet, xlevels, box = FALSE)
  p3 <- do.call(ggviolin, c(common, list(
    add = "boxplot",
    add.params = list(fill = "white", width = 0.14, outlier.shape = NA, linewidth = 0.25),
    trim = FALSE, scale = "width", linewidth = 0.3, title = title
  ))) +
    scale_x_discrete(labels = xlabels) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.05))) +
    theme_gg() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_one(add_ann(p3, ann3, TRUE, global_p, facet),
           paste0(family_prefix, family, "_", metric, "_violin_stars"), w, h)
}

# ---------------- overall ----------------
d <- read_tsv(file.path(datadir, "plot_overall.tsv.gz"), show_col_types = FALSE)
sp_present <- intersect(c("A. thaliana", "O. sativa"), unique(as.character(d$species)))
d$x <- paste(d$species, d$group, sep = "|")
xl <- as.vector(rbind(paste(sp_present, "background", sep = "|"),
                      paste(sp_present, "eccDNA", sep = "|")))
xlab <- as.vector(rbind(paste(sp_present, "background", sep = "\n"),
                        paste(sp_present, "eccDNA", sep = "\n")))
comps <- lapply(sp_present, function(sp) c(paste(sp, "background", sep = "|"),
                                           paste(sp, "eccDNA", sep = "|")))
if (want("Overall")) {
  for (m in c(frac_col, mean_col)) {
    make_three(d, "Overall", m, xl, xlab, comps, "group", PAL_GROUP,
               facet = FALSE, legend = "top",
               title = paste0("Whole-genome ", assay_lab), w = 105, h = 105,
               global_p = FALSE)
  }
}

# ---------------- source (engines pooled into eccDNA) ----------------
d <- read_tsv(file.path(datadir, "plot_source.tsv.gz"), show_col_types = FALSE)
d$x <- ifelse(d$source == "background", "background", "eccDNA")
d$grp <- d$x
xl <- c("background", "eccDNA")
comps <- list(c("background", "eccDNA"))
if (want("Source")) {
  for (m in c(frac_col, mean_col)) {
    make_three(d, "Source", m, xl, xl, comps, "grp", PAL_GROUP,
               facet = TRUE, legend = "top",
               title = paste0("Whole-genome ", assay_lab, ": eccDNA vs background"),
               w = 145, h = 105)
  }
}

# ---------------- annotation (HOMER-annotated background) ----------------
d <- read_tsv(file.path(datadir, "plot_annotation.tsv.gz"), show_col_types = FALSE)
cls <- c("promoter", "TTS", "exon", "Intergenic")
xl <- as.vector(rbind(paste(cls, "background", sep = "|"),
                      paste(cls, "eccDNA", sep = "|")))
xlab <- as.vector(rbind(paste(cls, "background", sep = "\n"),
                        paste(cls, "eccDNA", sep = "\n")))
d$x <- paste(d$anno_class, d$group, sep = "|")
comps <- lapply(cls, function(cl) c(paste(cl, "background", sep = "|"),
                                    paste(cl, "eccDNA", sep = "|")))
if (want("Annotation")) {
  for (m in c(frac_col, mean_col)) {
    make_three(d, "Annotation", m, xl, xlab, comps, "group", PAL_GROUP,
               facet = TRUE, legend = "top",
               title = paste0("Whole-genome ", assay_lab, " by annotation (HOMER-matched background)"),
               w = 185, h = 110)
  }
}

# ---------------- length (coarse bins) ----------------
d <- read_tsv(file.path(datadir, "plot_length.tsv.gz"), show_col_types = FALSE)
bins <- c("<100", "100-500", "500-2k", "2k-10k", ">=10k")
xl <- as.vector(rbind(paste(bins, "background", sep = "|"),
                      paste(bins, "eccDNA", sep = "|")))
xlab <- as.vector(rbind(paste(bins, "background", sep = "\n"),
                        paste(bins, "eccDNA", sep = "\n")))
d$x <- paste(d$length_bin, d$group, sep = "|")
comps <- lapply(bins, function(b) c(paste(b, "background", sep = "|"),
                                    paste(b, "eccDNA", sep = "|")))
if (want("Length")) {
  for (m in c(frac_col, mean_col)) {
    make_three(d, "Length", m, xl, xlab, comps, "group", PAL_GROUP,
               facet = TRUE, legend = "top",
               title = paste0(assay_lab, " by length (coarse bins)"), w = 195, h = 110)
  }
}

cat("[done] ->", outdir, "\n")
