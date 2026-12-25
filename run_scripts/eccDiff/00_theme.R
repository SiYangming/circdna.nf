# =============================================================================
# 00_theme.R -- Unified theme, palettes, path helpers, data helpers & save utils
#  合并自：
#   - 项目根 00_theme.R                     (2026-12-12 21:35:54)
#   - 03 整合草稿/eccAnnotation/scripts/00_stat_style.R (2026-12-14 21:52:41)
#   - 03 整合草稿/eccATAC/scripts/00_theme.R (2026-12-15 17:02:30)
#   - 03 整合草稿/eccDiff/scripts/00_config.R (2026-12-15 17:04:24)
#  冲突时版式/字体以最新修改的 eccATAC/eccDiff 版本为准（FONT 优先 Nimbus Roman，
#  不可用时退回 Times New Roman），其余函数保留最完整实现。
# Style : NCS (Nature / Cell / Science) journal style
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(ggsci)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(readr)
  library(stringr)
  library(forcats)
  library(scales)
  library(RColorBrewer)
  library(patchwork)
  library(cowplot)
  library(ggrepel)
  library(grid)
  library(gridExtra)
  library(data.table)
})

# ---- 0. 路径自举（项目根 / 工作根 / 输出目录） ------------------------------
.theme_script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})

.find_proj_root <- function(start = getwd()) {
  d <- normalizePath(start, mustWork = FALSE)
  for (i in seq_len(12)) {
    if (dir.exists(file.path(d, "03 整合草稿")) && file.exists(file.path(d, "00_theme.R"))) return(d)
    if (dirname(d) == d) break
    d <- dirname(d)
  }
  d <- normalizePath(start, mustWork = FALSE)
  for (i in seq_len(12)) {
    if (file.exists(file.path(d, "00_theme.R"))) return(d)
    if (dirname(d) == d) break
    d <- dirname(d)
  }
  normalizePath(start, mustWork = FALSE)
}

PROJ <- Sys.getenv("PROJECT_ROOT", unset = "")
if (!nzchar(PROJ)) {
  if (exists("PROJ_ROOT")) PROJ <- PROJ_ROOT
  else PROJ <- .find_proj_root(.theme_script_dir)
}
Sys.setenv(PROJECT_ROOT = PROJ)

# ---- cmnode 布局：数据根 ~/PlanteccDNADB/eccDiff（in/config/work/out） -------------
.ECCDIFF_LOCAL <- dir.exists(file.path(PROJ, "02 萃取", "eccDiff"))
.ECCDIFF_ROOT <- Sys.getenv("ECCDIFF_ROOT", unset = "/home/siyangming/PlanteccDNADB/eccDiff")
if (!.ECCDIFF_LOCAL) {
  PROJ <- .ECCDIFF_ROOT
  Sys.setenv(PROJECT_ROOT = PROJ)
  PROJ_ROOT <- .ECCDIFF_ROOT
  ROOT <- file.path(.ECCDIFF_ROOT, "out")   # save3 / FIG 写到 out/figures/<subdir>
}

# ROOT：本地项目下以 03 整合草稿/<project> 为根；cmnode 布局固定为数据根/out
if (!.ECCDIFF_LOCAL) {
  ROOT <- file.path(.ECCDIFF_ROOT, "out")
} else if (!exists("ROOT")) {
  ROOT <- normalizePath(file.path(.theme_script_dir, ".."), mustWork = FALSE)
}
if (!exists("PROJ_ROOT")) PROJ_ROOT <- if (.ECCDIFF_LOCAL) PROJ else .ECCDIFF_ROOT
if (!exists("DATA")) DATA <- if (.ECCDIFF_LOCAL) file.path(PROJ, "02 萃取", "eccDiff", "work", "data") else file.path(.ECCDIFF_ROOT, "work", "data")
if (!exists("RES"))  RES  <- if (.ECCDIFF_LOCAL) file.path(PROJ, "02 萃取", "eccDiff", "out", "results") else file.path(.ECCDIFF_ROOT, "out", "results")

# eccATAC 输入/输出根（与旧 eccATAC/00_theme.R 兼容）
ECCATAC_ROOT <- Sys.getenv("ECCATAC_ROOT", unset = if (dir.exists(file.path(PROJ, "02 萃取", "eccATAC"))) {
  file.path(PROJ, "02 萃取", "eccATAC")
} else {
  "/home/siyangming/PlanteccDNADB/eccATAC"
})
ECCATAC_OUT <- Sys.getenv("ECCATAC_OUT_ROOT", unset = if (dir.exists(file.path(PROJ, "03 整合草稿", "eccATAC"))) {
  file.path(PROJ, "03 整合草稿", "eccATAC")
} else ECCATAC_ROOT)

# 输出目录：PROJECT_FIGD > ECCATAC_FIGD > ECCATAC_OUT_ROOT/figures
#           > eccDiff/figures/_tmp > 03 整合草稿/<project>/figures > PROJ/figures/main
.figd_env <- Sys.getenv("PROJECT_FIGD", unset = "")
if (!nzchar(.figd_env)) .figd_env <- Sys.getenv("ECCATAC_FIGD", unset = "")
if (!nzchar(.figd_env)) {
  .out_env <- Sys.getenv("ECCATAC_OUT_ROOT", unset = "")
  .figd_env <- if (nzchar(.out_env)) {
    file.path(.out_env, "figures")
  } else if (!.ECCDIFF_LOCAL) {
    file.path(.ECCDIFF_ROOT, "out", "figures", "_tmp")
  } else if (identical(basename(ROOT), "eccDiff")) {
    file.path(ROOT, "figures", "_tmp")
  } else if (grepl("/03 整合草稿/[^/]+/scripts", .theme_script_dir)) {
    file.path(sub("/scripts.*$", "", .theme_script_dir), "figures")
  } else {
    file.path(PROJ, "figures", "main")
  }
}
FIGD <- .figd_env
# 注意：不在此处 dir.create(FIGD)，仅在真正写图（save_fig / save3）时创建，
# 避免任何只 source 主题的脚本在项目根目录反复生成空的 figures/main 目录。

# ---- 1. 字体（版式按最新修改的 eccATAC/eccDiff 版本：优先 Nimbus Roman） ----
FONT <- local({
  fams <- tryCatch(systemfonts::system_fonts()$family, error = function(e) character())
  if ("Nimbus Roman" %in% fams) "Nimbus Roman"
  else if ("Times New Roman" %in% fams) "Times New Roman"
  else "Nimbus Roman"
})
STAT_FONT <- FONT

# ---- 2. 物种缩写与全局固定排序 (16 个物种/单倍型) ---------------------------
ABBR <- c(
  "Arabidopsis_thaliana"        = "A. thaliana",
  "Alopecurus_myosuroides"      = "A. myosuroides",
  "Amaranthus_palmeri"          = "A. palmeri",
  "Artemisia_annua"             = "A. annua",
  "Beta_vulgaris"               = "B. vulgaris",
  "Cryptomeria_japonica"        = "C. japonica",
  "Cynodon_dactylon"            = "C. dactylon",
  "Daucus_carota"               = "D. carota",
  "Helianthus_annuus"           = "H. annuus",
  "Lycium_ruthenicum"           = "L. ruthenicum",
  "Nicotiana_benthamiana"       = "N. benthamiana",
  "Oryza_sativa"                = "O. sativa",
  "Solanum_lycopersicum"        = "S. lycopersicum",
  "Tragopogon_porrifolius_hap1" = "T. porrifolius (hap1)",
  "Tragopogon_porrifolius_hap2" = "T. porrifolius (hap2)",
  "Tragopogon_porrifolius"      = "T. porrifolius",
  "Triticum_aestivum"           = "T. aestivum"
)

SP_ORDER <- c(
  "Arabidopsis_thaliana", "Oryza_sativa", "Solanum_lycopersicum",
  "Triticum_aestivum", "Lycium_ruthenicum", "Cynodon_dactylon",
  "Daucus_carota", "Beta_vulgaris", "Tragopogon_porrifolius_hap1",
  "Tragopogon_porrifolius_hap2", "Tragopogon_porrifolius",
  "Artemisia_annua", "Nicotiana_benthamiana", "Cryptomeria_japonica",
  "Amaranthus_palmeri", "Alopecurus_myosuroides", "Helianthus_annuus"
)

abbr_sp <- function(x) {
  key <- stringr::str_replace_all(as.character(x), " ", "_")
  y <- unname(ABBR[key])
  ifelse(is.na(y), stringr::str_replace_all(key, "_", " "), y)
}

reorder_sp <- function(x, levels = SP_ORDER, reverse = TRUE) {
  abbr_x <- abbr_sp(x)
  valid_levels <- abbr_sp(levels[abbr_sp(levels) %in% unique(abbr_x)])
  if (reverse) valid_levels <- rev(valid_levels)
  factor(abbr_x, levels = valid_levels)
}

# ---- 3. NCS 调色板与预设颜色 ------------------------------------------------
NCS <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
         "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")

ncs_pal <- function(n = 8, pal = "npg") {
  f <- switch(pal,
              npg    = ggsci::pal_npg("nrc")(10),
              aaas   = ggsci::pal_aaas("default")(10),
              lancet = ggsci::pal_lancet("lanonc")(9),
              jco    = ggsci::pal_jco("default")(10),
              d3     = ggsci::pal_d3("category20")(20)
  )
  if (n <= length(f)) f[seq_len(n)] else colorRampPalette(f)(n)
}

# 为所有预设物种绑定固定颜色，保证跨图配色统一
SP_COLORS <- setNames(ncs_pal(length(SP_ORDER), "npg"), abbr_sp(SP_ORDER))

COL <- list(
  up     = "#DC0000",   # red   : induced / up
  down   = "#3C5488",   # blue  : lost / down
  ns     = "#B7B7B7",   # grey  : not significant
  acc    = "#00A087",   # teal  : accent
  ctrl   = "#4DBBD5",   # cyan  : control
  treat  = "#E64B35",   # coral : treatment
  bp     = "#E64B35",
  cm     = "#4DBBD5"
)

# eccDiff 引擎/状态/样本配置
SAMPLES <- c("ct_L1","ct_L2","ct_R1","ct_R2","dt4_L1","dt4_L2","dt4_R1","dt4_R2")
GROUP_ORDER <- c("Leaf_CT","Leaf_DT4","Root_CT","Root_DT4")
GROUPS <- list(Leaf_CT = c("ct_L1","ct_L2"), Leaf_DT4 = c("dt4_L1","dt4_L2"),
               Root_CT = c("ct_R1","ct_R2"), Root_DT4 = c("dt4_R1","dt4_R2"))
GROUP_COL <- c(Leaf_CT = "#4DBBD5", Leaf_DT4 = "#E64B35",
               Root_CT = "#00A087", Root_DT4 = "#3C5488")
# 引擎配色：旧 CM / 旧 CE2 / 旧 CF 用浅色，新 CE2/CF/DB 用同色深版
ENG_COL <- c(
  CircleMap      = "#E64B35",
  CIRCexplorer2  = "#4DBBD5",
  CircleFinder   = "#00A087",
  find_circ      = "#3C5488",
  CM             = "#E64B35",
  CE2            = "#4DBBD5",
  CF             = "#00A087",
  FC             = "#3C5488",
  DB             = "#DC0000"
)
STATUS_COL <- c(Induced = COL$up, Lost = COL$down, Shared = COL$acc,
                Absent = "#D9D9D9", `Absent ` = "#D9D9D9")
STATUS_LEVELS <- c("Induced","Lost","Shared","Absent")

# ---- 4. 通用坐标数据预处理函数 (适配 species/sample/haplotype/chrom/start/end) -
prep_genomic_df <- function(df, merge_hap = TRUE) {
  df %>%
    mutate(
      sp_raw = if (merge_hap && "haplotype" %in% names(.)) {
        ifelse(!is.na(haplotype) & haplotype != "NA" & !str_detect(species, "hap"),
               paste0(species, "_", haplotype), species)
      } else {
        species
      },
      sp_label = reorder_sp(sp_raw),
      length   = as.numeric(end) - as.numeric(start)
    ) %>%
    filter(is.na(length) | length > 0)
}

# ---- 5. NCS 期刊主题 --------------------------------------------------------
theme_ncs <- function(base_size = 7, base_family = FONT, x_angle = 0,
                      legend_pos = "right", italic_y = FALSE, italic_x = FALSE) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text               = element_text(family = base_family, colour = "black"),
      panel.grid         = element_blank(),
      panel.background   = element_rect(fill = "white", colour = NA),
      plot.background    = element_rect(fill = "white", colour = NA),
      axis.line          = element_line(colour = "black", linewidth = 0.35),
      axis.ticks         = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length  = unit(1.6, "pt"),
      axis.text          = element_text(colour = "black", size = base_size),
      axis.text.x        = element_text(
        size = base_size, angle = x_angle,
        face = if (italic_x) "italic" else "plain",
        hjust = if (x_angle == 0) 0.5 else 1,
        vjust = if (x_angle == 0) 0.5 else 1
      ),
      axis.text.y        = element_text(
        size = base_size,
        face = if (italic_y) "italic" else "plain"
      ),
      axis.title         = element_text(colour = "black", size = base_size + 0.5),
      plot.title         = element_text(colour = "black", size = base_size + 1.5,
                                        face = "bold", hjust = 0.5, margin = margin(b = 3)),
      plot.subtitle      = element_text(colour = "grey25", size = base_size,
                                        hjust = 0.5, margin = margin(b = 4)),
      plot.caption       = element_text(colour = "grey35", size = base_size - 0.5, hjust = 0.5),
      plot.tag           = element_text(colour = "black", face = "bold", size = base_size + 2),
      legend.text        = element_text(colour = "black", size = base_size - 0.5),
      legend.title       = element_text(colour = "black", size = base_size, face = "plain"),
      legend.key.size    = unit(9, "pt"),
      legend.key         = element_blank(),
      legend.background  = element_blank(),
      legend.margin      = margin(1, 1, 1, 1),
      legend.box.spacing = unit(3, "pt"),
      strip.text         = element_text(colour = "black", size = base_size, face = "plain"),
      strip.background   = element_rect(fill = "grey93", colour = NA),
      plot.margin        = margin(5, 7, 5, 5, unit = "pt"),
      legend.position    = legend_pos
    )
}

theme_set(theme_ncs())

# eccAnnotation 统计图样式（合并自 00_stat_style.R）
theme_stat <- function(base_size = 7, x_angle = 0, italic_x = FALSE,
                       legend_pos = "right") {
  theme_ncs(base_size = base_size, base_family = STAT_FONT, x_angle = x_angle,
            legend_pos = legend_pos, italic_x = italic_x) +
    theme(
      text              = element_text(family = STAT_FONT, colour = "black", face = "bold"),
      axis.line         = element_line(colour = "black", linewidth = 0.6),
      axis.ticks        = element_line(colour = "black", linewidth = 0.45),
      axis.text         = element_text(size = 9, face = "bold", colour = "black",
                                       family = STAT_FONT),
      axis.text.x       = element_text(
        size = 9, face = if (italic_x) "bold.italic" else "bold",
        angle = x_angle, hjust = if (x_angle == 0) 0.5 else 1,
        vjust = if (x_angle == 0) 0.5 else 1, family = STAT_FONT
      ),
      axis.text.y       = element_text(size = 9, face = "bold", family = STAT_FONT),
      axis.title        = element_text(size = 10, face = "bold", family = STAT_FONT),
      plot.title        = element_text(size = 10, face = "bold", hjust = 0,
                                       margin = margin(b = 4), family = STAT_FONT),
      plot.caption      = element_text(size = 7.5, colour = "#404040",
                                       hjust = 0, family = STAT_FONT),
      plot.caption.position = "plot",
      legend.text       = element_text(size = 9, face = "bold", family = STAT_FONT),
      legend.title      = element_text(size = 9.5, face = "bold", family = STAT_FONT),
      legend.key.size   = unit(10, "pt"),
      strip.text        = element_text(size = 9, face = "bold", family = STAT_FONT),
      panel.grid.major.y = element_line(colour = "#E5E5E5", linewidth = 0.25),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    )
}

# eccDiff 主题包装
theme_d <- function(base_size = 7, legend_pos = "right", x_angle = 0) {
  theme_ncs(base_size = base_size, legend_pos = legend_pos, x_angle = x_angle) +
    theme(legend.position = legend_pos)
}

# ---- 6. 辅助函数与多格式保存 ------------------------------------------------
fmt_num  <- function(x) label_number(scale_cut = cut_short_scale())(x)
wrap_lab <- function(x, w = 18) str_wrap(x, width = w)

HAVE_SVGGLITE <- requireNamespace("svglite", quietly = TRUE)

save_fig <- function(plot, name, w = 120, h = 90, units = "mm", dpi = 400, pdf = TRUE) {
  dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)
  png_file <- file.path(FIGD, paste0(name, ".png"))
  ggsave(png_file, plot, width = w, height = h, units = units, dpi = dpi,
         bg = "white", limitsize = FALSE)
  if (HAVE_SVGGLITE) {
    ggsave(file.path(FIGD, paste0(name, ".svg")), plot, width = w, height = h,
           units = units, device = svglite::svglite, bg = "white", limitsize = FALSE)
  }
  if (pdf) {
    # 先写同目录临时文件再原子替换：iCloud/Obsidian 目录下直接覆盖旧 PDF 偶尔不生效
    pdf_file <- file.path(FIGD, paste0(name, ".pdf"))
    tmp_pdf  <- file.path(FIGD, paste0(".", name, ".tmp.pdf"))
    ggsave(tmp_pdf, plot, width = w, height = h,
           units = units, device = cairo_pdf, bg = "white", limitsize = FALSE)
    if (!file.rename(tmp_pdf, pdf_file)) {
      file.copy(tmp_pdf, pdf_file, overwrite = TRUE)
      unlink(tmp_pdf)
    }
  }
  cat(sprintf("  [ok] %-36s %5.0f x %5.0f %s\n", name, w, h, units))
  invisible(png_file)
}

# eccDiff: 保存到 ROOT/figures/<subdir>
save3 <- function(p, name, subdir, w = 120, h = 90) {
  d <- file.path(ROOT, "figures", subdir)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  assign("FIGD", d, envir = .GlobalEnv)
  save_fig(p, name, w = w, h = h)
}

# eccDiff: 读表/读矩阵
read_tab <- function(...) fread(file.path(...), sep = "\t")
read_mat <- function(f) { x <- fread(f); setnames(x, 1, "region_id"); x }

fmt_engine <- function(x) factor(x, levels = c("CircleMap","CIRCexplorer2","CircleFinder",
                                               "find_circ","CM","CE2","CF","FC","DB"))

tag_panels <- function(p, tag_levels = "A") {
  p + plot_annotation(tag_levels = tag_levels) &
    theme(
      plot.tag = element_text(family = FONT, face = "bold", size = 9, hjust = 0, vjust = 1),
      plot.tag.position = c(0.01, 0.99),
      plot.margin = margin(8, 6, 4, 8, unit = "pt")
    )
}

# eccDiff: 火山图
volcano_plot <- function(d, xlab, ylab, lab_n = 3, pt = 0.5, alpha = 0.25) {
  d <- as.data.table(d)
  d <- d[!is.na(pvalue) & !is.na(log2FoldChange)]
  d[, cls := fifelse(!is.na(padj) & padj < 0.05 & log2FoldChange >= 1, "up",
              fifelse(!is.na(padj) & padj < 0.05 & log2FoldChange <= -1, "down", "ns"))]
  d[, y := -log10(pvalue)]
  ymax <- as.numeric(quantile(d$y, 0.995, na.rm = TRUE))
  d[, y := pmin(y, ymax)]
  lab <- d[cls != "ns"][order(padj, pvalue)]
  lab <- lab[seq_len(min(lab_n, nrow(lab)))]
  lab[, pos := suppressWarnings(as.numeric(sub("-.*$", "", sub("^[^:]*:", "", region_id))))]
  lab[, lab_txt := fifelse(is.na(pos), region_id,
        paste0(sub(":.*$", "", region_id), ":",
               format(round(pos / 1000), big.mark = ","), " kb"))]
  ggplot(d, aes(log2FoldChange, y)) +
    geom_hline(yintercept = -log10(0.05), linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = c(-1, 1), linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    geom_point(aes(colour = cls), size = pt, alpha = alpha, stroke = 0) +
    scale_colour_manual(values = c(up = COL$up, down = COL$down, ns = COL$ns), name = NULL) +
    geom_text_repel(data = lab, aes(label = lab_txt), size = 1.7, family = FONT,
                    min.segment.length = 0.2, segment.size = 0.15,
                    box.padding = 0.15, max.overlaps = Inf, seed = 1) +
    labs(x = xlab, y = ylab) +
    theme_d()
}

cat("== 00_theme.R loaded | output ->", FIGD, "==\n")
