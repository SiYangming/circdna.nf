# 02_tracks.R —— 候选位点局部轨迹（ggplot2，r_viz 环境）
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
A <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", A[grep("^--file=", A)])))
PROJ_ROOT <- { .p <- Sys.getenv("PROJECT_ROOT", unset = normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE)); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
SRC <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results", "layers") else file.path(PROJ_ROOT, "out", "results", "layers")   # 输入 TSV 来自 02 分析结果
OUT <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "03 整合草稿", "eccDiff", "figures", "integration") else file.path(PROJ_ROOT, "out", "figures", "integration")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FONT <- "Times New Roman"

cand <- fread(file.path(SRC, "track_candidates.tsv"))
tr <- fread(file.path(SRC, "tracks.tsv"))
gn <- fread(file.path(SRC, "genes.tsv"))
ex <- fread(file.path(SRC, "exons.tsv"), header = FALSE)
setnames(ex, c("chrom","start","end","locus_id"))
tr[, grp := fcase(sample %like% "ct_L", "Leaf CT", sample %like% "dt4_L", "Leaf DT4",
                  sample %like% "ct_R", "Root CT", default = "Root DT4")]
tr[, pos := as.integer(pos)]

for (i in seq_len(nrow(cand))) {
  r <- cand[i]; a <- r$start - 3000; b <- r$end + 3000
  d <- tr[locus_id == r$locus_id & pos >= a & pos <= b,
          .(v = mean(value)), by = .(grp, pos)][order(pos)]
  d[, layer := factor(grp, levels = c("Leaf CT","Leaf DT4","Root CT","Root DT4"))]
  g <- gn[locus_id == r$locus_id]
  e <- ex[locus_id == r$locus_id]
  lay <- c("Leaf CT","Leaf DT4","Root CT","Root DT4","Genes","eccDNA")
  pd <- rbind(
    d[, .(layer, x = pos, y = v)],
    g[, .(layer = factor("Genes", levels = lay), x = (start+end)/2, y = 1)],
    data.table(layer = factor("eccDNA", levels = lay), x = (r$start+r$end)/2, y = 1))
  pd[, layer := factor(layer, levels = lay)]

  p <- ggplot() +
    geom_area(data = d, aes(pos, v), fill = "#B7C5E0", alpha = 0.7) +
    geom_line(data = d, aes(pos, v), colour = "#3C5488", linewidth = 0.25) +
    geom_rect(data = data.table(x1 = r$start, x2 = r$end),
              aes(xmin = x1, xmax = x2, ymin = 0, ymax = 0.12), fill = "#DC0000", alpha = 0.75) +
    geom_rect(data = g, aes(xmin = start, xmax = end, ymin = 0.35, ymax = 0.95),
              fill = "#00A087", alpha = 0.55) +
    geom_rect(data = e[, .(start, end)], aes(xmin = start, xmax = end, ymin = 0.45, ymax = 0.85),
              fill = "#00A087") +
    facet_grid(layer ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(labels = function(x) format(x, big.mark = ",")) +
    labs(x = paste0("chr", r$chrom, " position (bp)"), y = NULL,
         title = r$locus_id) +
    theme_classic(base_family = FONT, base_size = 7) +
    theme(strip.background = element_blank(), strip.text.y.left = element_text(angle = 0, size = 6),
          axis.text.y = element_text(size = 5), panel.spacing.y = unit(1, "pt"),
          plot.title = element_text(size = 8, hjust = 0.5), axis.line = element_line(linewidth = 0.3))

  nm <- paste0("tracks_", gsub(":", "_", r$locus_id))
  png(file.path(OUT, paste0(nm, ".png")), width = 7, height = 4.6, units = "in", res = 400)
  print(p); dev.off()
  svg(file.path(OUT, paste0(nm, ".svg")), width = 7, height = 4.6); print(p); dev.off()
  cairo_pdf(file.path(OUT, paste0(nm, ".pdf")), width = 7, height = 4.6); print(p); dev.off()
  cat("[ok]", r$locus_id, "\n")
}
