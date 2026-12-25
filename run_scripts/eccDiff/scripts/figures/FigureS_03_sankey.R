# 03_sankey.R —— eccDNA CNV 类别 → 表观状态 → 表达响应（ggalluvial，r_viz）
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggalluvial) })
A <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", A[grep("^--file=", A)])))
PROJ_ROOT <- { .p <- Sys.getenv("PROJECT_ROOT", unset = normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE)); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
SRC <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results", "layers") else file.path(PROJ_ROOT, "out", "results", "layers")   # 输入 TSV 来自 02 分析结果
OUT <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "03 整合草稿", "eccDiff", "figures", "integration") else file.path(PROJ_ROOT, "out", "figures", "integration")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FONT <- "Times New Roman"

d <- fread(file.path(SRC, "multi_evidence_loci.tsv"))
d[, cnv := fifelse(class == "CNV_coupled", "CNV coupled",
            fifelse(class == "CNV_independent", "CNV independent", "Other"))]
d[, epi := fcase(te_flag == 1 & si_flag == 1 & chh_flag == 1, "TE+ siRNA+ CHH+",
                 te_flag == 1, "TE+",
                 si_flag == 1, "siRNA+",
                 chh_flag == 1, "CHH+",
                 default = "none")]
d[, expr := fifelse(deg == 1, "DEG yes", "DEG no")]
s <- d[, .N, by = .(cnv, epi, expr)]
s[, cnv := factor(cnv, levels = c("CNV coupled","CNV independent","Other"))]

p <- ggplot(s, aes(axis1 = cnv, axis2 = epi, axis3 = expr, y = N)) +
  geom_alluvium(aes(fill = cnv), width = 1/8, alpha = 0.65) +
  geom_stratum(width = 1/8, fill = "grey95", colour = "grey40", linewidth = 0.2) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.2, family = FONT) +
  scale_x_discrete(limits = c("CNV", "Epigenetic state", "Expression"), expand = c(0.05, 0.05)) +
  scale_fill_manual(values = c("CNV coupled" = "#E64B35", "CNV independent" = "#4DBBD5",
                               "Other" = "#B7B7B7"), name = NULL) +
  labs(y = "Loci") +
  theme_minimal(base_family = FONT, base_size = 7) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(),
        legend.position = "bottom")

png(file.path(OUT, "sankey.png"), width = 6.2, height = 4.2, units = "in", res = 400); print(p); dev.off()
svg(file.path(OUT, "sankey.svg"), width = 6.2, height = 4.2); print(p); dev.off()
cairo_pdf(file.path(OUT, "sankey.pdf"), width = 6.2, height = 4.2); print(p); dev.off()
cat("[ok] sankey\n")
