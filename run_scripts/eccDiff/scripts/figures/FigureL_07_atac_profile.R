# 20_atac_profile.R
# 断点 ATAC profile / heatmap + 干湿信号变化与 eccDNA 丰度变化
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
source(local({
  .ec_theme <- c(file.path(HERE, "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
EPI <- file.path(RES, "epigenome")

prof <- fread(file.path(EPI, "atac_profiles.tsv"))
prof[, bin := as.integer(bin) - 20L]
SETS <- c("Leaf_Induced","Leaf_Lost","Leaf_Shared","Root_Induced","Root_Lost","Root_Shared")
prof <- prof[set %in% SETS]
prof[, set := factor(set, levels = SETS)]

m <- prof[, .(signal = mean(signal, na.rm = TRUE)), by = .(set, endpoint, bin)]
p <- ggplot(m, aes(bin, signal, colour = set)) +
  geom_line(linewidth = 0.45) +
  facet_wrap(~ endpoint, nrow = 1) +
  scale_colour_manual(values = ncs_pal(length(SETS), "npg"), name = NULL) +
  labs(x = "Distance to breakpoint (100 bp bins)", y = "Mean ATAC signal") +
  theme_d(legend_pos = "bottom") + guides(colour = guide_legend(ncol = 3))
save3(p, "atac_breakpoint_profile", "integration", w = 150, h = 95)

p2 <- ggplot(m, aes(bin, set, fill = signal)) +
  geom_tile() +
  facet_wrap(~ endpoint, nrow = 1) +
  scale_fill_gradient(low = "white", high = COL$treat, name = "ATAC") +
  labs(x = "Distance to breakpoint (100 bp bins)", y = NULL) +
  theme_d() + theme(axis.text.x = element_text(size = 5))
save3(p2, "atac_breakpoint_heatmap", "integration", w = 150, h = 85)

# 干湿联动：ATAC peak max_signal 变化 vs eccDNA CPM log2FC
at <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_atac.tsv.gz"))))
setnames(at, c("feature","locus_id","n","bp","max_signal"))
at <- at[grepl("^atac_ATAC_", feature)]
w <- dcast(at, locus_id ~ feature, value.var = "max_signal", fill = 0)
cnv <- fread(file.path(RES, "layers/cnv_locus.tsv"))
w <- merge(w, cnv[, .(locus_id, lfc_Leaf, lfc_Root)], by = "locus_id")
dlt <- function(a1,a2,b1,b2) (w[[a1]]+w[[a2]])/2 - (w[[b1]]+w[[b2]])/2
w[, `:=`(
  atac_dL = (get("atac_ATAC_dt4_L1") + get("atac_ATAC_dt4_L2"))/2 -
            (get("atac_ATAC_ct_L1")  + get("atac_ATAC_ct_L2"))/2,
  atac_dR = (get("atac_ATAC_dt4_R1") + get("atac_ATAC_dt4_R2"))/2 -
            (get("atac_ATAC_ct_R1")  + get("atac_ATAC_ct_R2"))/2)]
sm <- data.table(
  tissue = c("Leaf","Root"),
  rho = c(cor(w$atac_dL, w$lfc_Leaf, method = "spearman", use = "complete.obs"),
          cor(w$atac_dR, w$lfc_Root, method = "spearman", use = "complete.obs")))
print(sm)

long <- rbind(
  w[, .(tissue = "Leaf", atac_d = atac_dL, ecc_lfc = lfc_Leaf)],
  w[, .(tissue = "Root", atac_d = atac_dR, ecc_lfc = lfc_Root)])
long <- long[is.finite(atac_d) & is.finite(ecc_lfc)]
long <- long[sample(.N, min(.N, 40000))]
p3 <- ggplot(long, aes(atac_d, ecc_lfc, colour = tissue)) +
  geom_point(size = 1.6, alpha = 0.18, stroke = 0) +
  geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  scale_colour_manual(values = c(Leaf = COL$treat, Root = COL$acc), name = NULL) +
  labs(x = "ATAC signal change (DT4 - con)",
       y = "eccDNA CPM log2FC (DT4/con)") +
  theme_d(legend_pos = "bottom")
save3(p3, "atac_drought", "integration", w = 100, h = 90)
