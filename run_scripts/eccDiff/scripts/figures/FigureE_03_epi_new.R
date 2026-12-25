# 03：新位点表观特征（ATAC / WGBS / siRNA）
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

ff <- read_tab(RES, "epigenome", "feature_fisher.tsv")
ff <- ff[!set %in% c("all","CE2","CF","FC","cm875")]
SET_ORDER <- c("core","cm875","Leaf_Induced","Leaf_Lost","Leaf_Shared",
               "Root_Induced","Root_Lost","Root_Shared")

# ---- ATAC ----
a <- ff[grepl("^atac_", family)]
a[, feature := factor(feature, levels = unique(a[order(family, feature), feature]))]
a[, set := factor(set, levels = SET_ORDER)]
pa <- ggplot(a, aes(feature, set, fill = log2(pmax(OR, 0.01)))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                       midpoint = 0, name = "log2 OR") +
  labs(x = NULL, y = NULL) +
  theme_d(x_angle = 90) +
  theme(axis.text.x = element_text(size = 5), axis.text.y = element_text(size = 6))
save3(pa, "epi_atac_heatmap", "epigenome", w = 150, h = 86)

# ---- WGBS ----
w <- ff[family == "wgbs_dmr_sig"]
w[, feature := factor(feature, levels = unique(w[order(feature), feature]))]
w[, set := factor(set, levels = SET_ORDER)]
pw <- ggplot(w, aes(feature, set, fill = log2(pmax(OR, 0.01)))) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                       midpoint = 0, name = "log2 OR") +
  labs(x = NULL, y = NULL) +
  theme_d(x_angle = 90) +
  theme(axis.text.x = element_text(size = 4.2), axis.text.y = element_text(size = 6))
save3(pw, "epi_wgbs_heatmap", "epigenome", w = 170, h = 86)

# ---- siRNA ----
s <- ff[family == "sirna"]
s[, set := factor(set, levels = SET_ORDER)]
s[, sig := FDR < 0.05]
ps <- ggplot(s, aes(set, OR, fill = sig)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 1, linewidth = 0.25, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$up), name = "FDR<0.05") +
  labs(x = NULL, y = "Odds ratio (24 nt cluster overlap)") +
  theme_d(x_angle = 35)
save3(ps, "epi_sirna", "epigenome", w = 100, h = 85)
