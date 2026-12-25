# 附图：按软件的位点级表观特征（基因计数/GO 相关图已移除）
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
ff <- ff[set %in% c("CE2","CF","FC")]
feat <- c("ocr_ct_L","ocr_dt4_L","dmr_HZ_Y_CHH","dmr_206_Y_CHH","sirna_24nt")
x <- ff[feature %in% feat]
x[, feature := factor(feature, levels = feat)]
x[, set := factor(set, levels = c("CE2","CF","FC"),
                    labels = c("CIRCexplorer2","CircleFinder","find_circ"))]
p2 <- ggplot(x, aes(feature, set, fill = log2(pmax(OR, 0.01)))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up, midpoint = 0, name = "log2 OR") +
  labs(x = NULL, y = NULL) +
  theme_d(x_angle = 30)
save3(p2, "FigE_epi_engine", "enrichment", w = 105, h = 72)
