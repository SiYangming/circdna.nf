# 图 2：位点长度分布（新 / 旧各一张；新图按软件 + eccDatabase）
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

engs <- c(CE2 = "CIRCexplorer2", CF = "CircleFinder", FC = "find_circ")
dn <- rbindlist(lapply(names(engs), function(e) {
  x <- read_tab(DATA, "new", e, "region_table.tsv")
  x[organelle == "nuclear" & size > 0, .(size, set = engs[[e]])]
}))
db <- read_tab(DATA, "new", "DB", "region_table.tsv")
dn <- rbind(dn,
  db[organelle == "nuclear" & size > 0, .(size, set = "eccDatabase (all)")],
  db[organelle == "nuclear" & n_engines >= 2, .(size, set = "eccDatabase (>=2 engines)")])
dn[, set := factor(set, levels = c(engs, "eccDatabase (all)", "eccDatabase (>=2 engines)"))]

p_new <- ggplot(dn, aes(size, colour = set)) +
  stat_ecdf(linewidth = 0.5, geom = "step") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_colour_manual(values = c("#4DBBD5","#00A087","#3C5488","#DC0000","#E64B35"), name = NULL) +
  labs(x = "Locus length (bp, log10)", y = "Cumulative fraction") +
  theme_d(legend_pos = "bottom") +
  guides(colour = guide_legend(ncol = 2))
save3(p_new, "summary_length_distribution", "summary", w = 112, h = 95)

cm <- read_tab(DATA, "old", "matrices", "CircleMap", "region_table.tsv")
do <- cm[organelle == "nuclear" & size > 0, .(size)]
p_old <- ggplot(do, aes(size)) +
  stat_ecdf(linewidth = 0.55, geom = "step", colour = "#E64B35") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  labs(x = "Locus length (bp, log10)", y = "Cumulative fraction") +
  theme_d()
save3(p_old, "summary_length_distribution", "old/summary", w = 90, h = 88)
