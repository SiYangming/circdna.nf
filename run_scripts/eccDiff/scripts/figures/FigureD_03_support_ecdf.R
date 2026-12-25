# 图 3：检出位点 support 的 ECDF（新 / 旧各一张；新图四套引擎）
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

grab <- function(f, tag) {
  m <- read_mat(f)
  v <- unlist(m[, -1], use.names = FALSE)
  data.table(support = v[v > 0], set = tag)
}

dn <- rbind(
  grab(file.path(DATA, "new", "CE2", "support_matrix.tsv"), "CIRCexplorer2"),
  grab(file.path(DATA, "new", "CF",  "support_matrix.tsv"), "CircleFinder"),
  grab(file.path(DATA, "new", "FC",  "support_matrix.tsv"), "find_circ"),
  grab(file.path(DATA, "new", "DB",  "support_matrix.tsv"), "eccDatabase (sum)"))
dn[, set := factor(set, levels = c("CIRCexplorer2","CircleFinder","find_circ","eccDatabase (sum)"))]
p_new <- ggplot(dn, aes(support + 1, colour = set)) +
  stat_ecdf(linewidth = 0.5, geom = "step") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_colour_manual(values = c("#4DBBD5","#00A087","#3C5488","#DC0000"), name = NULL) +
  labs(x = "Support reads per detected locus (+1, log10)", y = "Cumulative fraction") +
  theme_d(legend_pos = "bottom") +
  guides(colour = guide_legend(ncol = 2))
save3(p_new, "summary_support_ecdf", "summary", w = 102, h = 95)

do <- rbind(
  grab(file.path(DATA, "old", "matrices", "CircleMap", "support_matrix.tsv"), "CircleMap"),
  grab(file.path(DATA, "old", "matrices", "CircleFinder", "support_matrix.tsv"), "CircleFinder"))
do[, set := factor(set, levels = c("CircleMap","CircleFinder"))]
p_old <- ggplot(do, aes(support + 1, colour = set)) +
  stat_ecdf(linewidth = 0.55, geom = "step") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_colour_manual(values = c("#E64B35", "#00A087"), name = NULL) +
  labs(x = "Support reads per detected locus (+1, log10)", y = "Cumulative fraction") +
  theme_d(legend_pos = "bottom")
save3(p_old, "summary_support_ecdf", "old/summary", w = 96, h = 94)
