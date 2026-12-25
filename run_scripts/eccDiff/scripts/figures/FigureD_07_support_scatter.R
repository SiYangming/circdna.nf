# 图 7：CircleFinder 旧/新 support 逐位点一致性（同源数据应落在对角线上）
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

o <- read_mat(file.path(DATA, "old", "matrices", "CircleFinder", "support_matrix.tsv"))
n <- read_mat(file.path(DATA, "new", "CF", "support_matrix.tsv"))
m <- merge(o, n, by = "region_id", suffixes = c(".old", ".new"))
long <- rbindlist(lapply(SAMPLES, function(s) data.table(
  old = m[[paste0(s, ".old")]], new = m[[paste0(s, ".new")]], sample = s)))
long <- long[old > 0 | new > 0]
rho <- cor(long$old, long$new, method = "spearman")
lab <- sprintf("n = %s cells\nSpearman rho = %.4f", format(nrow(long), big.mark = ","), rho)

p <- ggplot(long, aes(old + 1, new + 1)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed",
              colour = "grey50") +
  geom_point(size = 0.5, alpha = 0.25, colour = COL$acc, stroke = 0) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Old CircleFinder support (+1)", y = "New eccDatabase support (+1)",
       subtitle = lab) +
  theme_d()

save3(p, "compare_support_scatter", "comparison", w = 95, h = 88)
