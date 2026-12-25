# 图 6：旧 CircleMap 881 区域在新 eccDatabase 中的映射与多引擎支持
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

m <- read_tab(RES, "summary", "cm881_to_db_map.tsv")
cm_n <- nrow(read_tab(DATA, "old", "differential", "CircleMap_Leaf_drought.tsv"))
d <- data.table(
  class = c("not mapped", "mapped, 1 engine", "mapped, 2 engines", "mapped, 3 engines"),
  n = c(cm_n - nrow(m),
        sum(m$n_engines == 1), sum(m$n_engines == 2), sum(m$n_engines == 3)))
d[, class := factor(class, levels = class)]
d[, pct := 100 * n / sum(n)]

p <- ggplot(d, aes(class, n, fill = class)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%d (%.1f%%)", n, pct)), vjust = -0.35,
            size = 2.1, family = FONT) +
  scale_fill_manual(values = c("#B7B7B7", COL$ctrl, COL$acc, COL$up)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Old CircleMap regions (n = 881)") +
  theme_d(x_angle = 25)

save3(p, "compare_cm_to_db_support", "comparison", w = 100, h = 82)
