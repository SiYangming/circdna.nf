# 图 8：差异状态构成（新 / 旧各一张）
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

mk_plot <- function(leaf, root, tag) {
  d <- rbind(
    data.table(tissue = "Leaf", status = leaf$status),
    data.table(tissue = "Root", status = root$status))
  d <- d[, .N, by = .(tissue, status)]
  d[, status := factor(status, levels = STATUS_LEVELS)]
  d[, tissue := factor(tissue, levels = c("Leaf","Root"))]
  ggplot(d, aes(tissue, N, fill = status)) +
    geom_col(width = 0.55, position = position_fill()) +
    geom_text(aes(label = ifelse(N > 0, N, "")), position = position_fill(vjust = 0.5),
              size = 2.0, family = FONT, colour = "white") +
    scale_fill_manual(values = STATUS_COL, name = "status") +
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Proportion of loci") +
    theme_d()
}

# 新：全部核基因组位点
nb_leaf <- read_tab(RES, "differential", "new_DB_Leaf_drought.tsv")
nb_root <- read_tab(RES, "differential", "new_DB_Root_drought.tsv")
save3(mk_plot(nb_leaf, nb_root, "new"),
      "diff_status_composition", "differential", w = 92, h = 88)

# 旧 CircleMap 版本已随 figures/old 移除
