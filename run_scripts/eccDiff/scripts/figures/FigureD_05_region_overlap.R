# 图 5：旧/新位点集合重叠 + CircleMap 881 → DB 映射率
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

ov <- read_tab(RES, "summary", "region_overlap.tsv")
long <- melt(ov, id.vars = "engine",
             measure.vars = c("shared","old_only","new_only"),
             variable.name = "category", value.name = "n")

# CircleMap 881 -> DB
cm_map <- read_tab(RES, "summary", "cm881_to_db_map.tsv")
cm_n <- nrow(read_tab(DATA, "old", "differential", "CircleMap_Leaf_drought.tsv"))
cm_tab <- data.table(
  engine = "CM>DB",
  category = c("shared","old_only"),
  n = c(nrow(cm_map), cm_n - nrow(cm_map)))
d <- rbind(long, cm_tab)
d[, category := factor(category, levels = c("shared","old_only","new_only"),
                       labels = c("shared","old only","new only"))]
d[, engine := factor(engine, levels = c("CM>DB","CE2","CF"))]

d <- d[n > 0]
p <- ggplot(d, aes(engine, n, fill = category)) +
  geom_col(width = 0.62, position = position_dodge(width = 0.7)) +
  geom_text(aes(label = format(n, big.mark = ",")),
            position = position_dodge(width = 0.7), vjust = -0.35,
            size = 1.9, family = FONT) +
  scale_y_log10(labels = label_number(scale_cut = cut_short_scale()),
                expand = expansion(mult = c(0.02, 0.18))) +
  scale_fill_manual(values = c(shared = COL$acc, `old only` = COL$treat,
                               `new only` = COL$ctrl), name = NULL) +
  labs(x = NULL, y = "Loci (log10)",
       subtitle = "CIRCexplorer2 and CircleFinder: 100% identical locus sets (old-only = new-only = 0)") +
  theme_d()

save3(p, "compare_region_overlap", "comparison", w = 96, h = 86)
