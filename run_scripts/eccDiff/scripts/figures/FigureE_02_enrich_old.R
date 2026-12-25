# 02：旧位点 org.Osativa.eg.db GO 与 gProfiler top 条目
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
suppressPackageStartupMessages({ library(GO.db); library(AnnotationDbi) })

OLD <- file.path(RES, "enrichment", "old")
ROOT_GO <- c("GO:0008150", "GO:0003674", "GO:0005575")

# ---- orgdb ----
files <- c("orgdb_GO_Leaf_drought_up.tsv", "orgdb_GO_Leaf_drought_down.tsv",
           "orgdb_GO_Root_drought_up.tsv", "orgdb_GO_Root_drought_down.tsv")
d <- rbindlist(lapply(files, function(f) {
  x <- fread(file.path(OLD, f)); x[, set := sub("^orgdb_GO_|\\.tsv$", "", f)]; x
}))
d <- d[FDR < 0.05 & !GO %in% ROOT_GO]
top <- d[order(FDR), head(.SD, 5), by = set]
go <- suppressMessages(AnnotationDbi::select(GO.db, keys = unique(top$GO),
                                            columns = "TERM", keytype = "GOID"))
top <- merge(top, as.data.table(go)[, .(GO = GOID, Term = TERM)], by = "GO", all.x = TRUE)
top[, lab := paste0(set, " | ", substr(Term, 1, 36))]
top[, lab := factor(lab, levels = unique(top[order(set, FDR), lab]))]
p <- ggplot(top, aes(-log10(FDR), lab, fill = set)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  scale_fill_manual(values = c("#E64B35","#4DBBD5","#00A087","#3C5488")) +
  labs(x = "-log10 FDR", y = NULL) +
  theme_d() + theme(axis.text.y = element_text(size = 6))
save3(p, "enrich_orgdb_top", "old/enrichment", w = 130, h = 95)

# ---- gProfiler ----
files <- c("gProfiler_Leaf_dt4_vs_ct_up.tsv", "gProfiler_Leaf_dt4_vs_ct_down.tsv",
           "gProfiler_Root_dt4_vs_ct_up.tsv", "gProfiler_Root_dt4_vs_ct_down.tsv")
g <- rbindlist(lapply(files, function(f) {
  x <- fread(file.path(OLD, f))
  x[, set := sub("^gProfiler_|\\.tsv$", "", f)]
  x[, score := -log10(p_value)]
  x
}))
gt <- g[order(p_value), head(.SD, 4), by = set]
gt[, lab := paste0(set, " | ", substr(term_name, 1, 34))]
gt[, lab := factor(lab, levels = unique(gt[order(set, p_value), lab]))]
p2 <- ggplot(gt, aes(score, lab, fill = source)) +
  geom_col(width = 0.62) +
  scale_fill_manual(values = ncs_pal(length(unique(gt$source)), "npg"), name = "source") +
  labs(x = "-log10 P", y = NULL) +
  theme_d() + theme(axis.text.y = element_text(size = 6))
save3(p2, "enrich_gprofiler_top", "old/enrichment", w = 130, h = 90)
