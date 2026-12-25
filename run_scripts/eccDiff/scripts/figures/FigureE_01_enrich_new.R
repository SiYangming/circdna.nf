# 01：DB 去重位点上调/下调的 org.Osativa.eg.db GO 富集（名义 p<0.05）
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

sets <- c("Leaf_up", "Leaf_down", "Root_up", "Root_down")
files <- file.path(RES, "enrichment", "orgdb", sprintf("orgdb_GO_%s.tsv", sets))
d <- rbindlist(lapply(files, fread))
d <- d[sig == TRUE]                        # 名义 p<0.05 且未过滤
ns <- d[, .N, by = set]; nmap <- setNames(ns$N, ns$set)
top <- d[order(p_value), head(.SD, 5), by = set]
top[, xval := -log10(p_value)]
top[, dir := fifelse(grepl("_up$", set), "up", "down")]
top[, tissue := sub("_.*$", "", set)]
top[, dir := factor(dir, levels = c("up", "down"), labels = c("up (DT4 > CT)", "down (DT4 < CT)"))]
top[, tissue := factor(tissue, levels = c("Leaf", "Root"))]

go <- suppressMessages(AnnotationDbi::select(GO.db, keys = unique(top$GO),
                                            columns = "TERM", keytype = "GOID"))
top <- merge(top, as.data.table(go)[, .(GO = GOID, Term = TERM)], by = "GO", all.x = TRUE)
top <- top[!is.na(Term)]
top[, lab := paste0(set, " (n=", nmap[set], ") | ", substr(Term, 1, 38))]
top <- top[order(set, xval)]               # 每个 facet 内从短到长（最长在顶部）
top[, lab := factor(lab, levels = unique(lab))]
top[, onto := factor(ONTOLOGY, levels = c("BP","MF","CC"))]

p <- ggplot(top, aes(xval, lab, fill = onto)) +
  geom_col(width = 0.62) +
  facet_grid(dir ~ tissue, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(BP = COL$treat, MF = COL$ctrl, CC = COL$acc), name = "GO") +
  labs(x = "-log10 nominal P", y = NULL,
       subtitle = "Nominal P<0.05; n = significant terms per set") +
  theme_d() + theme(axis.text.y = element_text(size = 5.6))

save3(p, "enrich_orgdb_top", "enrichment", w = 150, h = 145)
