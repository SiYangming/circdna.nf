# 10_build_gene_sets.R
# 由 locus_genes.tsv 与新位点差异状态构建基因集与背景
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR  <- file.path(RES, "enrichment")
dir.create(ENR, showWarnings = FALSE, recursive = TRUE)

lg <- fread(file.path(ENR, "locus_genes.tsv"))
rt <- fread(file.path(DATA, "new", "DB", "region_table.tsv"))
lf <- fread(file.path(RES, "differential", "new_DB_Leaf_drought.tsv"))
rf <- fread(file.path(RES, "differential", "new_DB_Root_drought.tsv"))
cm <- fread(file.path(RES, "summary", "cm881_to_db_map.tsv"))

rap_genes <- function(x) {
  g <- unlist(strsplit(x, ";", fixed = TRUE), use.names = FALSE)
  unique(g[grepl("^Os[0-9]{2}g[0-9]{7}$", g)])
}

# 位点 -> 基因
lg[, genes := lapply(gene_ids, rap_genes)]
lg[, n_rap := lengths(genes)]

sets <- list(
  all          = lg$locus_id,
  core         = rt[n_engines >= 2 & organelle == "nuclear", region_id],
  CE2          = rt[organelle == "nuclear" & grepl("CE2", engines), region_id],
  CF           = rt[organelle == "nuclear" & grepl("CF",  engines), region_id],
  FC           = rt[organelle == "nuclear" & grepl("FC",  engines), region_id],
  Leaf_Induced = lf[status == "Induced", region_id],
  Leaf_Lost    = lf[status == "Lost", region_id],
  Leaf_Shared  = lf[status == "Shared", region_id],
  Root_Induced = rf[status == "Induced", region_id],
  Root_Lost    = rf[status == "Lost", region_id],
  Root_Shared  = rf[status == "Shared", region_id]
)

gs <- rbindlist(lapply(names(sets), function(s) {
  ids <- intersect(sets[[s]], lg$locus_id)
  z <- lg[locus_id %in% ids, .(set = s, locus_id, gene_id = genes)]
  z[, .(gene_id = unlist(gene_id, use.names = FALSE)), by = .(set, locus_id)]
}))
gs <- unique(gs[!is.na(gene_id) & gene_id != ""])
fwrite(gs, file.path(ENR, "gene_sets.tsv"), sep = "\t")

bg <- sort(unique(gs[set == "all", gene_id]))
fwrite(data.table(gene = bg), file.path(ENR, "background_genes.tsv"), sep = "\t")

sm <- rbindlist(lapply(names(sets), function(s) {
  ids <- intersect(sets[[s]], lg$locus_id)
  data.table(set = s, n_loci = length(ids),
             n_genes = length(unique(gs[set == s, gene_id])))
}))
fwrite(sm, file.path(ENR, "set_summary.tsv"), sep = "\t")
print(sm)
cat(sprintf("[10] background genes = %d\n", length(bg)))
