# 24_enrich_de_direction.R —— DB 去重位点的上调/下调富集（org.Osativa.eg.db 超几何）
suppressPackageStartupMessages({
  library(data.table)
  library(org.Osativa.eg.db)
  library(GO.db)
  library(AnnotationDbi)
})

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR  <- file.path(RES, "enrichment")
OUT  <- file.path(ENR, "orgdb")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 1) 构建 DB 位点上下调基因集 ----
lg <- fread(file.path(ENR, "locus_genes.tsv"), select = c("locus_id", "gene_ids"))
sets <- list()
for (tissue in c("Leaf", "Root")) {
  d <- fread(file.path(RES, "differential", "deseq2_new", sprintf("DB_%s_drought.tsv", tissue)))
  s <- d[!is.na(padj) & padj < 0.05]
  for (dir in c("up", "down")) {
    ids <- s[if (dir == "up") log2FoldChange > 0 else log2FoldChange < 0, region_id]
    g <- lg[locus_id %in% ids]
    genes <- unique(unlist(strsplit(g$gene_ids, "[,;]")))
    genes <- genes[!is.na(genes) & genes != ""]
    nm <- paste0(tissue, "_", dir)
    sets[[nm]] <- genes
    cat(sprintf("  set %-12s loci=%d genes=%d\n", nm, length(ids), length(genes)))
  }
}
gs <- rbindlist(lapply(names(sets), function(s) data.table(set = s, gene_id = sets[[s]])))
fwrite(gs, file.path(ENR, "gene_sets_de_direction.tsv"), sep = "\t")

# ---- 2) 富集（背景同 11）----
bg <- fread(file.path(ENR, "background_genes.tsv"))$gene
mp <- as.data.table(suppressMessages(AnnotationDbi::select(
  org.Osativa.eg.db, keys = bg, columns = "GOALL", keytype = "RAP")))
mp <- mp[!is.na(GOALL) & GOALL != "" & !is.na(RAP)]
go2gene <- split(mp$RAP, mp$GOALL)
gene2go <- split(mp$GOALL, mp$RAP)
go_ont <- unique(as.data.table(suppressMessages(AnnotationDbi::select(
  GO.db, keys = unique(mp$GOALL), columns = "ONTOLOGY", keytype = "GOID")))[
    !is.na(ONTOLOGY), .(GOALL = GOID, ONTOLOGY)])
N <- uniqueN(mp$RAP)
ROOT_GO <- c("GO:0008150", "GO:0003674", "GO:0005575")

run_set <- function(set_name, qgenes) {
  q <- intersect(unique(qgenes), unique(mp$RAP))
  M <- length(q)
  if (M < 3) return(NULL)
  sub <- unlist(gene2go[q], use.names = FALSE)
  if (length(sub) == 0) return(NULL)
  hits <- as.data.table(table(sub)); setnames(hits, c("GO", "n_hit"))
  hits[, n_hit := as.integer(n_hit)]
  hits[, n_background := lengths(go2gene[GO])]
  hits[, p_value := suppressWarnings(
    phyper(n_hit - 1, n_background, N - n_background, M, lower.tail = FALSE))]
  hits[n_background >= N, p_value := NA_real_]
  hits[, FDR := p.adjust(p_value, "BH")]
  hits <- merge(hits, go_ont, by.x = "GO", by.y = "GOALL", all.x = TRUE)
  hits[, `:=`(set = set_name, n_query = M)]
  hits[, filtered := GO %in% ROOT_GO | n_background > 0.9 * N]
  hits[, sig := !is.na(p_value) & p_value < 0.05 & !filtered]
  hits[, sig_fdr := !is.na(FDR) & FDR < 0.05 & !filtered]
  setorder(hits, p_value)
  fwrite(hits, file.path(OUT, sprintf("orgdb_GO_%s.tsv", set_name)), sep = "\t")
  cat(sprintf("  %-12s genes=%d terms=%d sig(p<0.05)=%d\n",
              set_name, M, nrow(hits), hits[sig == TRUE, .N]))
  data.table(set = set_name, n_query = M, n_terms = nrow(hits),
             n_sig_p05 = hits[sig == TRUE, .N], n_sig_fdr05 = hits[sig_fdr == TRUE, .N])
}

sm <- rbindlist(lapply(names(sets), function(s) run_set(s, sets[[s]])))
fwrite(sm, file.path(OUT, "orgdb_GO_summary_de.tsv"), sep = "\t")
print(sm)
cat("[24] DONE\n")
