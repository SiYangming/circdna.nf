# 11_enrich_orgdb.R
# org.Osativa.eg.db 超几何 GO 富集（背景 = 新库全部位点基因）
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

gs <- fread(file.path(ENR, "gene_sets.tsv"))
bg <- fread(file.path(ENR, "background_genes.tsv"))$gene

cat("[11] mapping background GO ...\n")
mp <- suppressMessages(AnnotationDbi::select(
  org.Osativa.eg.db, keys = bg, columns = "GOALL", keytype = "RAP"))
mp <- as.data.table(mp)
mp <- mp[!is.na(GOALL) & GOALL != "" & !is.na(RAP)]
go2gene <- split(mp$RAP, mp$GOALL)
gene2go <- split(mp$GOALL, mp$RAP)
go_ont <- as.data.table(suppressMessages(AnnotationDbi::select(
  GO.db, keys = unique(mp$GOALL), columns = "ONTOLOGY", keytype = "GOID")))
go_ont <- unique(go_ont[!is.na(ONTOLOGY), .(GOALL = GOID, ONTOLOGY)])
N <- uniqueN(mp$RAP)
cat(sprintf("[11] background genes with GO = %d, GO terms = %d\n", N, length(go2gene)))

ROOT <- c("GO:0008150", "GO:0003674", "GO:0005575")

run_set <- function(set_name, qgenes) {
  # 仅保留在背景基因（有 GO 注释）里出现的 query 基因
  q <- intersect(unique(qgenes), unique(mp$RAP))
  M <- length(q)
  if (M < 3) return(NULL)
  sub <- unlist(gene2go[q], use.names = FALSE)
  if (length(sub) == 0) return(NULL)
  hits <- as.data.table(table(sub))
  setnames(hits, c("GO", "n_hit"))
  hits[, n_hit := as.integer(n_hit)]
  hits[, n_background := lengths(go2gene[GO])]
  hits[, p_value := suppressWarnings(
    phyper(n_hit - 1, n_background, N - n_background, M, lower.tail = FALSE))]
  hits[n_background >= N, p_value := NA_real_]
  hits[, FDR := p.adjust(p_value, "BH")]
  hits <- merge(hits, go_ont, by.x = "GO", by.y = "GOALL", all.x = TRUE)
  hits[, `:=`(set = set_name, n_query = M)]
  hits[, filtered := GO %in% ROOT | n_background > 0.9 * N]
  # 显著性：默认用名义 p<0.05（FDR 保留作参考）
  hits[, sig := !is.na(p_value) & p_value < 0.05 & !filtered]
  hits[, sig_fdr := !is.na(FDR) & FDR < 0.05 & !filtered]
  setorder(hits, p_value)
  fwrite(hits, file.path(OUT, sprintf("orgdb_GO_%s.tsv", set_name)), sep = "\t")
  cat(sprintf("  %-12s genes=%d terms=%d sig(p<0.05)=%d sig(FDR<0.05)=%d\n",
              set_name, M, nrow(hits), hits[sig == TRUE, .N], hits[sig_fdr == TRUE, .N]))
  data.table(set = set_name, n_query = M, n_terms = nrow(hits),
             n_sig_p05 = hits[sig == TRUE, .N], n_sig_fdr05 = hits[sig_fdr == TRUE, .N])
}

sm <- rbindlist(lapply(setdiff(unique(gs$set), "all"),
                       function(s) run_set(s, gs[set == s, gene_id])))
fwrite(sm, file.path(OUT, "orgdb_GO_summary.tsv"), sep = "\t")
cat("[11] 显著性口径：名义 p<0.05（FDR 仅作参考）\n")
print(sm)
cat("[11] DONE ->", OUT, "\n")
