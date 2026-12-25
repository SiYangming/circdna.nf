# 12_enrich_gprofiler.R
# gprofiler2 富集（organism=osativa，自定义背景 = 新库全部位点基因）
suppressPackageStartupMessages({ library(data.table); library(gprofiler2) })

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR  <- file.path(RES, "enrichment")
OUT  <- file.path(ENR, "gprofiler")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

gs <- fread(file.path(ENR, "gene_sets.tsv"))
bg <- fread(file.path(ENR, "background_genes.tsv"))$gene

status <- list()
for (s in setdiff(unique(gs$set), "all")) {
  q <- unique(gs[set == s, gene_id])
  cat(sprintf("[12] %-12s genes=%d\n", s, length(q)))
  if (length(q) > 8000) {
    status[[s]] <- data.table(set = s, n_genes = length(q),
                              status = "skipped_size_gt8000")
    cat("      skipped: query > 8000 genes (gprofiler2 limit)\n")
    next
  }
  ok <- tryCatch({
    res <- gost(query = q, organism = "osativa", custom_bg = bg,
                sources = c("GO:BP","GO:MF","GO:CC","KEGG","REAC","WP"),
                correction_method = "g_SCS", user_threshold = 0.05,
                evcodes = FALSE)
    if (is.null(res) || is.null(res$result) || nrow(res$result) == 0) {
      status[[s]] <- data.table(set = s, n_genes = length(q), status = "no_significant")
      next
    }
    r <- as.data.table(res$result)
    r[, set := s]
    fwrite(r, file.path(OUT, sprintf("gprofiler2_%s.tsv", s)), sep = "\t")
    status[[s]] <- data.table(set = s, n_genes = length(q),
                              status = "ok", n_terms = nrow(r))
    cat(sprintf("      terms=%d sources=%s\n", nrow(r),
                paste(unique(r$source), collapse = ",")))
    TRUE
  }, error = function(e) {
    status[[s]] <<- data.table(set = s, n_genes = length(q),
                               status = paste0("error: ", conditionMessage(e)))
    cat("      FAILED:", conditionMessage(e), "\n")
    FALSE
  })
}
st <- rbindlist(status, fill = TRUE)
fwrite(st, file.path(ENR, "gprofiler2_status.tsv"), sep = "\t")
print(st)
cat("[12] DONE ->", OUT, "\n")
