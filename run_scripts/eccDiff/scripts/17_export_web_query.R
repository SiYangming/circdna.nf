# 17_export_web_query.R
# 本机无法联网调用 g:Profiler 时，导出网页版可直接粘贴/上传的 query 与 background
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR  <- file.path(RES, "enrichment")
OUT  <- file.path(ENR, "web_query")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

gs <- fread(file.path(ENR, "gene_sets.tsv"))
bg <- fread(file.path(ENR, "background_genes.tsv"))$gene
writeLines(sort(bg), file.path(OUT, "background_genes.txt"))

sets <- setdiff(unique(gs$set), "all")
sm <- list()
mq <- character()
for (s in sets) {
  g <- sort(unique(gs[set == s, gene_id]))
  writeLines(g, file.path(OUT, sprintf("query_%s.txt", s)))
  mq <- c(mq, paste0(">", s), g)
  sm[[s]] <- data.table(set = s, n_loci = uniqueN(gs[set == s, locus_id]), n_genes = length(g),
                        file = sprintf("query_%s.txt", s))
}
writeLines(mq, file.path(OUT, "query_all_multiquery.txt"))
sm <- rbindlist(sm)
fwrite(sm, file.path(OUT, "query_summary.tsv"), sep = "\t")
# 位点→基因明细（差异位点的基因是否保留：是，见本表）
fwrite(gs[set != "all"], file.path(OUT, "de_loci_genes.tsv"), sep = "\t")
print(sm[, .(set, n_loci, n_genes, file)])

readme <- c(
  "# GO 富集网页查询包（可直接上传）",
  "",
  "本机与 lab65 均无法访问 biit.cs.ut.ee（HTTP/HTTPS 超时），因此导出此目录供网页端手动上传。",
  "",
  "## 文件",
  sprintf("- `background_genes.txt`：背景基因（%s 个 RAP-MSU ID，一行一个；即有注释且进入基因宇宙的基因）",
          format(length(bg), big.mark = ",")),
  "- `query_<set>.txt`：单个集合的基因列表（一行一个 RAP-MSU ID）",
  "- `query_all_multiquery.txt`：多 query 格式（`>set` 开头），可一次粘贴/上传全部集合",
  "- `query_summary.tsv`：每个集合的基因数与文件名",
  "",
  "## g:Profiler 网页操作",
  "1. 打开 https://biit.cs.ut.ee/gprofiler/gost",
  "2. Organism 选 `Oryza sativa (osativa)`",
  "3. Query：粘贴 `query_<set>.txt`；跑全部集合时选 `Multiple queries` 并粘贴 `query_all_multiquery.txt`",
  "4. `Advanced parameters` → `Custom background` → 上传 `background_genes.txt`",
  "5. Sources 勾选 GO BP/MF/CC（可选 KEGG、Reactome、WikiPathways）",
  "6. 阈值方法选 `g:SCS`，user threshold 0.05",
  "7. Export → CSV",
  "",
  "## agriGO v2 网页操作",
  "1. 打开 http://systemsbiology.cau.edu.cn/agriGOv2/",
  "2. Species 选 `Oryza sativa`（对应 RAP-DB / MSU locus ID）",
  "3. 上传 `query_<set>.txt`，背景选 `Custom background` 上传 `background_genes.txt`",
  "4. 选 GO 分类与 FDR<0.05，导出结果表",
  "",
  "## 回填本地",
  "把下载的 CSV 命名为 `gprofiler2_<set>.tsv` 放入 `data/enrich/gprofiler/`，",
  "后续脚本可直接读取；或在能联网的机器上运行 `scripts/12_enrich_gprofiler.R`。"
)
writeLines(readme, file.path(OUT, "README.md"))

print(sm)
cat(sprintf("[17] background=%d, sets=%d -> %s\n", length(bg), length(sets), OUT))
