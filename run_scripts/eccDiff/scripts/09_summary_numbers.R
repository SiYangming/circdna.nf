# 06_summary_numbers.R —— 汇总写入 eccDiff.md 的关键数字
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
CC <- file.path(RES, "summary")
OUT <- file.path(CC, "summary_numbers.txt")

sink(OUT)
cat("=== eccDiff 关键数字 ===\n")
ov <- fread(file.path(CC, "region_overlap.tsv"))
for (i in seq_len(nrow(ov)))
  cat(sprintf("region_overlap %-3s old=%d new=%d shared=%d old_only=%d new_only=%d\n",
              ov$engine[i], ov$old_n[i], ov$new_n[i], ov$shared[i],
              ov$old_only[i], ov$new_only[i]))

sc <- fread(file.path(CC, "support_concordance.tsv"))
cat(sprintf("support_concordance CF identical_cells=%d/%d (all samples), Spearman=%.4f\n",
            sum(sc[engine == "CF", identical_cells]), sum(sc[engine == "CF", n]),
            min(sc[engine == "CF", spearman])))
cat(sprintf("support_concordance CE2 old support sum=%d\n",
            sum(fread(file.path(DATA, "old","matrices","CIRCexplorer2","support_matrix.tsv"))[, -1])))

sb <- fread(file.path(CC, "support_by_sample.tsv"))
cat("support totals (engine/source):\n")
print(dcast(sb[, .(sum = sum(sum_support)), by = .(engine, source)],
            engine ~ source, value.var = "sum"))

dj <- fread(file.path(CC, "de_counts.tsv"))
cat("\nDE counts (padj<0.05):\n")
print(dj[, .(source, engine, tissue, up, down, n_tested)])

fc <- fread(file.path(CC, "deseq2_log2fc_concordance.tsv"))
if (nrow(fc)) {
  cat("\nlog2FC concordance (old CM vs new):\n")
  print(fc)
}

cm <- fread(file.path(CC, "cm881_to_db_map.tsv"))
cat(sprintf("\nCM 881 mapping: mapped=%d, 1 engine=%d, 2 engines=%d, 3 engines=%d\n",
            nrow(cm), sum(cm$n_engines == 1), sum(cm$n_engines == 2), sum(cm$n_engines == 3)))

st <- fread(file.path(CC, "cm_vs_db_status_composition.tsv"))
cat("\nstatus composition (CM 881 mapped vs new DB):\n")
print(dcast(st, source + tissue ~ status, value.var = "n", fill = 0L))
sink()
cat(readLines(OUT), sep = "\n")
