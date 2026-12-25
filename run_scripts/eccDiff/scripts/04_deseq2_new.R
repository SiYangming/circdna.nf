#!/usr/bin/env Rscript
# 03_deseq2_new.R —— 在 lab65 R 环境运行
# 与旧 08_deseq2.R 相同的模型与过滤，只是把输入换成 eccDatabase support。
# 用法: Rscript 03_deseq2_new.R <engine_dir> <prefix> <out_dir>
suppressMessages(library(DESeq2))

a <- commandArgs(trailingOnly = TRUE)
eng_dir <- a[1]; prefix <- a[2]; out_dir <- a[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sup <- read.delim(file.path(eng_dir, "support_matrix.tsv"),
                  row.names = 1, check.names = FALSE)
rt  <- read.delim(file.path(eng_dir, "region_table.tsv"), check.names = FALSE)

keep <- rt$organelle == "nuclear" & rt$size <= 1e6
counts <- round(sup[rt$region_id[keep], , drop = FALSE])
counts <- counts[rowSums(counts) > 0, , drop = FALSE]
cat(prefix, "regions:", nrow(counts), "\n")

samples <- colnames(counts)
coldata <- data.frame(
  sample = samples,
  tissue = ifelse(grepl("_L", samples), "Leaf", "Root"),
  condition = ifelse(grepl("^ct", samples), "CT", "DT4"),
  row.names = samples
)
coldata$group <- factor(paste0(coldata$tissue, "_", coldata$condition))
coldata$tissue <- factor(coldata$tissue, levels = c("Leaf", "Root"))
coldata$condition <- factor(coldata$condition, levels = c("CT", "DT4"))

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- estimateDispersions(dds)
dds <- nbinomWaldTest(dds)

contrasts <- list(
  Leaf_drought     = c("group", "Leaf_DT4", "Leaf_CT"),
  Root_drought     = c("group", "Root_DT4", "Root_CT"),
  CT_Leaf_vs_Root  = c("group", "Leaf_CT", "Root_CT"),
  DT4_Leaf_vs_Root = c("group", "Leaf_DT4", "Root_DT4")
)
for (nm in names(contrasts)) {
  res <- as.data.frame(results(dds, contrast = contrasts[[nm]], alpha = 0.05))
  res$region_id <- rownames(res)
  res <- res[order(res$pvalue), ]
  write.table(res, file.path(out_dir, paste0(prefix, "_", nm, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat(nm, "padj<0.05 =", sum(res$padj < 0.05, na.rm = TRUE), "\n")
}

dds_full <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                                   design = ~ tissue + condition + tissue:condition)
dds_full <- estimateSizeFactors(dds_full, type = "poscounts")
dds_full <- DESeq(dds_full, test = "LRT", reduced = ~ tissue + condition)
res_int <- as.data.frame(results(dds_full, alpha = 0.05))
res_int$region_id <- rownames(res_int)
res_int <- res_int[order(res_int$pvalue), ]
write.table(res_int, file.path(out_dir, paste0(prefix, "_interaction_LRT.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("interaction padj<0.05 =", sum(res_int$padj < 0.05, na.rm = TRUE), "\n")

nc <- as.data.frame(counts(dds, normalized = TRUE))
nc$region_id <- rownames(nc)
write.table(nc, file.path(out_dir, paste0(prefix, "_normalized_counts.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE", prefix, "\n")
