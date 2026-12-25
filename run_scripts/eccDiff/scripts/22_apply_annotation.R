# 23_apply_annotation.R
# 用 eccAnnotation 最新 HOMER 注释（按重叠映射）更新 locus_genes
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
ENR <- file.path(RES, "enrichment")
ARC <- file.path(ENR, "_archive"); dir.create(ARC, showWarnings = FALSE, recursive = TRUE)

old <- fread(file.path(ENR, "locus_genes.tsv"))
if (!file.exists(file.path(ARC, "locus_genes_before_eccAnnotation_20261213.tsv.gz"))) {
  fwrite(old, file.path(ARC, "locus_genes_before_eccAnnotation_20261213.tsv.gz"), sep = "\t")
}

ann <- fread(file.path(ENR, "locus_annotation_new.tsv"))
ann[, `:=`(start = as.integer(start), end = as.integer(end))]
ann <- ann[!is.na(start) & !is.na(end)]
ann[, mid := (start + end) %/% 2L]
setnames(ann, "genes", "gene_ids")

rt <- old[, .(locus_id, chrom = sub(":.*$", "", locus_id),
              start = as.integer(sub("^[^:]*:", "", sub("-.*$", "", locus_id))),
              end = as.integer(sub(".*-", "", locus_id)))]
rt[, mid := (start + end) %/% 2L]

ann2 <- ann[, .(chrom, mid, start, end, gene_ids, n_genes, detail_main,
                min_tss_dist, repeat_hit, gene_types, description)]
setkey(ann2, chrom, mid)
setkey(rt, chrom, mid)
m <- ann2[rt, roll = "nearest", mult = "first"]
m[, locus_id := rt$locus_id]

d <- merge(old[, .(locus_id, size, exon_bp, promoter_bp, repeat_bp, repeat_classes)],
           m[, .(locus_id, gene_ids, detail_main, min_tss_dist, repeat_hit, gene_types, description)],
           by = "locus_id", all.x = TRUE)
d[, n_genes := fifelse(is.na(gene_ids), 0L,
                       lengths(strsplit(gene_ids, ";", fixed = TRUE)))]
d[is.na(gene_ids), gene_ids := ""]
d[, detail_cat := fcase(
  is.na(detail_main), "Unmapped",
  grepl("^Promoter", detail_main, ignore.case = TRUE), "Promoter",
  grepl("exon", detail_main, ignore.case = TRUE), "Exon",
  grepl("intron", detail_main, ignore.case = TRUE), "Intron",
  grepl("UTR", detail_main, ignore.case = TRUE), "UTR",
  grepl("Intergenic", detail_main, ignore.case = TRUE), "Intergenic",
  default = "Other")]
fwrite(d, file.path(ENR, "locus_genes.tsv"), sep = "\t")

cat(sprintf("[23] loci=%d, mapped=%d (%.1f%%), with gene=%d, unique genes=%d\n",
            nrow(d), sum(!is.na(d$detail_main)), 100 * mean(!is.na(d$detail_main)),
            sum(d$n_genes > 0), length(unique(unlist(strsplit(d[gene_ids != "", gene_ids], ";", fixed = TRUE))))))
print(d[!is.na(detail_main), .N, by = detail_main][order(-N)][1:6])
