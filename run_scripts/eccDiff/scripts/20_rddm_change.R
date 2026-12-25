# 21_rddm_change.R
# 24 nt siRNA 变化 × CHH/CHG/CpG DMR 变化（位点级，叶/根分别）
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
source(local({
  .ec_theme <- c(file.path(HERE, "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
EPI <- file.path(RES, "epigenome")
OUT <- file.path(RES, "layers", "rddm_change.tsv")

rd <- function(f) fread(cmd = paste("gzip -dc", shQuote(f)))
sir <- rd(file.path(EPI, "epi_sirna.tsv.gz"))
setnames(sir, c("feature","locus_id","n_cluster","n_mirna",
                "con_206_R","con_206_Y","con_HZ_R","con_HZ_Y",
                "DT4_206_R","DT4_206_Y","DT4_HZ_R","DT4_HZ_Y"))
dmr <- rd(file.path(EPI, "epi_dmr.tsv.gz"))
setnames(dmr, c("feature","locus_id","n","sig_n","sum_diff","min_q"))
dmr[, mean_diff := sum_diff / pmax(n, 1)]

# siRNA log2FC(DT4/con)，按 基因型×组织
sir[, `:=`(
  lfc_206_R = log2((DT4_206_R + 1) / (con_206_R + 1)),
  lfc_206_Y = log2((DT4_206_Y + 1) / (con_206_Y + 1)),
  lfc_HZ_R  = log2((DT4_HZ_R  + 1) / (con_HZ_R  + 1)),
  lfc_HZ_Y  = log2((DT4_HZ_Y  + 1) / (con_HZ_Y  + 1)))]

res <- rbindlist(lapply(c("CHH","CHG","CpG"), function(ctx) {
  z <- dmr[grepl(ctx, feature)]
  z <- z[, .(locus_id = locus_id,
             gt = sub("^dmr_([^_]+)_.*$", "\\1", feature),
             tis = sub("^dmr_[^_]+_([RY])_.*$", "\\1", feature),
             dmr_diff = mean_diff, sig_n)]
  z[, key := paste(gt, tis, sep = "_")]
  z <- merge(z, sir[, .(locus_id, lfc_206_R, lfc_206_Y, lfc_HZ_R, lfc_HZ_Y)],
             by = "locus_id", all.x = TRUE)
  z[, lfc := fcase(key == "206_R", lfc_206_R, key == "206_Y", lfc_206_Y,
                   key == "HZ_R", lfc_HZ_R, key == "HZ_Y", lfc_HZ_Y)]
  z[, context := ctx]
  z
}), fill = TRUE)

lg <- fread(file.path(RES, "enrichment/locus_genes.tsv"), select = c("locus_id","repeat_bp","size"))
res <- merge(res, lg, by = "locus_id", all.x = TRUE)
res[, TE := fifelse(repeat_bp > 0, "TE+", "TE-")]
res[, quadrant := fcase(lfc > 0 & dmr_diff < 0, "siRNA_up_DMR_hypo",
                        lfc < 0 & dmr_diff > 0, "siRNA_down_DMR_hyper",
                        default = "other")]
fwrite(res, OUT, sep = "\t")

sm <- res[is.finite(lfc) & is.finite(dmr_diff),
          .(n = .N, rho = cor(lfc, dmr_diff, method = "spearman"),
            pct_si_up_hypo = 100 * mean(lfc > 0 & dmr_diff < 0),
            pct_si_down_hyper = 100 * mean(lfc < 0 & dmr_diff > 0)),
          by = .(context, key, TE)]
fwrite(sm, file.path(RES, "layers", "rddm_summary.tsv"), sep = "\t")
print(sm[context == "CHH"][order(key, TE)])

