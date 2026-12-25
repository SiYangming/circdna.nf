#!/usr/bin/env Rscript
# 03_permutation.R -- stratified permutation test on subsampled breakpoints.
# Usage: Rscript 03_permutation.R <genome_key>
# Writes work/perm/<genome_key>.tsv (merged into out/enrichment_stats.tsv later).
#
# Implementation note: this is an exact, vectorised per-chromosome permutation
# test (equivalent to regioneR::randomizeRegions(per.chromosome=TRUE) +
# numOverlaps) but ~100x faster on 20k regions x 1000 permutations.

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: 03_permutation.R <genome_key>")
gkey <- args[1]

# 路径：输入/工作目录在 02 萃取/eccATAC（本脚本只写 work/perm 中间结果）
SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
PROJ_ROOT <- Sys.getenv("PROJECT_ROOT", unset = if (dir.exists(file.path(SCRIPT_DIR, "..", "..", "..", "02 萃取"))) {
  normalizePath(file.path(SCRIPT_DIR, "..", "..", ".."))
} else getwd())
ROOT <- Sys.getenv("ECCATAC_ROOT", unset = if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccATAC"))) {
  file.path(PROJ_ROOT, "02 萃取", "eccATAC")
} else "/home/siyangming/PlanteccDNADB/eccATAC")
setwd(ROOT)
dir.create("work/perm", showWarnings = FALSE, recursive = TRUE)

NTIMES <- as.integer(Sys.getenv("PERM_NTIMES", "1000"))
SEED <- 42
SPECS <- c(100, 250, 500, 1000)
MIN_REGIONS <- 100

read_sizes <- function(path) {
  d <- read.table(path, header = FALSE, col.names = c("chrom", "length"),
                  stringsAsFactors = FALSE)
  setNames(d$length, d$chrom)
}

read_bed <- function(path) {
  d <- read.table(path, header = FALSE, stringsAsFactors = FALSE)[, 1:3]
  names(d) <- c("chrom", "start", "end")
  d
}

# Merge peaks per chromosome into sorted disjoint intervals (1-based).
merge_peaks <- function(bed, sizes) {
  g <- GRanges(bed$chrom, IRanges(bed$start + 1, bed$end))
  g <- reduce(g)
  out <- split(g, seqnames(g))
  lapply(out, function(x) list(s = start(x), e = end(x)))
}

# Vectorised overlap test for intervals [s, e] against merged peaks (ps, pe).
overlaps <- function(s, e, ps, pe) {
  if (length(ps) == 0) return(rep(FALSE, length(s)))
  i <- findInterval(s, ps)
  c1 <- i >= 1L & pe[pmax(i, 1L)] >= s
  j <- pmin(i + 1L, length(ps))
  c2 <- i < length(ps) & ps[j] <= e
  c1 | c2
}

smap <- read.delim("config/species_map.tsv", stringsAsFactors = FALSE)
row <- smap[smap$genome_key == gkey, ]
if (nrow(row) != 1) stop("unknown genome_key: ", gkey)

sizes <- read_sizes(row$chrom_sizes)
peaks <- merge_peaks(read_bed(row$consensus_peaks), sizes)
cat(sprintf("[03] %s: %d chroms with peaks\n", gkey, length(peaks)))

obs <- read.delim(file.path("work/overlap", paste0(gkey, "_observed.tsv")),
                  stringsAsFactors = FALSE)

classes <- c("all", "single_source", "multi_copy", "multi_source")
rows <- list()
set.seed(SEED)

for (cls in classes) {
  sub_file <- file.path("work/subsample", paste0(gkey, "_", cls, ".bed"))
  if (!file.exists(sub_file)) next
  a <- read_bed(sub_file)
  a <- a[a$chrom %in% names(sizes), ]
  if (nrow(a) < MIN_REGIONS) {
    cat(sprintf("[03] %s %s: only %d regions, skipped\n", gkey, cls, nrow(a)))
    next
  }
  for (spec in SPECS) {
    w <- 2 * spec + 1
    chrom_data <- lapply(unique(a$chrom), function(ch) {
      idx <- which(a$chrom == ch)
      list(L = sizes[[ch]], pk = peaks[[ch]], pos = a$start[idx] + 1L)
    })
    chrom_data <- Filter(function(d) !is.null(d$pk), chrom_data)
    tot_obs <- sum(vapply(chrom_data, function(d) {
      sum(overlaps(pmax(1L, d$pos - spec), pmin(d$L, d$pos + spec),
                   d$pk$s, d$pk$e))
    }, numeric(1)))
    perm <- integer(NTIMES)
    for (it in seq_len(NTIMES)) {
      perm[it] <- sum(vapply(chrom_data, function(d) {
        if (d$L < w) return(0)
        sr <- sample.int(d$L - w + 1L, length(d$pos), replace = TRUE)
        sum(overlaps(sr, sr + w - 1L, d$pk$s, d$pk$e))
      }, numeric(1)))
    }
    n <- nrow(a)
    obs_frac_sub <- tot_obs / n
    exp_frac <- mean(perm) / n
    pval <- (1 + sum(perm >= tot_obs)) / (NTIMES + 1)
    subs <- obs[obs$window_spec == spec & obs$ecc_class == cls, ]
    rows[[length(rows) + 1]] <- data.frame(
      genome_key = gkey,
      window_spec = spec,
      ecc_class = cls,
      n_bp_full = if (nrow(subs)) subs$n_bp[1] else NA_integer_,
      n_bp_sub = n,
      obs_frac_full = if (nrow(subs)) subs$obs_frac[1] else NA_real_,
      obs_frac_sub = round(obs_frac_sub, 6),
      exp_frac = round(exp_frac, 6),
      fold = ifelse(exp_frac > 0, round(obs_frac_sub / exp_frac, 4), NA_real_),
      p_value = signif(pval, 4),
      n_perm = NTIMES,
      seed = SEED,
      stringsAsFactors = FALSE
    )
    cat(sprintf("[03] %s %-13s +/-%-4d n=%d fold=%.3f p=%.3g\n",
                gkey, cls, spec, n, obs_frac_sub / exp_frac, pval))
  }
}

out <- do.call(rbind, rows)
write.table(out, file.path("work/perm", paste0(gkey, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("[03] %s: wrote %d rows\n", gkey, nrow(out)))
