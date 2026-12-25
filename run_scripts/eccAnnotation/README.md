# eccAnnotation（合并表注释流程）

## 目录职责

- 代码目录：`~/PlanteccDNADB/eccdnaPipline/run_scripts/eccAnnotation/`（`scripts/`、`environment.yml`、`legacy/`）
- 数据根：`~/PlanteccDNADB/eccAnnotation/`
  - `in/dedup_cross_sample/`：合并输入
    - `eccDNA_all_engines_dedup.tsv.gz`
    - `eccDNA_all_engines_multiseg_segments.tsv.gz`
    - `eccDNA_all_engines_dedup_summary.tsv`
  - `config/`：`reference_map.tsv`、`organelle_manifest.tsv`、`chrom_maps/`
  - `work/`：中间结果（旧注释缓存 `reuse/`、缺失 BED `beds/`、HOMER/repeat/GTF/新注释缓存）
  - `out/`：输出
    - `eccDNA_all_engines_dedup_annotated.tsv.gz`
    - `eccDNA_all_engines_multiseg_segments_annotated.tsv.gz`
    - `annotation_summary.tsv`、`old_annotation_reuse_stats.tsv`、`target_stats.tsv`、`new_annotation_stats.tsv`

旧输入、旧 `out/`、旧 `work/`、旧脚本归档在 `~/_archive/eccAnnotation_old_20261224/`。

## 环境

`environment.yml` 由 lab65 `ecc_anno` 导出（补充 python+numpy 以自包含），在 cmnode 上创建：

```bash
conda env create -f environment.yml -n eccAnnotation
bash scripts/00_check_env.sh
```

默认环境目录：`~/miniforge3/envs/eccAnnotation`，可用 `ECC_ENV_DIR` 覆盖。

## 运行

```bash
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccAnnotation
bash scripts/run_pipeline.sh check
bash scripts/run_pipeline.sh prepare   # 11 旧注释提取 -> 02 缺失位点 BED
bash scripts/run_pipeline.sh full      # check -> prepare -> refs -> HOMER/repeat/GTF -> 06 -> 12
```

常用环境变量：`ECC_DATA_ROOT`（默认 `~/PlanteccDNADB/eccAnnotation`）、`ECC_ENV_DIR`、`ECC_OLD_OUT`（默认 `~/_archive/eccAnnotation_old_20261224/out`）、`JOBS`、`SORT_THREADS`。

## 关键口径

- 只注释合并表；多段事件按 `eccDNA_all_engines_multiseg_segments.tsv.gz` 一行一个片段，保留 `segment_uid/event_uid/related_segment_uids/event_type` 等原列。
- 旧注释来自归档 `out/{genome_key}_annotated.tsv.gz`，按坐标 `(chrom,start,end)` 复用（精确链向优先）。
- 缺失位点才运行 HOMER / RepeatMasker / GTF feature+biotype；最终每行附加 75 列注释（8 HOMER + 3 repeat + 62 GTF + `anno_status` + `annotation_source`）。
- 旧 6 引擎逐位点脚本保留在 `legacy/`，不再作为主流程入口。
