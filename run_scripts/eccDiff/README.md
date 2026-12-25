# eccDiff（水稻 drought eccDNA 差异与多组学分析）

## 目录职责

- 代码目录：`~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff/`
  - `scripts/`：现行 R 分析流程（`00_extract_db_samples.sh`、`01_build_matrices.R` … `23_enrich_de_direction.R`、`run_pipeline.sh`）
    - `server/`：服务器端分步脚本 `s01`–`s10`（注释/表观/CNV/TE/轨迹，输出到 `work/_eccDiff_stage/`）
    - `candidate12_annotation/`、`validation_evidence/`、`validation_TierA/`：候选位点注释与验证脚本
  - `scripts/figures/`：绘图脚本（`Figure*.R`、`run_plots.sh`、`25_build_background.R`–`28_te_class_breakpoint_plots.R`）
  - `00_theme.R`：共享主题与路径自举（`DATA`/`RES`/`ROOT`/`save3`/`read_tab`；支持本地项目布局与 cmnode 数据根）
  - `PLAN.md`、`REGION_SOURCE.md`、`md2pdf.css`、`wqy-microhei-sub.ttf`
- 数据根：`~/PlanteccDNADB/eccDiff/`
  - `in/`：`annotation/`（Oryza RM 注释 `Oryza_sativa.IRGSP-1.0.rm.out`、bowtie2 索引）、`external_data/`（ATAC/甲基化/siRNA/RNA-seq/TF/GRN）
  - `config/`：保留目录（原 `config.json` 属旧 Python 流程，已随旧脚本归档）
  - `work/`：`data/`（`raw/` 与 `new/` 矩阵，由 00/01 生成）、`old/`（03 从 out/results 复制的旧结果）、`_eccDiff_stage/`（`cmreg`、`deseq2`、`enrich`、`te_bp`、`tracks`）、`logs/`、`find_circ_work/`、`annotation_rm_work/`
  - `out/`：`results/`（annotation、annotation_layer、cross_software、differential、enrichment、epigenome、matrices、report_tables、strand、summary 等）、`figures/`、`candidate12_annotation/`、`validation_TierA/`、`validation_evidence/`
- 归档（`~/_archive/eccDiff_old_20261224/`）：`analysis_old/`（旧 Python 分析套件 01–52 及 `config.json`）、`archive_D50/`、`scripts_local_archive_20261216/`、`staging_00_config.R`、各 pycache

## 环境

- R 流程：cmnode `~/miniforge3/envs/eccEvolution/bin/Rscript`（`data.table`/`ggplot2`/`circlize` 等；**无 DESeq2**）。
- Python 脚本：系统 `python3`（pandas/numpy/scipy/pysam）。
- 工具：`~/miniforge3/envs/eccEvolution/bin/{bedtools,samtools}`。

## 路径约定

- `ECCDIFF_ROOT`：数据根（默认 `/home/siyangming/PlanteccDNADB/eccDiff`）
- `ECCDB_ROOT`：eccDatabase 数据根（读 `in/<engine>/`），默认 `/home/siyangming/PlanteccDNADB/eccDatabase`
- `ECCDIFF_CODE_ROOT`：代码根，默认 `/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff`（`.R` 脚本定位 `00_theme.R` 用）
- 本地项目下（`02 萃取/eccDiff/{data,results}` 存在）自动沿用本地布局：`DATA=02 萃取/eccDiff/work/data`、`RES=02 萃取/eccDiff/out/results`、图输出 `03 整合草稿/eccDiff/figures`。

## 运行

```bash
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff
bash scripts/run_pipeline.sh core        # 00-09
Rscript scripts/figures/FigureD_01_loci_per_sample.R
bash scripts/figures/run_plots.sh
```

- `00_extract_db_samples.sh`：从 `eccDatabase/in/{CIRCexplorer2,CircleFinder,find_circ}` 抽 8 个水稻样本 → `work/data/raw/`。
- `03_fetch_old.sh`：从 `out/results/{matrices,differential}` 复制旧结果 → `work/data/old/`（不再 ssh lab65）。
- `05_run_deseq2.sh` / `07_run_deseq2_cmreg.sh`：本机 `Rscript` 运行（cmnode 需 `R_BIN` 指向含 DESeq2 的 R 环境）。
- `server/s01`–`s10`、`candidate12_annotation/`、`validation_evidence/`、`validation_TierA/` 的路径常量已更新为 cmnode 新布局（`in/annotation`、`out/results`、`work/_eccDiff_stage`、`out/candidate12_annotation`、`out/validation_evidence`、`out/validation_TierA`；eccAnnotation 位点注释表在 `~/_archive/eccAnnotation_old_20261224/out/`）。
