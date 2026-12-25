# eccDatabase（九引擎 eccDNA 归一化与跨引擎合并建库）

## 目录职责

- 代码目录：`~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/`
  - `scripts/`：现行脚本（引擎表合并、跨样本去重、跨引擎单表、CircleMap/ecc_finder 合并与 QC、`make_cm_refs.py`、`make_distribution.py`、`start_rebuild.sh`）
  - `eccDatabase.md`：口径与历史记录说明
- 数据根：`~/PlanteccDNADB/eccDatabase/`
  - `in/`：8 个引擎归一化表目录（`CIRCexplorer2/`、`CircleFinder/`、`CircleSeeker/`、`FLEd/`、`Flye/`、`find_circ/`、`CircleMap/`、`ecc_finder/`，含各自 `*_columns.md`）
  - `config/`：物种 chrom/ID 映射表、`circlemap_sample_manifest.tsv`、`ecc_finder_sample_manifest.tsv`
  - `work/`：中间产物（`ecc_finder_evidence_20261217/`、`ecc_finder_merge_20261217/`、`logs/`）
  - `out/`：`merged/`（追踪与元数据表）、`dedup_cross_sample/`（跨样本去重 + 跨引擎单表）、`breakpoint_profile/`、`figures/`、回填/修复台账 tsv
- 归档：`~/_archive/eccDatabase_old_20261224/`（`legacy/` 旧 RO 诊断脚本与 lab65 专用 `Figure2_ecc_breakpoint_support_extract.py`、`figures_test/`、各 pycache）；Circlemap 合并台账在 `~/_archive/eccDatabase__archive/_circlemap_merge_20261219/`

## 环境

无独立 conda 环境（使用 cmnode 系统 `python3` + pandas/numpy；ecc_finder 重跑用 apptainer 镜像 `ecc_finder_slim:1.0.0`）。

## 运行

```bash
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase

# 引擎跨样本去重
python3 scripts/build_engine_cross_sample_dedup.py \
  --data-dir ~/PlanteccDNADB/eccDatabase/in \
  --out-dir  ~/PlanteccDNADB/eccDatabase/out/dedup_cross_sample

# 跨引擎合并单表（默认 ECCDB_ROOT=~/PlanteccDNADB/eccDatabase；读 in/<engine>/，写 out/dedup_cross_sample + out/merged）
python3 scripts/build_cross_engine_locus_table.py

# 跨引擎偏移矩阵（默认读 out/dedup_cross_sample，写 out/merged/cross_engine_offset_matrix.tsv）
python3 scripts/analyze_cross_engine_offset_matrix.py
```

## 关键口径

- 脚本内默认路径已按新布局更新：引擎表在 `in/<engine>/<engine>.tsv.gz`；输出在 `out/dedup_cross_sample/`、`out/merged/`；stage 目录在 `work/`；manifest 在 `config/`。
- `ECCDB_ROOT` 环境变量可覆盖数据根（默认 `/home/siyangming/PlanteccDNADB/eccDatabase`）。
- `build_circlemap_qc_and_manifest.py` 的 `--merge-summary` 默认指向 `~/_archive/eccDatabase__archive/_circlemap_merge_20261219/merge_summary.tsv`（从本地镜像补齐归档）。
- RO 历史诊断脚本已归档（其输入 RO 表已归档，不再使用）。
