# eccATAC（eccDNA × ATAC 整合分析）

## 目录职责

- 代码目录：`~/PlanteccDNADB/eccdnaPipline/run_scripts/eccATAC/`
  - `scripts/`：现行流水线脚本（阶段 03–18）+ `run_pipeline.sh`
  - `eccATAC.md`：流程与方法说明
  - `environment.yml`：conda 环境导出（env 名 `eccATAC`）
- 数据根：`~/PlanteccDNADB/eccATAC/`
  - `in/`：输入（`annotated/`、`atac/` 符号链接、`ecc_beds/`、`ecc_breakpoints/`）
  - `config/`：`atac_samples.tsv`、`species_map.tsv`、`chrom_sizes/`
  - `work/`：中间结果（`windows/`、`points/`、`matrix/`、`overlap/`、`perm/`、`signals/`、`refs/`、`repeats/`、`te_class/` 等）
  - `out/`：注释/整合结果表与 `figures/`
- 归档（`~/_archive/eccATAC_old_20261224/`）：
  - `legacy/`：整理前的旧编号脚本（00b–18，含被 `scripts/` 取代的 R 绘图副本）
  - `lab65_scripts/`：旧 lab65 输入准备脚本（`00_stage_inputs.sh`、`01_classify_ecc.py`、`02_sync_to_cmnode.sh`）
  - `trae_documents/`：旧 `.trae` 文档

## 环境

`conda env create -f environment.yml -n eccATAC`（cmnode 已有 `~/miniforge3/envs/eccATAC`）。

## 运行

```bash
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccATAC
bash scripts/run_pipeline.sh              # 默认 FROM=03，按阶段 03–18
FROM=03 bash scripts/run_pipeline.sh      # 阶段 03 起（03_init_cmnode 校验/初始化 in/ 与 config/）
```

`run_pipeline.sh` 通过 `$SCRIPT_DIR` 调用 `scripts/` 下各脚本，并把工作目录切到数据根（`ECCATAC_ROOT` 可覆盖，默认 `/home/siyangming/PlanteccDNADB/eccATAC`）。单脚本也可单独运行，数据根默认同上。

## 关键口径

- 数据根输入目录由 `inputs/` 改名为 `in/`，现行脚本、`eccATAC.md` 中的路径引用已同步更新。
- 阶段 00–02（lab65 上准备输入）已归档；cmnode 现行流程从阶段 03 开始。
- `eccDiff/archive_D50/` 归档到 `~/_archive/eccDiff_old_20261224/archive_D50/`；`11_drought_atac.py`、`14_drought_annotation.py` 的 `DIFF` 路径已同步更新。
- `work/` 内历史队列脚本与 `te_class/*.py` 保留原位未动。
