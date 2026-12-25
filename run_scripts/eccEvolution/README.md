# eccEvolution（eccDNA 演化 / 保守性分析）

## 目录职责

- 代码目录：`~/PlanteccDNADB/eccdnaPipline/run_scripts/eccEvolution/`
  - `scripts/`：现行流水线脚本（编号 00–26）+ `run_pipeline.sh`
  - `eccEvolution.md`：流程与方法说明
  - `environment.yml`：conda 环境导出（env 名 `eccEvolution`）
- 数据根：`~/PlanteccDNADB/eccEvolution/`
  - `in/`：输入（`ecc_anno/`、`ecc_loci/`、`proteins/`、`refs/` 符号链接、`tracks/`）
  - `config/`：`species_map.tsv`、`synteny_pairs.tsv`、`env_eccEvolution.lock.tsv`
  - `work/`：中间结果（`orthofinder/`、`mcscanx/`、`syri/`、`te_age/`、`homer_refs_raw63/` 等）
  - `out/`：输出（各物种 `*_evolution.tsv.gz`、`*_conservation.tsv`、`orthogroup_*`、`figures/`、`conservation/`、`synteny/` 等）
- 归档（`~/_archive/eccEvolution_old_20261224/`）：`legacy/`（整理前的旧脚本 00b–11，含旧绘图副本）、`scripts_pycache/`

## 环境

`conda env create -f environment.yml -n eccEvolution`（cmnode 已有 `~/miniforge3/envs/eccEvolution`）。

## 运行

```bash
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccEvolution
bash scripts/run_pipeline.sh all          # 主流程
bash scripts/run_pipeline.sh 00 01 02     # 指定阶段
```

`run_pipeline.sh` 通过 `$SCRIPT_DIR` 调用 `scripts/` 下脚本，工作目录切到数据根（`ECCEVO_ROOT` 可覆盖，默认 `/home/siyangming/PlanteccDNADB/eccEvolution`）。

## 关键口径

- 数据根输入目录由 `inputs/` 改名为 `in/`，现行脚本与 `eccEvolution.md` 中的路径引用已同步更新。
- `00_stage_inputs.sh` 不再 ssh lab65：改为从 `~/_archive/eccAnnotation_old_20261224/`（`work/beds/`、`out/*_annotated.tsv.gz`）复制（可用 `ECCANNO_OLD` 覆盖），本机调用 `scripts/` 内脚本改用 `$SCRIPT_DIR`。
- `05_run_synteny.sh`、`08_te_intersect.sh` 内部调用 `06_make_mcscanx_gff.py` / `09_rename_rm_bed.py` / `10_te_summary.py` 已改为 `$SCRIPT_DIR` 路径。
