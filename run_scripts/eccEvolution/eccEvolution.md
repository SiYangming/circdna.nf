# eccDNA 进化分析任务说明

> ecc 位点数据：旧逐物种注释表在 `~/_archive/eccAnnotation_old_20261224/out/`（`00_stage_inputs.sh` 复制）；合并表在 `eccAnnotation/out/`
> 参考基因组与注释（cmnode 本地）：`/home/siyangming/PublicDB/reference/`
> 代码与输出目录：`/Users/siyangming/Library/Mobile Documents/iCloud~md~obsidian/Documents/Atlas/01 项目（Project）/PlanteccDNADB/02 萃取/eccEvolution`
> 服务器工作目录：`/home/siyangming/PlanteccDNADB/eccEvolution`（cmnode）

## 一、任务目标

比较 15 个物种（16 个 `genome_key`）的 eccDNA 在**基因组区段、基因家族、单倍型/亚基因组、重复序列**四个层次上的保守性与特异性，回答：

1. 同一进化来源的基因组区段在不同物种中是否都倾向产生 eccDNA（保守热点 vs 物种特异）；
2. 哪些同源基因家族在多个物种的 eccDNA 中反复出现；
3. 单倍型（Amaranthus hap1/hap2、Tragopogon hap1/hap2）与多倍体亚基因组（小麦 A/B/D）间 eccDNA 分布是否有偏好；
4. 不同 TE 类型与演化年龄对 eccDNA 贡献的差异。

**不构建以“单条 eccDNA 序列”为单位的系统发育树**——eccDNA 分子本身动态、组织/环境特异，文献中也不这么做。

## 二、工作目录与运行环境

### 2.1 目录总约定

**数据根统一为 `eccEvolution/{in,config,work,out}`（cmnode：`/home/siyangming/PlanteccDNADB/eccEvolution`），代码独立放在 `eccdnaPipline/run_scripts/eccEvolution/scripts/`**，脚本只用相对路径：

- 参考基因组/注释/GFF **不复制**，`in/refs/` 下用**符号链接**指向 cmnode 本地 `/home/siyangming/PublicDB/reference/`（15 物种，共 **21 GB**）。
- ecc 位点以**物种级 BED/TSV 小文件**从 lab65 拷入 `in/ecc_loci/`。
- 大型中间产物（BLAST DB、比对、OrthoFinder 工作目录）放 `work/`，可重建。

### 2.2 机器分工

| 机器 | 角色 | 关键指标（实测） |
|---|---|---|
| **cmnode** (`192.168.100.9`) | **主运行机** | 96 核 / 251 GB 内存 / `/home` 325T 仅用 13%（剩 272T）/ mamba 2.9.0 / **参考数据已在本机 21 GB** / `eccATAC`、`eccEvolution` 环境均已就绪 |
| lab65 (`192.168.100.65`) | ecc 位点源 + 少量参考文件补齐 | 128 核 / 503 GB / `/data1` 仅剩 654 GB / 参考全集 356 GB（含 Oryza_genomes 88 GB、Tragopogon 201 GB） |

选 cmnode 的理由：本地已有 21 GB 精简参考（覆盖 15 物种），磁盘 272 TB 充裕，进化分析的 BLAST/OrthoFinder 中间产物不怕撑爆；lab65 的 `/data1` 只剩 654 GB，不适合当工作盘。

因此分工是：

- **lab65**：只产出 `ecc_loci` 小表，并补同步 3 类本地有、cmnode 缺的参考文件（见 3.2.1）。
- **cmnode**：全部计算、全部输出、全部图。

### 2.3 运行环境

| 环境 | 所在机器 | 现有工具 | 状态 |
|---|---|---|---|
| `eccATAC` | cmnode `~/miniforge3/envs/eccATAC`（3.3 GB） | bedtools、samtools、deepTools、HOMER、R | ✅ 已装好 |
| `repeat_annotation` | lab65 `/data1/…/.caches/conda/envs/repeat_annotation` | minimap2、blastp、makeblastdb、RepeatMasker | ✅ |
| `ecc_anno` | lab65 `/data1/…/.caches/conda/envs/ecc_anno` | bedtools、HOMER | ✅ |
| **`eccEvolution`** | **cmnode** `~/miniforge3/envs/eccEvolution`（4.7 GB / 423 包） | gffread 0.12.7、OrthoFinder 3.1.2、DIAMOND 2.1.10、BLAST 2.16.0、MCScanX 1.0.0、JCVI 1.6.9、SyRI 1.8.2、genometools 1.6.5、minimap2 2.28、samtools 1.21、bedtools 2.30.0、R 4.3.3 | ✅ 已装好（版本与安装命令见 5.2） |

`eccATAC` 已提供 bedtools/R，可复用；进化专用工具已建在 `eccEvolution`，全量版本快照见 `config/env_eccEvolution.lock.tsv`。

## 三、输入数据

### 3.1 ecc 位点表（16 个 genome_key）

来自 `eccAnnotation/out/`，每个物种一张 `*_annotated.tsv.gz`；行数为去重后的唯一区间数：

| genome_key | 唯一区间数 | 备注 |
|---|---|---|
| `Arabidopsis_thaliana` | 1,480,301 | 十字花科代表 |
| `Oryza_sativa` | 17,804,043 | 最大数据集，占全库约 80% |
| `Solanum_lycopersicum` | 869,502 | |
| `Triticum_aestivum` | 886,197 | 六倍体，含 A/B/D 亚基因组 |
| `Lycium_ruthenicum` | 682,561 | |
| `Tragopogon_porrifolius_hap1` | 66,550 | 单倍型对 |
| `Tragopogon_porrifolius_hap2` | 69,851 | 单倍型对 |
| `Daucus_carota` | 66,135 | |
| `Beta_vulgaris` | 60,088 | |
| `Artemisia_annua` | 50,639 | |
| `Nicotiana_benthamiana` | 33,081 | |
| `Cynodon_dactylon` | 13,539 | |
| `Cryptomeria_japonica` | 6,485 | 裸子植物，最远外类群 |
| `Amaranthus_palmeri_hap1` | 883 | 单倍型对 |
| `Helianthus_annuus` | 36 | 样本量极小，仅作存在性记录 |

**可直接复用的字段**（见 eccAnnotation 3.4）：`uid`、`chrom/start/end/strand`（0-based half-open）、`Annotation`、`Distance to TSS`、`Nearest PromoterID`、`repeat_hit`、`n_segments`。

**会话提醒**：`*_annotated.tsv.gz` 仍在被 eccAnnotation 的后台批次重写（含 Arabidopsis、Oryza），复用它之前须确认该物种定稿；只读 `work/beds/` 与 `work/segments/` 的步骤不受影响。

### 3.2 参考基因组与基因注释（cmnode 本地）

根目录 `/home/siyangming/PublicDB/reference/`，15 个物种目录，共 **21 GB**（比 lab65 的 356 GB 精简，去掉了 Oryza_genomes 与 Tragopogon 的多余组装）。文件名与 lab65 一致：

| 物种 | 基因组 fasta | 基因注释 | 蛋白序列 |
|---|---|---|---|
| Arabidopsis_thaliana | `Arabidopsis_thaliana.TAIR10.dna.fa.gz` | `…TAIR10.63.gtf.gz` | 需 gffread 提取 |
| Oryza_sativa | `Oryza_sativa.IRGSP-1.0.dna.fa.gz` | `…IRGSP-1.0.62.gff3.gz` | 需 gffread |
| Solanum_lycopersicum | `…SL4.0.dna.fa.gz` | `…SL4.0.63.gtf.gz` | 需 gffread |
| Triticum_aestivum | `Triticum_aestivum.IWGSC.dna.fa.gz` | `…IWGSC.63.gtf.gz` | 需 gffread |
| Beta_vulgaris | `Beta_vulgaris.RefBeet-1.2.2.dna.fa.gz` | `…RefBeet-1.2.2.63.gff3.gz` | 需 gffread |
| Daucus_carota | `Daucus_carota.ASM162521v1.dna.fa.gz` | `…ASM162521v1.63.gtf.gz` | 需 gffread |
| Helianthus_annuus | `…HanXRQr2.0-SUNRISE.dna.fa.gz` | `…63.gtf.gz` | 需 gffread |
| Artemisia_annua | `Artemisia_annua_LQ9_phase0.fa.gz` | `LQ-9_phase0_genome.gff3` | 需 gffread |
| Nicotiana_benthamiana | `Nicotiana_benthamiana_v1.fa` | `Nb_KLAB.gff3` | 需 gffread |
| Lycium_ruthenicum | `Lycium_ruthenicum_QHQ1.fa.gz` | `QHQ1.HC.gff` | 需 gffread |
| Cynodon_dactylon | `Cynodon_dactylon_A12359.fa.gz` | `GWHDUCR00000000.gff.gz` | 需 gffread |
| Cryptomeria_japonica | `Cryptomeria_japonica_1.0.fa.gz` | `GCF_030272615.1_Sugi_1.0_genomic.gff.gz` | 需 gffread |
| Alopecurus_myosuroides | `Alopecurus_myosuroides_v1.fa` | `…_v01.1.gff.gff3` | 需 gffread |
| Amaranthus_palmeri（hap1） | `Amaranthus_palmeri_hap1_v01.fa.gz` | `…gid68302.gff` | **已有** `…id68302.faa` |
| Amaranthus_palmeri（hap2） | `Amaranthus_palmeri_hap2_v01.fa.gz` | —（无基因注释） | **已有** `…id68303.faa` |
| Tragopogon_porrifolius hap1/hap2 | `…_hap1.1.fa.gz` / `…_hap2.1.fa.gz` | `…daTraPorr1.hap1.1.gff3.gz` / `hap2.1` | **已有** `…hap1.1.pep.fa.gz` / `hap2.1.pep.fa.gz` |

### 3.2.1 cmnode 参考数据现状与待同步清单（实测）

cmnode 的 21 GB 参考是 lab65 的精简副本，覆盖 15 物种目录，但**每类文件并非齐全**：

| 类别 | cmnode 现状 | 缺口 |
|---|---|---|
| 基因组 fasta | **15/15 齐**（Alopecurus 2、Amaranthus 2、Tragopogon 2、Oryza 3、Triticum 2 等） | 无 |
| 基因注释 GFF/GTF | **14/15**（Alopecurus、Nicotiana 的在子目录内已含） | **`Cynodon_dactylon` 缺 GFF** |
| 蛋白序列 `.pep/.faa` | **0/15**（lab65 上 Amaranthus 4 个 `.faa`、Tragopogon 2 个 `.pep.fa.gz` 均未同步） | 全部；可用 gffread 现提，或同步现成的 6 个 |
| RepeatMasker GFF3 | **5 个文件 / 3 物种**（Amaranthus hap1+hap2、Arabidopsis、Beta、Daucus） | 缺 **Cynodon、Solanum** 两个 |

从 lab65 补同步（一次性，量很小）：

```bash
# 1) Cynodon 基因注释
rsync -av --partial \
  lab65:/data1/users/siyangming/PublicDB/reference/Cynodon_dactylon/Cynodon_dactylon_A12359_GWHDUCR00000000/ \
  cmnode:/home/siyangming/PublicDB/reference/Cynodon_dactylon/Cynodon_dactylon_A12359_GWHDUCR00000000/

# 2) 两个缺失的 RepeatMasker
for f in Cynodon_dactylon/Cynodon_dactylon.repeatmasker.gff3.gz \
         Solanum_lycopersicum/Solanum_lycopersicum.repeatmasker.gff3.gz; do
  rsync -av --partial "lab65:/data1/users/siyangming/PublicDB/reference/$f" \
    "cmnode:/home/siyangming/PublicDB/reference/$f"
done

# 3) 现成蛋白（可选，省掉 gffread 的 6 次提取）
rsync -av --partial \
  lab65:/data1/users/siyangming/PublicDB/reference/Amaranthus_palmeri/*.faa \
  lab65:/data1/users/siyangming/PublicDB/reference/Tragopogon_porrifolius/*.pep.fa.gz \
  cmnode:/home/siyangming/PublicDB/reference/…（按物种目录分别放置）
```

若不同步蛋白，则全部 15 个物种统一用 `gffread -y` 现提，流程更一致；但 **Amaranthus hap2 无基因注释**，只能靠它的 `.faa`（必须同步 `Amaranthus_palmeri_id68303.faa`）。

### 3.3 重复序列注释

RepeatMasker GFF3 在 lab65 有 8 个参考（7 物种，Amaranthus 含两单倍型）：`Arabidopsis_thaliana`、`Beta_vulgaris`、`Cynodon_dactylon`、`Daucus_carota`、`Solanum_lycopersicum`、`Amaranthus_palmeri_hap1`、`Amaranthus_palmeri_hap2`；**cmnode 现有 5 个，需补 Cynodon、Solanum**（见 3.2.1）。

其余 8 个参考无 RM 注释。**关键缺口**：现有文件只有 `.repeatmasker.gff3.gz`，**没有带 divergence 的 `.out/.align`**，因此 4.4 的“TE 演化年龄”无法直接算，需要重跑 RepeatMasker（加 `-a`）或跑 LTRharvest/LTRdigest。分两期处理，见 4.4。

### 3.4 可复用的上游结果

| 结果 | 位置 | 用途 |
|---|---|---|
| `repeat_class_summary.tsv` | `eccAnnotation/out/` | 各物种 TE class/family 的**汇总**计数（无 per-locus class） |
| `summary_species.tsv` | 同上 | 唯一区间数、注释命中、重复命中、细胞器计数 |
| `ecc_class`（单来源/多拷贝/多来源） | eccATAC 阶段 A 产物 | 结构类型作为进化比较的分层变量 |
| `Annotation` / `Nearest PromoterID` | 同上（阶段 B） | eccDNA 是否落在基因/TSS 附近 |

## 四、分析设计（四条主线）

### 4.1 跨物种共线性与同源区段映射

目的：判断“同一进化来源的区段”在不同物种是否都倾向产生 eccDNA。

做法：

1. **蛋白比对 + 共线性**：`gffread` 提蛋白 → `DIAMOND blastp` 自比对/两两比对 → `MCScanX`（或 `JCVI`）出共线性块（collinear blocks）。
2. **区段级映射**：把物种 A 的 ecc 区间经共线性块转换到物种 B 坐标（`MCScanX` 的 `.collinearity` 给基因对，按基因锚点插值区间）；也可用 `minimap2 -ax asm5` 做全基因组比对 + `SyRI` 出同源/结构变异块作为补充。
3. **保守性判定**：对每个 ecc 区间，若在 ≥2 个（或 ≥k 个）物种中存在同源映射区段且该区段本身也是 ecc 来源 → 记为 **conserved locus**；仅在单一物种出现 → **species-specific**。

输出：`out/synteny/{a}_to_{b}.tsv`（锚点与映射区间）、`out/{genome_key}_conservation.tsv`（`uid`、`conservation_class`、`n_species_support`、`supporting_species`）。

### 4.2 同源基因家族与功能保守性

目的：看哪些**基因家族**在多个物种的 eccDNA 中反复出现，而不是单个基因。

做法：

1. **OrthoFinder**：输入 15 个物种的蛋白组（多倍体/单倍型按“代表单倍型 + 其余作旁系”处理，见 4.3），产出 `Orthogroups.tsv` 与 `SpeciesTree_rooted.txt`。
2. **ecc 关联基因**：用 `Nearest PromoterID`（Oryza/Tomato/Wheat 的 `Gene Name` 多为空）把 ecc 区间映射到基因 → 基因映射到 orthogroup。
3. **家族复现度**：统计每个 orthogroup 在多少物种的 eccDNA 中出现，得到 `n_species_with_ecc`；与背景（全基因组该家族在多少物种存在）比较，做超几何/Fisher 富集。
4. 物种树用 OrthoFinder 自带 STAG 树即可，不额外引入外部拓扑。

输出：`out/orthogroup_ecc_recurrence.tsv`（`orthogroup`、`n_species_total`、`n_species_with_ecc`、`odds_ratio`、`p_adj`）。

### 4.3 单倍型 / 亚基因组 / 多倍体比较

三类现成对比：

| 类型 | 对象 | 比较内容 |
|---|---|---|
| 单倍型对 | Amaranthus hap1 vs hap2（883 vs 无 ATAC/无注释）、Tragopogon hap1 vs hap2（66,550 vs 69,851） | ecc 位点数、区间长度分布、hap1 特有 / hap2 特有 / 共享（按共线性块映射后比对） |
| 亚基因组 | 小麦 A/B/D | 按染色体首字母（1A/1B/1D…）或 IWGSC 亚基因组注释归类，比较 ecc 密度与 TE 组成 |
| 近缘/外类群 | Cryptomeria（裸子植物）作为最远外类群；Cynodon/Poaae 与 Oryza 构成禾本科梯度 | 保守热点在远缘是否仍成立 |

输出：`out/haplotype_compare.tsv`、`out/subgenome_wheat.tsv`、`out/{genome_key}_length_dist.tsv`（长度分布，供 R 画图）。

### 4.4 重复序列与 TE 演化背景

分两期，避免一上线就被 `.out` 缺失卡住：

**第一期（现有数据可做）**——TE 组成比较：

- 用 7 个参考的 `*.repeatmasker.gff3.gz` 与 ecc 区间做 `bedtools intersect -wa -wb`，得到**per-locus TE class/family**（补上 `repeat_class_summary.tsv` 只有汇总的短板）。
- 比较 ecc 区间的 TE class 组成与全基因组背景（同长度随机区间）的差异 → 富集/缺失。
- 与 4.1 的保守/特异分类交叉：保守位点是否更富集某类 TE。

**第二期（需补充计算）**——TE 插入年龄：

- 方案 A：对 7 个参考重跑 `RepeatMasker -a`（保留 `.align`），从其 divergence 估算插入年龄（`age ≈ divergence / (2μ)`，μ 取物种特异的同义替换率，需在文档中固定取值来源）。
- 方案 B：`LTRharvest` + `LTRdigest`（genometools）鉴定 LTR 反转座子并算 5′/3′ LTR 差异 → 年龄。
- 两方案都只对本轮有 RM 的 7 个参考执行；其余物种记 `NA`。

输出：`out/te_composition.tsv`、`out/te_enrichment.tsv`、`out/te_age_dist.tsv`（第二期）。

## 五、运行环境与依赖

### 5.1 已具备

**cmnode（主运行机）**：

| 工具 | 所在环境 | 用途 |
|---|---|---|
| `bedtools`、`Rscript`、`samtools` | `eccATAC`（3.3 GB，已装好） | 区间运算、绘图、BAM |
| `findMotifsGenome.pl` | `eccATAC` | 已有注释结果，无需重跑 |

**lab65（仅补算与源数据）**：

| 工具 | 所在环境 | 用途 |
|---|---|---|
| `blastp` / `makeblastdb` | `repeat_annotation` | 蛋白两两比对 |
| `minimap2` | `repeat_annotation` | 全基因组比对（asm5） |
| `RepeatMasker` | `repeat_annotation` | 第二期 TE 重注释 |

### 5.2 `eccEvolution` 环境（cmnode，已建成）

状态：**已建成并验收**（2026-12-12），`~/miniforge3/envs/eccEvolution`，4.7 GB / 423 包；全量版本快照 `config/env_eccEvolution.lock.tsv`。

| 工具 | 实测版本 | 用途 |
|---|---|---|
| python | 3.10.14 | 04/07/08 脚本 |
| R | 4.3.3 | 09_plot.R |
| R 包 | ggplot2 3.5.2、dplyr 1.1.4、tidyr 1.3.1、readr 2.1.5、pheatmap 1.0.13、ggrepel 0.9.6 | 09_plot.R |
| gffread | 0.12.7 | 01_make_proteomes.sh |
| diamond / blast | 2.1.10 / 2.16.0 | 03_run_synteny.sh |
| MCScanX / JCVI | 1.0.0 / 1.6.9 | 03_run_synteny.sh |
| OrthoFinder | 3.1.2（依赖 scipy 1.15.2） | 02_run_orthofinder.sh |
| SyRI | 1.8.2 | 03 补充（结构变异） |
| genometools | 1.6.5 | 06_te_age.sh（LTRharvest/LTRdigest） |
| minimap2 / samtools | 2.28-r1209 / 1.21 | SyRI 前置（`minimap2 -ax asm5`） |
| bedtools | 2.30.0 | 05_te_intersect.sh（与 eccATAC 同版本） |

实际安装命令（将来重建照此执行）：

```bash
source ~/miniforge3/etc/profile.d/conda.sh

# 1) 主体：官方源带 shard 索引，solve 快；用 --override-channels 屏蔽 .condarc 里已废弃的 r 渠道
mamba create -y -n eccEvolution --override-channels -c conda-forge -c bioconda \
  python=3.10 gffread orthofinder diamond blast mcscanx jcvi syri \
  genometools-genometools bedtools=2.30.0 r-base=4.3 \
  r-ggplot2 r-dplyr r-tidyr r-readr r-pheatmap r-ggrepel

# 2) 补齐原 spec 遗漏项 / 上游包漏声明的依赖
mamba install -y -n eccEvolution --override-channels -c conda-forge -c bioconda \
  scipy minimap2 samtools

# 3) 重新 pin 回 2.30.0（第 2 步解算会顺手升到 2.31.1）
mamba install -y -n eccEvolution --override-channels -c conda-forge -c bioconda bedtools=2.30.0
```

与原方案的三处偏差：

- **补 `scipy`**：bioconda 的 `orthofinder 3.1.2` 漏声明该依赖，不补则启动即 `ModuleNotFoundError: No module named 'scipy'`。
- **补 `minimap2`、`samtools`**：原方案只把它们记在 lab65 的 `repeat_annotation`，但 `minimap2 -ax asm5 → SyRI` 这条链路在 cmnode 跑，本机必须有。
- **bedtools 固定 2.30.0**：中间步骤解算会自动升到 2.31.1，与 eccATAC 版本不一致会让区间运算与上游结果的可比性失真。

两个必须注意的点：

- **调用 OrthoFinder 前必须 `conda activate eccEvolution`**：其 entry point 是 `#!/usr/bin/env python3`，用绝对路径 `/…/bin/orthofinder` 会走系统 python3 并报缺 scipy。所有 scripts 开头统一 activate。
- **换源策略**：清华镜像单文件约 12 MB/s（官方约 185 KB/s），但镜像无 shard 索引，退回 flat repodata 后大环境 solve 会长时间占满 CPU 且明显更慢。结论：**建环境用官方源，仅单个大包下载慢时对该包单独换镜像**。

验收命令（均已通过）：

```bash
conda activate eccEvolution
gffread --version; diamond version; blastp -version
minimap2 --version; samtools --version | head -1; bedtools --version
MCScanX 2>&1 | head -1; python -c "import jcvi;print(jcvi.__version__)"
syri --version; gt --version; orthofinder -h 2>&1 | head -3
Rscript -e 'for (p in c("ggplot2","dplyr","tidyr","readr","pheatmap","ggrepel")) library(p, character.only=TRUE)'
```

备选路径：若将来 MCScanX 无法使用，改走 JCVI 等价实现（`python -m jcvi.compara.catalog ortholog` + `jcvi.compara.synteny`）。

## 六、输出设计

### 6.1 主表（一物种一张）

`out/{genome_key}_evolution.tsv.gz`，以 ecc 唯一区间为行：

| 列 | 含义 |
|---|---|
| `genome_key`、`uid`、`chrom/start/end/strand` | 位点标识（0-based half-open） |
| `ecc_class` | `single_source` / `multi_copy` / `multi_source`（复用 eccATAC 阶段 A） |
| `conservation_class` | `conserved` / `species_specific` / `NA` |
| `n_species_support`、`supporting_species` | 支持保守的物种数与前缀列表 |
| `nearest_gene`、`orthogroup` | 关联基因与所属同源家族 |
| `te_class`、`te_family` | per-locus TE 归类（无 RM 记 `NA`） |
| `subgenome` | 小麦 A/B/D 等（其余 `NA`） |

### 6.2 汇总表

| 文件 | 内容 |
|---|---|
| `out/summary_conservation.tsv` | 按 genome_key：conserved / species-specific 数量与比例 |
| `out/synteny_pairs.tsv` | 物种对、共线性块数、可映射 ecc 区间数 |
| `out/orthogroup_ecc_recurrence.tsv` | orthogroup 复现度与富集检验 |
| `out/haplotype_compare.tsv` | 单倍型对的特有/共享统计 |
| `out/subgenome_wheat.tsv` | 小麦亚基因组比较 |
| `out/te_composition.tsv`、`out/te_enrichment.tsv`、`out/te_age_dist.tsv` | TE 组成、富集、年龄 |

### 6.3 绘图规范（强制）

所有图**必须用 R 绘制**，风格统一继承项目主题文件 `00_theme.R`：

- 引入方式：`source("<项目根>/00_theme.R")`，使用 `theme_ncs()`、`FONT`、`SP_COLORS`、`save_fig()`；不另起主题。
- 字体：**Times New Roman**；`geom_text`/`annotate` 显式 `family = FONT`。
- 每张图**单独一个文件**，同时输出 **PNG + SVG + PDF** 三种格式；调用 `save_fig()` 即可。
- **不做拼图**：不使用 `patchwork`/`cowplot` 合成多面板；多面板需求拆成多个文件。
- 尺寸单位 `mm`，默认 `120 × 90`。
- 图目录 `out/figures/`，命名 `{scope}_{plot_type}`，不含日期版本号。

建议图清单（每张独立三格式）：

| 图 | 内容 |
|---|---|
| `species_ecc_count` | 各物种唯一 ecc 区间数（对数轴，按 `SP_ORDER` 排序） |
| `conservation_upset` | conserved 位点的支持物种组合（UpSet，替代原 conservation_proportion） |
| `orthogroup_recurrence` | 全部 ecc 关联 orthogroup 的物种广度分布 |
| `orthogroup_enrichment_breadth` | 显著富集 orthogroup 的物种广度分布 |
| `orthogroup_enrichment_volcano` | 富集火山图（log2 OR vs -log10 p_adj） |
| `orthogroup_enrichment_top` | 最显著的 20 个 orthogroup（OR、物种广度、OG 内关联比例，标注基因 symbol） |
| `orthogroup_ecc_association` | OG 内 ecc 关联基因比例 vs 富集 OR（标注全基因组背景比例 0.31） |
| `haplotype_compare_amaranthus` / `haplotype_compare_tragopogon` | 单倍型对特有/共享韦恩式计数条形 |
| `subgenome_wheat` | 小麦 A/B/D 的 ecc 密度 |
| `te_class_composition` | 7 个有 RM 参考的 TE class 组成 |
| `te_enrichment` | ecc vs 背景的 TE 富集倍数（带置信区间） |
| `te_age_ecc_vs_background` / `te_age_ecc_vs_background_species` / `te_age_ecc_vs_background_median` | 第二期：ecc 内 LTR 年龄 vs 同长度随机背景（合并/分物种/中位成对图） |

## 七、目录布局

**数据根（cmnode）**：`/home/siyangming/PlanteccDNADB/eccEvolution/`（`in/ config/ work/ out/`）；**代码目录**：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccEvolution/`（`scripts/` 00–26 + `run_pipeline.sh`、`README.md`、`eccEvolution.md`、`environment.yml`）。

```text
数据根 eccEvolution/
  in/
    ecc_loci/{genome_key}.tsv        # 从 eccAnnotation 旧注释表抽的位点（uid/坐标/注释列/分类列）
    ecc_anno/                        # eccAnnotation 旧逐物种注释表副本
    refs/{species} -> 符号链接        # 指向 PublicDB/reference/{species}
    proteins/{species}.pep.fa        # gffread 提取或现成 pep
    tracks/                          # 保守性 track（PhyloP/phastCons/GERP）
  config/
    species_map.tsv  synteny_pairs.tsv  env_eccEvolution.lock.tsv
  work/
    proteomes/ blastdb/ diamond/ orthofinder/ mcscanx/ syri/ genomes/ gff/
    ecc_windows/ te_intersect/ te_age/ homer_refs_raw63/ anno/ anno_ncbi/ chrom_sizes/ intron_anno/ evolution_review/
  out/
    {genome_key}_evolution.tsv.gz  {genome_key}_conservation.tsv  {genome_key}_length_dist.tsv
    summary_conservation.tsv  synteny_pairs.tsv  orthogroup_*  haplotype_compare.tsv  subgenome_wheat*.tsv
    te_composition.tsv  te_enrichment.tsv  te_age_dist.tsv  figures/  conservation/  synteny/

代码目录 eccdnaPipline/run_scripts/eccEvolution/
  scripts/     # 00–26 现行流水线 + run_pipeline.sh（00_stage_inputs.sh 从 ~/_archive/eccAnnotation_old_20261224 复制输入）
  README.md  eccEvolution.md  environment.yml
  （旧编号脚本（01_make_proteomes.sh、03_run_synteny.sh…）已归档至 ~/_archive/eccEvolution_old_20261224/legacy/）
```

约定细则：

约定细则：

- `in/refs/` 只放符号链接，**不复制** 21 GB 参考。
- 大中间产物全部在 `work/`，可删除重建；`out/` 是不重跑就能交付的内容。
- 两两比对不做全组合：`config/synteny_pairs.tsv` 明确列出配对（见第八节）。

## 八、分析流程

```mermaid
flowchart TD
  ecc["~/_archive/eccAnnotation_old_20261224/out (16 keys)"] --> loci["in/ecc_loci"]
  refs["PublicDB/reference (symlink)"] --> prot["gffread 蛋白组"]
  prot --> of["OrthoFinder：orthogroups + 物种树"]
  prot --> dia["DIAMOND blastp"]
  dia --> mc["MCScanX/JCVI 共线性块"]
  mc --> map["ecc 区间跨物种映射"]
  loci --> map
  loci --> te["bedtools × RepeatMasker：per-locus TE"]
  map --> cons["conserved vs species-specific"]
  of --> fam["orthogroup 复现度 + 富集"]
  loci --> hap["单倍型/亚基因组比较"]
  te --> teage["TE 年龄（第二期）"]
  cons --> merge["回并主表"]
  fam --> merge
  hap --> merge
  te --> merge
  merge --> out["out/genome_key_evolution.tsv.gz"]
  merge --> plot["R 绘图（00_theme.R）"]
```

### 0. 输入归位

- **跨机同步**：按 3.2.1 从 lab65 补 Cynodon GFF、Cynodon/Solanum 的 RepeatMasker、以及（可选的）Amaranthus `.faa` 与 Tragopogon `.pep`
- 从 `eccAnnotation/out/` 抽 16 个物种的位点（`uid/chrom/start/end/strand/Annotation/Distance to TSS/Nearest PromoterID/repeat_hit/n_segments`）→ 经 `scp` 到 cmnode 的 `in/ecc_loci/{genome_key}.tsv`
- 在 `in/refs/` 建 15 个物种目录的符号链接（指向 cmnode 本地 `/home/siyangming/PublicDB/reference/{species}`）
- 蛋白组：若已同步 Amaranthus（4 个 `.faa`）与 Tragopogon（`hap1.1/hap2.1.pep.fa.gz`）则直接软链；其余（含未同步时）统一用 `gffread -y` 提取到 `work/proteomes/`

### 1. 蛋白组与同源家族

```bash
# gffread 提蛋白：-y 输出蛋白，-g 基因组，最后给注释（gtf/gff3 均可）
gffread -y work/proteomes/{sp}.pep.fa \
        -g in/refs/{sp}/{genome}.fa \
        in/refs/{sp}/{anno}.gtf.gz

orthofinder -f work/proteomes -t 32 -a 8 -S diamond
```

- 多倍体处理：小麦只保留一套 A/B/D 完整蛋白组（IWGSC 已是三套亚基因组，直接整体输入，OrthoFinder 会把 A/B/D 同源基因归到同一 orthogroup）。
- 单倍型处理：Tragopogon hap1/hap2 与 Amaranthus hap1 **同时**输入（它们在 orthogroup 里会互为旁系），物种树构建时只保留 hap1 代表，避免同一物种重复计数。

### 2. 共线性

配对策略（不做 15×15）：

| 组 | 配对 | 目的 |
|---|---|---|
| 禾本科梯度 | Oryza–Cynodon、Oryza–Triticum、Triticum–Cynodon | 单/双子叶内保守性 |
| 十字花科/菊科 | Arabidopsis–Daucus、Artemisia–Helianthus、Daucus–Helianthus | 双子叶内部 |
| 茄科 | Solanum–Nicotiana、Solanum–Lycium | 近缘对照 |
| 单倍型 | Tragopogon hap1–hap2、Amaranthus hap1–hap2 | 种内单倍型 |
| 外类群 | Cryptomeria–Arabidopsis（远缘，块会很少，作阴性对照） | 远缘上限 |
| 模式对照 | Arabidopsis–Oryza（跨单/双子叶，阳性对照） | 方法可靠性 |

每组：`DIAMOND blastp` → `MCScanX`（或 JCVI）→ `.collinearity`；需要精细结构变异的两两组合再补 `minimap2 -ax asm5` + `SyRI`。

### 3. ecc 区间跨物种映射

- 以 `.collinearity` 的基因锚点为骨架，把 A 物种 ecc 区间按最近锚点插值到 B 坐标（区间跨越多个块时按重叠比例拆分）。
- 映射后与 B 物种自己的 ecc 区间求交：命中即"A 的位点在 B 有对应且 B 也产 ecc"。
- 汇总到 `n_species_support`；`≥2` 记 `conserved`，`=1` 记 `species_specific`。

### 4. TE 组成与富集

```bash
bedtools intersect -wa -wb -a ecc_loci.bed -b repeatmasker.gff3 > te_hits.tsv
bedtools shuffle -i ecc_loci.bed -g chrom.sizes -chrom -seed 42 | \
  bedtools intersect -wa -wb -a - -b repeatmasker.gff3 > te_bg.tsv
```

- Oryza 位点 1780 万，TE intersect 建议按染色体分块并行；背景随机集按 10% 抽样即可。
- class 组成比较用 R（`te_class_composition`），富集倍数与置信区间也用 R 出图。

### 5. 单倍型 / 亚基因组

- 单倍型：hap1/hap2 各自 ecc 区间先经 4.1 的种内共线性块映射到同一坐标系，再分「共享 / hap1 特有 / hap2 特有」。
- 小麦亚基因组：按染色体名（`1A`…`7D`）或 IWGSC 注释的亚基因组字段归类，计算每亚基因组的 ecc 密度（区间数 / 亚基因组长度）与长度分布。

### 6. 回并与汇总

以 `in/ecc_loci` 为左表，左连保守性、orthogroup、TE、亚基因组 → `out/{genome_key}_evolution.tsv.gz`；再按 genome_key 汇总各 summary 表。

## 九、运行前必查三件事

1. **染色体命名一致**：ecc BED、参考 fasta、注释三者 seqid 必须一致（Cryptomeria 需 `strip_version`；Amaranthus `1A` ↔ `CM*` 映射；与 eccAnnotation 的处理保持一致）。
2. **基因 ID 体系一致**：`gffread` 提的蛋白 ID 必须能回连到 `Nearest PromoterID`（Oryza 为 `Os…t…` 转录本 ID，Arabidopsis 为 `AT…`），否则 orthogroup 映射会大面积为空。
3. **先抽样**：先跑 Arabidopsis–Oryza + Tragopogon hap1–hap2 两组共线性与 TE intersect，确认映射率与富集结果合理，再扩到全物种。

## 十、交付物

1. `scripts/00_stage_inputs.sh`：软链参考、抽 ecc 位点
2. `scripts/01_make_proteomes.sh`：gffread 提蛋白（12 个物种）
3. `scripts/02_run_orthofinder.sh`：OrthoFinder + 物种树
4. `scripts/03_run_synteny.sh`：DIAMOND + MCScanX/JCVI（按配对清单）
5. `scripts/04_map_ecc_to_pairs.py`：区间跨物种映射与保守性判定
6. `scripts/05_te_intersect.sh`：per-locus TE + 背景富集
7. `scripts/06_te_age.sh`：第二期 TE 年龄（RepeatMasker `-a` 或 LTRharvest）
8. `scripts/07_haplotype_subgenome.py`：单倍型与小麦亚基因组比较
9. `scripts/08_merge_summary.py`：回并主表与汇总
10. `scripts/09_plot.R`：全部绘图（`00_theme.R`，三格式，不拼图）
11. `config/species_map.tsv`、`config/synteny_pairs.tsv`
12. `scripts/run_pipeline.sh`：先抽样验证 → 全物种

## 十一、验证

- `in/ecc_loci/*.tsv` 行数 = `eccAnnotation/out/summary_species.tsv` 的 `n_unique`（16 个逐一相等）。
- 蛋白组条数与注释中 CDS 数同量级；`gffread` 无 `*** WARNING: no CDS` 大面积缺失。
- OrthoFinder 的物种树拓扑与公认分类不矛盾（如 Cryptomeria 在被子植物之外）。
- 映射率合理：Arabidopsis–Oryza 的 ecc 区间可映射比例不应为 0，也不应接近 100%（远缘）。
- `conserved + species_specific + NA = 总数`。
- 每张图三格式齐全（`out/figures/*.{png,svg,pdf}`），且无拼图文件。
- TE 富集：随机背景的 TE class 分布应接近全基因组平均，偏离说明 shuffle 参数有问题。

## 十二、风险与默认处理

- **参考数据缺口**：cmnode 的 21 GB 副本缺 1 个 GFF（Cynodon）与 2 个 RepeatMasker（Cynodon、Solanum），开工前必须先按 3.2.1 同步；否则 Cynodon 会整段缺席、TE 组成少两个物种。
- **磁盘不再紧张**：主运行机 cmnode 有 272 TB 可用，`work/` 无需刻意压缩；但 lab65 `/data1` 只剩 654 GB，不要把工作目录放回去。
- **蛋白组缺口**：12 个物种需 gffread 提取，若某物种注释不含 CDS（如仅有 ncRNA），该物种不进入 OrthoFinder，并在汇总表标 `excluded_no_cds`。
- **小麦注释疑点**：eccAnnotation 中发现小麦 GTF 抽样以 rRNA/tRNA/ncRNA 为主、无 `protein_coding`，若确认如此，则**小麦的 orthogroup 与基因关联结论不可用**，需换完整 IWGSC 基因 GTF 重建；TE 与亚基因组层面的结论不受影响。
- **保守性判定依赖共线性质量**：远缘配对（Cryptomeria–Arabidopsis）块极少，`species_specific` 会被高估；报告须给出配对清单与各自的可映射比例，不可跨配对混算。
- **TE 年龄不可即得**：现有只有 `.gff3.gz`，无 `.out`；第二期需补算，且 μ 取值必须写明来源，否则年龄只能作相对比较。
- **Oryza 体量**：1780 万位点，TE intersect 与跨物种映射都要分块；映射抽样比例需在报告中标注。

## 十三、命名与版本约定

- 物种键统一用 eccAnnotation 的 `genome_key`；单倍型用 `_hap1`/`_hap2` 后缀，亚基因组用 `A/B/D` 前缀（小麦）。
- 坐标统一 **0-based half-open**；与 eccAnnotation、eccATAC 保持一致，不做 `±1` 转换。
- `NA` 表示无数据或该层次不适用（如无 RM 的 TE、非小麦的亚基因组），不可用其他物种/版本替代。

## 十四、首轮运行结果与推断（2026-12-13，cmnode）

> 运行目录：`/home/siyangming/PlanteccDNADB/eccEvolution`；
> 主表 `out/{genome_key}_evolution.tsv.gz`（16 个）、汇总表 12 张、图 14 套（PNG/SVG/PDF 各 42 个）均已生成。
> 本节只记录**已跑出的结果**与**可支持的推断**，并明确标注方法学限制；凡结论强度不足处不写成结论。
> 2026-12-14 更新：修复共线性映射方向 bug 并重跑（14.3）、补 LTR 年龄与 ecc 内 TE 年龄 vs 背景（14.10）、phyloP 保守性 pilot（14.11）、映射方向复核（14.9）。

### 14.1 数据规模

- 16 个 `genome_key` 共 **22,090,975** 个唯一 ecc 区间，其中 Oryza 17,804,043（80.6%）、Arabidopsis 1,480,301（6.7%）、Triticum 886,197、Solanum 869,502。
- 极小样本：Helianthus 36、Amaranthus hap1 883、Alopecurus 1,084；Amaranthus hap2 本轮无 ecc 位点（0）。
- 图（14 套，各 PNG/SVG/PDF）：`species_ecc_count`（对数轴位点数）、`conservation_upset`（conserved 位点按支持物种组合的 UpSet 图）、`orthogroup_recurrence`（全部关联 OG 的物种广度）、`orthogroup_enrichment_breadth`（356 个富集 OG 的物种广度）、`orthogroup_enrichment_volcano`（OR vs -log10 p_adj）、`orthogroup_enrichment_top`（最显著的 20 个 OG，带 symbol）、`orthogroup_ecc_association`（OG 内 ecc 关联基因比例 vs OR，虚线=背景 0.31）、`haplotype_compare_amaranthus`、`haplotype_compare_tragopogon`、`subgenome_wheat`、`te_class_composition`、`te_enrichment`、`te_age_ecc_vs_background`（全部物种合并的 ecc 内 vs 随机背景 LTR 年龄，15 物种平均密度）、`te_age_ecc_vs_background_species`（15 物种分格，单倍型已合并）、`te_age_ecc_vs_background_median`（每物种中位 LTR 年龄成对点）。

### 14.2 区间长度结构：两类检出机制

| 物种 | 中位长度分箱 (bp) | <1 kb 比例 | >10 kb 比例 |
|---|---|---|---|
| Cynodon_dactylon | 400 | 0.842 | 0.069 |
| Oryza_sativa | 400 | 0.804 | 0.141 |
| Daucus_carota | 400 | 0.780 | 0.041 |
| Nicotiana_benthamiana | 625 | 0.686 | 0.125 |
| Triticum_aestivum | 625 | 0.671 | 0.036 |
| Arabidopsis_thaliana | 625 | 0.636 | 0.035 |
| Solanum_lycopersicum | 1,750 | 0.370 | 0.173 |
| Alopecurus_myosuroides | 1,750 | 0.361 | 0.039 |
| Lycium_ruthenicum | 1,750 | 0.344 | 0.302 |
| Beta_vulgaris | 2,500 | 0.261 | 0.139 |
| Amaranthus_palmeri_hap1 | 2,500 | 0.253 | 0.112 |
| Cryptomeria_japonica | 6,250 | 0.348 | 0.451 |
| Artemisia_annua | >1e8 | 0.146 | 0.792 |
| Tragopogon_porrifolius_hap1 | >1e8 | 0.127 | 0.607 |
| Tragopogon_porrifolius_hap2 | >1e8 | 0.122 | 0.628 |

**推断**：物种间不是同一分布，而是明显分成两组——短读连接点型（Oryza/Daucus/Cynodon/Arabidopsis/Triticum，<1 kb 占 64–84%）与组装型（Artemisia、Tragopogon 两套单倍型 >10 kb 占 61–79%，Cryptomeria 45%）。**因此跨物种比较长度分布没有生物学意义，必须先按引擎分层**；`*_length_dist.tsv` 只作分层后的描述用，不用于"哪个物种 eccDNA 更长"的结论。

### 14.3 跨物种保守性（2026-12-14 修复方向翻转 bug 后重跑）

修复了 `scripts/04_map_ecc_to_pairs.py` 的两个 bug 后全量重跑：

1. **minus 块方向**：`collinearity` 的 minus 块内，源坐标升序时目标坐标降序；原实现只反转 b（`bx = bx[::-1]`）而未反转 a，插值轴不单调，映射结果为空表。现改为 `q = -a` 翻轴、对区间两端分别插值。
2. **基因列顺序**：alignment 里哪条染色体在前由 MCScanX 内部染色体名排序决定，不等于 `sp_a/sp_b`（实测 `Tragopogon hap1__hap2` 里 `CDXADE`/hap2 在前）。原实现按文件名顺序取基因，导致物种取反；现按基因属于哪套 gff 判定物种，chrom 也取自 gff。

重跑后（`summary_conservation.tsv`）：共线配对 12 组，块数 13–2,883。

| 物种 | 位点数 | conserved | species-specific | NA | frac_conserved |
|---|---|---|---|---|---|
| Cynodon_dactylon | 13,539 | 4,922 | 5,537 | 3,080 | **0.364** |
| Solanum_lycopersicum | 869,502 | 31,193 | 190,405 | 647,904 | 0.036 |
| Triticum_aestivum | 886,197 | 24,933 | 583,283 | 277,981 | 0.028 |
| Arabidopsis_thaliana | 1,480,301 | 6,105 | 86,003 | 1,388,193 | 0.004 |
| Oryza_sativa | 17,804,043 | 68,279 | 261,746 | 17,474,018 | 0.004 |
| Daucus_carota | 66,135 | 38 | 11,723 | 54,374 | 0.0006 |
| Helianthus_annuus | 36 | 1 | 8 | 27 | 0.028 |
| Lycium_ruthenicum | 682,561 | 0 | 272,605 | 409,956 | 0 |
| Nicotiana_benthamiana | 33,081 | 0 | 18,331 | 14,750 | 0 |
| Artemisia_annua | 50,639 | 0 | 10,230 | 40,409 | 0 |
| Tragopogon_porrifolius_hap1 / hap2 | 66,550 / 69,851 | 0 / 0 | 388 / 170 | 66,162 / 69,681 | 0 |
| Beta / Cryptomeria / Alopecurus / Amaranthus | — | 0 | 0 | 全部 | 0 |

关键事实：

1. 修复后 conserved 明显增加：Arabidopsis 2,334→6,105、Oryza 33,779→68,279、Solanum 24,807→31,193、Triticum 23,334→24,933、Cynodon 2,831→4,922（占比 20.9%→36.4%）。**"保守性只能定性"的旧结论作废**。
2. 空表消失：Tragopogon hap1↔hap2 映射 906/558（支持 494/291），Artemisia→Helianthus 110,550（支持 12,603）；Cryptomeria↔Arabidopsis 仍为 0（共线块仅 13、锚点不足），Cryptomeria 与 Alopecurus 仍无任何 conserved。
3. **NA 仍高**（Arabidopsis 93.8%、Oryza 98.1%、Triticum 31%）：MCScanX 只能映射带基因锚点的位点；Oryza 位点抽样 1/18（989,114 个参与映射）。
4. 仍有 5 个物种 conserved=0：Lycium（272,605 species_specific 但均为单物种支持）、Beta、Cryptomeria、Alopecurus、Amaranthus（无配对或锚点不足）。

**推断（中等强度）**：可映射位点中 conserved 比例总体仍低（0.4–3.6%），**eccDNA 以物种特异为主**的方向不变；但 Cynodon 36.4% 与 Solanum/Triticum 的 2.8–3.6% 足以支持"存在少量跨物种保守热点，且禾本科近缘间共享度更高"。引用时必须给出各配对可映射比例，**不可跨配对混算**。

### 14.4 单倍型与小麦亚基因组

- Amaranthus：hap1 883 个位点，hap2 无位点 → 共享 0、未映射 883，**不可比较**。
- Tragopogon：hap1 66,550 vs hap2 69,851，位点数相当；修复后 hap1→hap2 可映射 906（支持 494）、hap2→hap1 可映射 558（支持 291），但两方向都只落在 `species_specific`（388 / 170），没有位点达到 conserved 阈值（单倍型被视为同一物种，需 ≥2 个物种支持）。**单倍型间共享比例仍不可定量**，需在 04 中把 hap1/hap2 视作同一物种的两套组装单独统计。
- 小麦 A/B/D：60.9 / 61.8 / 62.9 loci·Mb⁻¹（unassigned 35.7），三者差异 <3.3%。

**推断**：小麦三个亚基因组的 eccDNA 密度基本一致，**没有亚基因组偏好**；这与其 TE 含量差异（B > A > D 的常见格局）不相关，提示 eccDNA 产生量在该尺度上不由亚基因组身份决定。单倍型层面本轮**没有可用结论**。

### 14.5 TE 组成与富集：eccDNA 相对"避开"主流 LTR 反转座子

有 RepeatMasker 注释的 6 个参考（其余 10 个 `te_class = NA`）：

| 物种 | TE 命中比例 | 主要 class（占该物种 TE 命中比例） |
|---|---|---|
| Solanum_lycopersicum | 0.918 | rRNA 0.314、Unknown 0.208、LTR/Gypsy 0.144、LINE/L1 0.133 |
| Beta_vulgaris | 0.817 | Unknown 0.342、LTR/Gypsy 0.147、LTR/Copia 0.113 |
| Arabidopsis_thaliana | 0.496 | Unknown 0.125、Simple_repeat 0.107、rRNA 0.078、LTR/Gypsy 0.069 |
| Daucus_carota | 0.476 | Unknown 0.190、LTR/Gypsy 0.095、LTR/Copia 0.075 |
| Cynodon_dactylon | 0.334 | Unknown 0.155、LTR/Gypsy 0.056、Simple_repeat 0.053 |
| Amaranthus_palmeri_hap1 | 0（无有效 RM 命中） | — |

富集（背景＝同染色体 shuffle 区间，43 个 class）：

- **12 个 class 在 ≥3 个物种显著缺失**（p_adj<0.05, fold<1）：`LTR/Gypsy`（5/5 物种缺失，中位 0.54×）、`LTR/Copia`（5/5，0.60×）、`Unknown`（5/5，0.41×）、`LINE/L1`（4/5，0.53×）、`RC/Helitron`、`Low_complexity`、`DNA/hAT-Ac`、`DNA/hAT-Tip100`、`DNA/MULE-MuDR`、`DNA/CMC-EnSpm`、`LINE/L1-Tx1`、`LTR/Unknown`。
- **没有任何 class 在 ≥3 个物种显著富集**；例外是 `rRNA`（中位 6.74×，4 物种中 2 个显著、1 个显著缺失）与 `SINE/5S`（10.49×，仅 1 物种）。

**推断**：

1. eccDNA 位点在基因组上**系统性偏离**长末端反转座子（Gypsy/Copia）与低复杂度区，更接近基因/调控区。这与"eccDNA 多起源于基因区、TSS 附近"的文献格局一致。
2. Solanum 的 rRNA 31.4%、`rRNA` 富集 6.7×，提示**核糖体基因簇（NOR）是部分物种的 eccDNA 热点**；但 rDNA 是多拷贝串联重复，短读多重比对也能伪造出"位点"，**必须先用 read-level 支持度排除 multi-mapping 假阳性**，才能把 rRNA 热点写成结论。
3. shuffle 背景只固定染色体、不固定基因密度/GC，因此"缺失"幅度可能被高估；方向可信，倍数不宜直接引用。

### 14.6 同源基因家族：356 个 orthogroup 显著富集

- 输入 17 套蛋白组（15 物种；Tragopogon hap1/hap2 与小麦 A/B/D 均在列），OrthoFinder 得 **53,713 个 orthogroup**。
- 其中 **24,254 个（45.2%）至少关联 1 个 ecc 位点**；OG 分配率按物种：Triticum 93.5%、Cynodon 92.9%、Solanum 82.3%、Beta 67.6%、Arabidopsis 49.0%、Oryza 42.7%。
- 检验：基因水平 2×2 单侧超几何（Bonferroni）→ **356 个 OG 显著富集**（p_adj<0.05，OR 1.44–∞），**0 个显著缺失**。
- 富集 OG 的物种广度：仅 1 个物种 120 个、2–4 个物种 140 个、5–15 个物种 67 个、**16–17 个物种 43 个**（其中 29 个在全部 17 套中出现）。富集 OG 的 `n_ecc_genes` 中位 35，而全部关联 OG 仅 6。
- 代表：`OG0000167`（8 物种，243/272 个基因关联 ecc，OR 23.2）、`OG0012582`（5 物种，20/21，OR 55.2）、`OG0003651`（6 物种，49/55，OR 22.5）；极端 OR=∞ 的 OG（如 `OG0004913` 46/46）表示该家族**全部成员**都落在 ecc 位点附近。
- 对应图件：`orthogroup_recurrence`（24,254 个关联 OG 的物种广度）、`orthogroup_enrichment_breadth`（356 个富集 OG 的物种广度，呈**双峰**：单物种 120 个 + 16–17 物种 43 个）、`orthogroup_enrichment_volcano`（2,626 个 OR=∞ 的 OG 在图上封顶于 300）、`orthogroup_enrichment_top`（最显著的 20 个 OG，同时给出 OR、物种广度与 OG 内关联基因比例）。

**推断**：

1. 反复出现的家族多为**高拷贝/串联家族**——OR 极高且"OG 内几乎全部基因都关联 ecc"，说明 eccDNA 形成与基因家族的拷贝数、串联阵列结构耦合，而不是与某个特定功能类别耦合。
2. 120 个单物种富集家族更像各物种特有的近期扩增；29 个 17 物种全保守的富集家族才可能是"跨物种共有的 ecc 易感家族"，是后续做功能注释的优先对象。
3. **当前 OG 只有编号、没有功能描述**，还无法回答"哪些基因家族"这个问题；需把 OG 内 Arabidopsis（TAIR）与 Oryza（RAP-DB）成员映射到基因描述后再解释。

### 14.7 影响结论强度的限制（写作时必须带上）

1. **保守性层**：方向/列序 bug 已修复并重跑（14.3）；仍有两个限制——NA 占比 31–98%（基因间/重复区位点无锚点；Oryza 抽样 1/18），以及 5 个物种 conserved=0（缺配对或锚点不足）。引用 conserved 比例须同时给出可映射比例。
2. **TE 层只覆盖 6/15 个参考**；TE 年龄已用 LTRharvest+LTRdigest 完成（14.10），但 RepeatMasker divergence 年龄（方案 A）未做。
3. **`ecc_class`（single_source/multi_copy/multi_source）尚未回并**，主表该列全为 `NA`，因此无法按结构类型分层比较。
4. **富集检验改为单侧**（方向：富集），不再报告双侧 p；若要"缺失"结论，需另做反向单侧检验（当前 43 个缺失来自 fold<1 且双侧阈值，两者口径不同，正文中不要混用）。
5. 小麦 GTF 的 protein_coding 疑点未彻底排除，但本轮 OG 分配率达 93.5%，说明基因 ID 可用；仍建议用完整 IWGSC 注释复核。

### 14.8 下一步优先级

1. ~~修 hap1↔hap2 与 Artemisia↔Helianthus 的映射~~ **已完成（2026-12-14）**：修复 `04` 的 minus 方向与基因列顺序 bug 后重跑，见 14.3 / 14.9。遗留：要把 hap1/hap2 当作同一物种的两套组装单独统计，才能给出单倍型共享比例。
2. 对 356 个富集 OG（尤其 29 个全保守）做 TAIR/RAP-DB 功能注释，产出"家族名 + 物种广度 + OR"表，替代目前只有 `OGxxxxxxx` 的版本。
3. 回并 `ecc_class`，再按 single/multi-copy 分层重做 TE 富集与保守性。
4. 第二期 TE 年龄：**方案 B（LTRharvest+LTRdigest）已完成**（14.10，17 套基因组 / 1.74M LTR）；方案 A（RepeatMasker -a）仍未做——cmnode 已装 RepeatMasker 4.2.4（rmblast/hmmer/trf），Dfam 4.0 已从 lab65 拷贝 `famdb`（curated + uncurated.0，31,501 条 curated 共识，`famdb.py info` 正常，小片段测试通过），仍缺 `dfam40.uncurated.consensus.1.h5`（lab65 的 1.25 GB 副本 md5 与官方不符；官方 4.13 GB，cmnode 直连 dfam.org 约 30 KB/s，暂缓）。
5. 取 rRNA / SINE/5S 命中位点，用 read-level 支持度（`support`、read_number）过滤 multi-mapping 假阳性，再决定是否把"rDNA 热点"写进正文。
6. 把 phyloP 保守性 pilot 从 Chr1 扩到全染色体（`in/tracks/` 已有 Ath / Osj 轨道，1.2–1.9 GB，未放进本地产出）；同时核对"ecc 区间合并后覆盖 78–100% 基因组"对各类基于重叠的分析（TE 年龄、TE 组成）的影响。

### 14.9 映射方向复核（2026-12-14）

- `out/review/mapping_orientation_test.tsv`（远端归档在 `work/evolution_review/`）：Tragopogon hap1↔hap2 的 31/31 个共线块、Artemisia↔Helianthus 的 1354/1359 块全部方向翻转。方向翻转后，hap1→hap2 可映射 671 个位点（416 支持，0.62%），Artemisia→Helianthus 可映射 44,059 个（14,400 支持，32.7%）。
- 结论：12-13 报告中"Tragopogon 共享 0 / Artemisia↔Helianthus 空表"是方向 bug 造成的技术假象，不是生物学结果。
- 复核同时发现 MCScanX alignment 的基因列顺序与 `sp_a/sp_b` 不一致（见 14.3 第 2 条），已一并修复进 `04_map_ecc_to_pairs.py`。

### 14.10 全基因组 LTR 年龄与 ecc 内 TE 年龄 vs 背景（2026-12-14）

**A. 全基因组 LTR 年龄（`06_te_age.sh`，LTRharvest + LTRdigest，17 套基因组）**

- 1,738,646 条 LTR；`age_myr = (1 − ltr_similarity/100) / (2 × 7e-9)`（μ 全物种统一取 7e-9/世代/碱基，写作时须注明来源）；divergence 上限 0.15 → 年龄在 10.71 Myr 截断。
- 中位年龄（Myr）：Artemisia 2.04、Helianthus 2.24、Tragopogon hap1/hap2 2.39、Amaranthus hap1/hap2 2.4、Alopecurus 3.06、Daucus 3.46、Triticum 4.00、Oryza 4.28、Beta 4.34、Lycium 4.46、Cynodon 4.97、Cryptomeria 5.54、Arabidopsis 5.70、Solanum 5.77、Nicotiana 5.82。
- 逐 LTR 表 `out/te_age_dist.tsv`（155 MB，已同步本地）；按染色体计数在 `out/te_ltr_counts.tsv`。旧的 17 格 `te_age_distribution` 图已被下面三张图取代并删除。

**B. ecc 内 TE 年龄 vs 同长度随机背景（`11_te_age_ecc.py`）**

- 不能直接拿"不与 ecc 重叠的 LTR"做背景：合并后 ecc 区间覆盖 78–100% 基因组（Arabidopsis 99.6%、Oryza 99.8%、Solanum 100%、Triticum 99.9%、Nicotiana 98.4%、Tragopogon 97%、Cryptomeria 95.2%、Cynodon 91.9%、Daucus 91.3%、Artemisia 86.6%、Beta 77.9%；仅 Alopecurus 41%、Amaranthus 28%、Helianthus 5%），基因组中几乎不存在"ecc 外"的 LTR。
- 采用与 phyloP pilot 一致的**同染色体、同长度随机背景**：ecc 位点只取长度 ≤10 kb（与 04 的支持判定阈值一致）；背景为抽自非 ecc 区域的同长度随机窗口；单倍型合并到物种后统计。
- 中位年龄（Myr，ecc vs 背景）：
  - ecc 显著更老：Nicotiana 7.46 vs 6.11、Tragopogon 3.15 vs 2.26、Artemisia 2.86 vs 1.86、Triticum 4.04 vs 3.80、Lycium 4.79 vs 4.40、Solanum 5.94 vs 5.66、Beta 4.46 vs 4.26（MWU p<0.05）
  - ecc 显著更年轻：Oryza 4.27 vs 5.86、Alopecurus 2.29 vs 2.59
  - 无显著差异：Daucus 3.39 vs 3.37、Cynodon 4.48 vs 4.69、Cryptomeria 5.20 vs 5.33、Helianthus（LTR 太少）、Amaranthus 1.97 vs 2.17
  - Arabidopsis：ecc 覆盖 98.9%，非 ecc 窗口不足，退回随机窗口，两组相同（5.70 vs 5.70），**无对照意义**
- 图件（各 PNG/SVG/PDF）：`te_age_ecc_vs_background`（全部 15 物种合并成一张：各物种密度归一后等权平均，ecc 曲线整体右移）、`te_age_ecc_vs_background_species`（15 格，单倍型已合并）、`te_age_ecc_vs_background_median`（物种中位年龄成对点）。表 `out/te_age_ecc_vs_bg.tsv`、绘图样本 `out/te_age_ecc_vs_bg_samples.tsv.gz`。
- **推断**：多数物种 ecc 位点内的 LTR 偏老（中位 +0.1–1.3 Myr），提示 eccDNA 更常落在较古老的重复区；Oryza 反向（偏年轻）。必须同时声明的限制：LTRharvest 只检出完整 LTR（age ≤10.71 Myr 截断）；μ 为全局假设；背景为随机非 ecc 窗口，未控制局部 GC/基因密度；ecc 覆盖 89–99% 的物种对照被稀释（Oryza 背景仅 1,697 条 LTR）。因此只作方向性线索，不作定量结论。

### 14.11 phyloP 保守性 pilot（Oryza Chr1 / Arabidopsis Chr1，2026-12-14）

- 脚本 `10_conservation_track.py` + `10b_plot_conservation_pilot.R` + `10c_wilcoxon_box.R`；结果在 `out/conservation/`（3 个目录：`test_Oryza_Chr1`、`pilot_Oryza_Chr1`、`pilot_Ath_Chr1_le1Mb`；原 `pilot_Oryza_Chr1_le1Mb` 已删除）。
- 方法：把 phyloP 逐碱基 track 投到 ecc 位点（20 万位点）与 50,000 个同染色体同长度随机背景；指标为区间内正分碱基比例 `frac_gt_0` 与 `mean_phylop`。
- **Oryza Chr1**（`in/tracks/Osj_PhyloP_1based.parquet`）：ecc 位点 `frac_gt_0` 中位 0.7322 vs 背景 0.7181（+0.014）。按引擎：CIRCexplorer2 0.7368（+0.0187，p=2.3e-79）、CircleFinder 0.7258（+0.0077，p=1.2e-20）、find_circ 不显著。mean phyloP 0.138 vs 0.150（长区间覆盖不足、负分拉低，以 frac_gt_0 为准）。
- **Arabidopsis Chr1**（`in/tracks/Ath_PhyloP.bedGraph.gz`）：ecc 位点 `frac_gt_0` 中位 0.6885 vs 背景 0.6560（+0.032）。按引擎：CIRCexplorer2 +0.034（p≈0）、CircleFinder +0.047、find_circ +0.047、**Flye −0.011**（p=5.2e-5）、MulsegFullJunction −0.086、OnesegJunction 无差异。mean phyloP 0.530 vs 0.417。
- **推断**：短读连接点型引擎（CIRCexplorer2 / CircleFinder / find_circ）的 ecc 位点比同长度随机背景略偏保守（正分碱基比例高 1–5 个百分点），效应小但极显著；组装/长读型（Flye、Oneseg）无此偏向甚至略低。方向支持"eccDNA 偏基因/调控区"，但仅为 1 号染色体 pilot，不能外推到全基因组。
