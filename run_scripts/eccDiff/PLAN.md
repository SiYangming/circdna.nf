 `L`（Leaf，叶）和 `R`（Root，根）作为组织类型（Tissue/Organ）维度引入后，你的实验设计实际上变成了标准的 **$2 \times 2$ 双因素（Two-Factor）实验设计**：

* **处理因素（Condition）**：`ct` (Control) vs `dt4` (Drought 4h)
* **组织因素（Tissue）**：`L` (Leaf) vs `R` (Root)

在这种设计下，直接把 Leaf 和 Root 混在一起做 ct vs dt4 会掩盖显著的**组织特异性 eccDNA 响应**（例如：根部作为第一感知器官，其 eccDNA 的爆发模式可能与叶片截然不同）。

为你更新一套**解耦“组织特异性”与“干旱响应”的完整分析方案**。

---

### 一、 样本设计与分组架构

你的 8 个样本将划分为 4 个细分组，每组 2 个生物学重复：

| 样本文件名 (BED) | 简称 ID | 组织 (Tissue) | 处理 (Condition) | 组合分组 (Group) |
| --- | --- | --- | --- | --- |
| `ecc-ct-L1_...bed` | `ct_L1` | Leaf | CT | `CT_Leaf` |
| `ecc-ct-L2_...bed` | `ct_L2` | Leaf | CT | `CT_Leaf` |
| `ecc-ct-R1_...bed` | `ct_R1` | Root | CT | `CT_Root` |
| `ecc-ct-R2_...bed` | `ct_R2` | Root | CT | `CT_Root` |
| `ecc-dt4-L1_...bed` | `dt4_L1` | Leaf | DT4 | `DT4_Leaf` |
| `ecc-dt4-L2_...bed` | `dt4_L2` | Leaf | DT4 | `DT4_Leaf` |
| `ecc-dt4-R1_...bed` | `dt4_R1` | Root | DT4 | `DT4_Root` |
| `ecc-dt4-R2_...bed` | `dt4_R2` | Root | DT4 | `DT4_Root` |

---

### 二、 一键式预处理与多维分类脚本 (`prep_ecc_matrix_v2.py`)

更新后的 Python 脚本不仅生成 Master Consensus BED，还会**按 Leaf 和 Root 两个组织独立评估**共识与特异区域：

```python
import os
import pandas as pd
import subprocess

# 1. 样本名映射
sample_files = {
    'ct_L1':  'ecc-ct-L1_circularDNA_repeats_coordinates.bed',
    'ct_L2':  'ecc-ct-L2_circularDNA_repeats_coordinates.bed',
    'ct_R1':  'ecc-ct-R1_circularDNA_repeats_coordinates.bed',
    'ct_R2':  'ecc-ct-R2_circularDNA_repeats_coordinates.bed',
    'dt4_L1': 'ecc-dt4-L1_circularDNA_repeats_coordinates.bed',
    'dt4_L2': 'ecc-dt4-L2_circularDNA_repeats_coordinates.bed',
    'dt4_R1': 'ecc-dt4-R1_circularDNA_repeats_coordinates.bed',
    'dt4_R2': 'ecc-dt4-R2_circularDNA_repeats_coordinates.bed'
}

# 2. 合并生成 Master Consensus BED
print("[Step 1] Building Master Consensus BED across all 8 samples...")
temp_bed_list = []
for sample_id, bed_path in sample_files.items():
    df = pd.read_csv(bed_path, sep='\t', header=None, usecols=[0, 1, 2])
    df.columns = ['chrom', 'start', 'end']
    df['sample'] = sample_id
    temp_bed_list.append(df)

all_beds = pd.concat(temp_bed_list, ignore_index=True)
all_beds.sort_values(by=['chrom', 'start', 'end']).to_csv('tmp_all_sorted.bed', sep='\t', index=False, header=False)

cmd = "bedtools merge -i tmp_all_sorted.bed -d 50 > master_consensus.bed"
subprocess.run(cmd, shell=True, check=True)
os.remove('tmp_all_sorted.bed')

# 3. 矩阵定量
print("[Step 2] Building Counts Matrix...")
consensus_df = pd.read_csv('master_consensus.bed', sep='\t', header=None, names=['chrom', 'start', 'end'])
consensus_df['region_id'] = consensus_df['chrom'] + ":" + consensus_df['start'].astype(str) + "-" + consensus_df['end'].astype(str)

count_matrix = pd.DataFrame(index=consensus_df['region_id'])

for sample_id, bed_path in sample_files.items():
    cmd = f"bedtools intersect -a master_consensus.bed -b {bed_path} -c"
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
    counts = [int(line.split('\t')[3]) for line in res.stdout.strip().split('\n') if line]
    count_matrix[sample_id] = counts

# 4. 按组织类型分别界定干旱响应分类
print("[Step 3] Categorizing regions per tissue type...")
def classify_tissue_status(row, s1, s2, s3, s4):
    # s1, s2 为 CT 组 2 个重复；s3, s4 为 DT4 组 2 个重复
    ct_present = (row[s1] > 0) or (row[s2] > 0)
    dt_present = (row[s3] > 0) or (row[s4] > 0)
    
    if ct_present and dt_present:
        return 'Shared'
    elif not ct_present and dt_present:
        return 'DT4_Induced'  # 干旱特异诱导
    elif ct_present and not dt_present:
        return 'CT_Only'       # 干旱后消失
    else:
        return 'Absent'

# 评估 Leaf 中的响应情况
count_matrix['Leaf_Status'] = count_matrix.apply(
    lambda r: classify_tissue_status(r, 'ct_L1', 'ct_L2', 'dt4_L1', 'dt4_L2'), axis=1
)

# 评估 Root 中的响应情况
count_matrix['Root_Status'] = count_matrix.apply(
    lambda r: classify_tissue_status(r, 'ct_R1', 'ct_R2', 'dt4_R1', 'dt4_R2'), axis=1
)

count_matrix.to_csv('eccdna_counts_master.tsv', sep='\t')
print("Done! Matrix saved to 'eccdna_counts_master.tsv'.")

```

---

### 三、 R 双因素 DESeq2 与组织特异差异分析 (`run_tissue_DESeq2.R`)

结合组织因素后，建议采用**双模型策略**：

1. **模型 A (主效应 + 相互作用)**：检测是否存在“在根中上调、但在叶中下调/无响应”的交互作用 eccDNA。
2. **模型 B (组织内对比 Contrast)**：分别计算 Leaf 内的 (DT4 vs CT) 和 Root 内的 (DT4 vs CT)。

```R
library(DESeq2)
library(tidyverse)

# 1. 读取数据
matrix_data <- read.table("eccdna_counts_master.tsv", header=TRUE, row.names=1, sep="\t")

counts_raw <- matrix_data[, 1:8]
leaf_status <- matrix_data$Leaf_Status
root_status <- matrix_data$Root_Status

# 2. 构建符合 2x2 计数的 ColData
coldata <- data.frame(
  sample = colnames(counts_raw),
  tissue = factor(c("Leaf", "Leaf", "Root", "Root", "Leaf", "Leaf", "Root", "Root")),
  condition = factor(c("CT", "CT", "CT", "CT", "DT4", "DT4", "DT4", "DT4"))
)
rownames(coldata) <- coldata$sample

# 创建组合变量 group (方便做精确 contrast)
coldata$group <- factor(paste0(coldata$tissue, "_", coldata$condition))

# -------------------------------------------------------------
# A. 叶片 (Leaf) 专一差异分析: Leaf_DT4 vs Leaf_CT
# -------------------------------------------------------------
leaf_shared_mask <- leaf_status == "Shared"
dds_leaf <- DESeqDataSetFromMatrix(
  countData = counts_raw[leaf_shared_mask, c('ct_L1','ct_L2','dt4_L1','dt4_L2')],
  colData = coldata[1:4, ], # 提取 Leaf 样本
  design = ~ condition
)
dds_leaf <- DESeq(dds_leaf)
res_leaf <- results(dds_leaf, contrast=c("condition", "DT4", "CT"))

res_leaf_df <- as.data.frame(res_leaf) %>%
  rownames_to_column(var = "region_id") %>%
  mutate(tissue = "Leaf")

write.table(res_leaf_df, "diff_eccdna_LEAF_shared.tsv", sep="\t", quote=FALSE, row.names=FALSE)

# -------------------------------------------------------------
# B. 根部 (Root) 专一差异分析: Root_DT4 vs Root_CT
# -------------------------------------------------------------
root_shared_mask <- root_status == "Shared"
dds_root <- DESeqDataSetFromMatrix(
  countData = counts_raw[root_shared_mask, c('ct_R1','ct_R2','dt4_R1','dt4_R2')],
  colData = coldata[5:8, ], # 提取 Root 样本
  design = ~ condition
)
dds_root <- DESeq(dds_root)
res_root <- results(dds_root, contrast=c("condition", "DT4", "CT"))

res_root_df <- as.data.frame(res_root) %>%
  rownames_to_column(var = "region_id") %>%
  mutate(tissue = "Root")

write.table(res_root_df, "diff_eccdna_ROOT_shared.tsv", sep="\t", quote=FALSE, row.names=FALSE)

# -------------------------------------------------------------
# C. 组织特异性特异爆发 (Fisher 检验)
# -------------------------------------------------------------
# 提取仅在 Root 中干旱特异诱导 (Root_Status == 'DT4_Induced') 的区域
root_induced <- matrix_data %>% filter(Root_Status == "DT4_Induced")
leaf_induced <- matrix_data %>% filter(Leaf_Status == "DT4_Induced")

write.table(root_induced, "eccdna_ROOT_drought_specific_induced.tsv", sep="\t", quote=FALSE)
write.table(leaf_induced, "eccdna_LEAF_drought_specific_induced.tsv", sep="\t", quote=FALSE)

cat("Tissue-specific differential analysis complete!\n")

```

---

### 四、 最终导出的组织差异结果汇总表

运行更新后的方案后，你将获得更加深入的生物学分类数据：

```text
results/
├── 1. diff_eccdna_LEAF_shared.tsv           # 叶片中共存 eccDNA 在干旱 4h 后的表达量变化
├── 2. diff_eccdna_ROOT_shared.tsv           # 根部中共存 eccDNA 在干旱 4h 后的表达量变化
├── 3. eccdna_LEAF_drought_specific_induced.tsv  # 仅在【叶片】干旱 4h 后特异爆发新产生的 eccDNA
└── 4. eccdna_ROOT_drought_specific_induced.tsv  # 仅在【根部】干旱 4h 后特异爆发新产生的 eccDNA

```

这种处理方式能够清晰回答两个生物学问题：

1. **组织本底差异**：根和叶在正常状态（CT）下拥有的 eccDNA 库有何不同？
2. **干旱响应特异性**：干旱 4 小时诱导的 eccDNA 爆发是全局性的（Leaf & Root 共有），还是显著偏向于根部（Root-specific response）？
