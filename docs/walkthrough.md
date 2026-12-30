# MDCK 细胞成瘤性单细胞测序预实验分析与可复用管线交付报告

本次预实验围绕你即将开展的 **MDCK 成瘤性强/中/弱（各 1 株定型亚克隆 × 3 管平行复苏）+ 共同亲本（n=1）** 10 样本单细胞测序课题，基于 **5 套真实公开犬源 MDCK 数据集**完成了端到端实测分析，并交付了一套通过合成 10 样本回归测试的 **Python 可复用单细胞分析管线**与**稀有亚群测序设计指南**。

---

## 一、核心交付物与工程清单

所有脚本、参考资源、分析表格和 300-DPI 出版级图表均保存在本仓库根目录（原始与处理数据通过 `.gitignore` 排除，可运行对应脚本本地复现）：

| 模块 | 核心文件 | 验证状态与产出 |
| :--- | :--- | :--- |
| **犬-人双 ID 注释库** | [00_build_canine_resources.py](../scripts/00_build_canine_resources.py) → [canine_gene_annotation.tsv](../resources/canine_gene_annotation.tsv) | **62,072** 犬源基因（合并 `CanFam3.1.104` + `ROS_Cfam_1.0.113`），`CanFam3.1` 蛋白编码基因人源同源率 **86.8%**（14,945 严格 1:1），精确注释 **38** 个犬 chrMT 基因；**2,997** 个 UniProt 细胞表面膜蛋白（313 个 CD 抗原）。 |
| **5 套公开犬源数据** | [01_download_public_data.py](../scripts/01_download_public_data.py) | `GSE164488`（24 样本 RNA-seq）、`PMC11649150`（WT vs Bcl-xL KO 实测裸鼠成瘤 RNA-seq）、`GSE14837`（早/晚代次 MDCK 芯片）、`GSE85534`（Fresh vs Cryo MDCK 单细胞）、`GSE214938/GSM6618605`（犬源 MDCK 10x 3' 原始矩阵）。 |
| **Bulk 多队列与三层标志物** | [02_bulk_multicohort_analysis.py](../scripts/02_bulk_multicohort_analysis.py) → [mdck_biomarker_panel_3tiers.xlsx](../results/tables/mdck_biomarker_panel_3tiers.xlsx) | 跨队列零冲突共识基因（高成瘤 **918**、低成瘤 **1,155**）；冻存复苏黑名单 **962** 基因；Tier 1 表面膜蛋白 **60**、Tier 2 qPCR QC **50**、Tier 3 上游通路/TF **25**；Fig 1–3。 |
| **犬源 10x 单细胞 4 维实测** | [03_scrna_pilot_rare_subpops.py](../scripts/03_scrna_pilot_rare_subpops.py) → `data/processed/gsm6618605_mdck_uninfected_analyzed.h5ad`（本地运行 `scripts/03` 生成，未纳入 Git 追踪） | **2,611** 个洁净未感染犬源 MDCK 单细胞；双轨细胞周期解耦 + 4 维稀有亚群检测 + 犬 1–38 & X 染色体 `infercnvpy` 核型亚克隆；Fig 4–6。 |
| **未来 10 样本可复用管线** | [04_future_mdck_scrna_pipeline.py](../scripts/04_future_mdck_scrna_pipeline.py) + [future_samples_manifest.csv](../templates/future_samples_manifest.csv) + [pipeline_config.yaml](../templates/pipeline_config.yaml) | 内置三层防伪重复框架与 4 维稀有亚群扫描器，经 [test_future_pipeline_synthetic.py](../tests/test_future_pipeline_synthetic.py) 全项断言通过。 |
| **稀有亚群测序效能指南** | [05_power_calc_and_report.py](../scripts/05_power_calc_and_report.py) → [sequencing_design_power_table.csv](../results/tables/sequencing_design_power_table.csv) | 二项分布 95% 把握度细胞数/深度精确计算表 + Fig 7 效能曲线。 |

---

## 二、多队列 Bulk 分析关键生物学发现与三层标志物面板

### 1. 跨队列一致性图景与关键“增殖-成瘤背离（Go-or-Grow）”警示

![Multi-Cohort Canine MDCK Bulk Transcriptome Analysis](../results/figures/fig1_bulk_multicohort_overview.png)

![Conserved Pathways, Upstream Regulators & Tier-1 Surfaceome Panel](../results/figures/fig2_pathways_tf_and_3tier_markers.png)

1. **亚株内在成瘤倾向可在相同培养条件下清晰显现（Fig 1A–B）**：在 `GSE164488` 未处理的相同培养条件下，经典高成瘤亲本 `MDCK-NBL2`（ATCC CCL-34）相对上皮稳态亚株 `MDCK-II` 已有 **2,039 个显著差异基因**（FDR<0.05, |log2FC|≥1），且 PC1（66.7% 方差）直接按 `MDCK-II 上皮 → MDCK-II 部分 EMT → MDCK-NBL2 基线 → MDCK-NBL2 完全 EMT` 有序排列。`MDCK-NBL2` 基线显著高表达 `PROM1/CD133`（+7.19, 146 倍）、`SERPINE1`（+3.75）、`FN1`（+3.12）、`FZD2`（+3.06）、`EGFR`（+1.22）和抗凋亡核心 `BCL2L1/Bcl-xL`（+0.96），而低成瘤 `MDCK-II` 高表达经典上皮紧密连接蛋白 `CLDN2`。
2. **重要发现——“增殖周期 ≠ 成瘤性”的 Go-or-Grow 悖论（Fig 2A–B）**：MSigDB Hallmark GSEA 与 CollecTRI 调控推断在 3/4 个独立对比（`3-Tier EMT`、`WT vs Bcl-xL KO`、`Late vs Early Passage`）中一致观察到 **`E2F Targets`（NES = −2.10 至 −3.70）与 `G2-M Checkpoint`（NES = −1.92 至 −3.36）以及上游 `E2F1/3/4` 活性呈负向富集**！连经典增殖标志 `MKI67`、`TOP2A` 在实测裸鼠高成瘤 WT 相对低成瘤 Bcl-xL KO（`PMC11649150`）中均反而偏低（−1.32, −2.30）。
   > [!IMPORTANT]
   > **对后续单细胞实验的直接启示**：切忌仅用增殖速率或 `MKI67/TOP2A` 来判断单细胞成瘤风险。真正跨队列稳定驱动 MDCK 体内成瘤性的核心程序是 **EMT/ECM 重塑 + 缺氧/pH 适应（`Hypoxia` / `CA12`）+ 抗线粒体凋亡/失巢存活（`BCL2L1` / `EGFR` / `FZD2` / `ITGB3`）+ 干性可塑性（`PROM1/CD133`）**。这从实证上证明了采用**双轨细胞周期策略**的必要性。

### 2. 应用导向的三层候选分子标志物清单（已过滤细胞周期与冻存敏感基因）

完整表格见 [mdck_biomarker_panel_3tiers.xlsx](../results/tables/mdck_biomarker_panel_3tiers.xlsx) 及分表 CSV。

#### Tier 1：细胞表面膜蛋白标志物（FACS 流式分选稀有亚群面板）
来自 [tier1_surfaceome_facs_markers.csv](../results/tables/tier1_surfaceome_facs_markers.csv)（严格要求 UniProt 质膜/胞外域或 CD 抗原、非周期、非冻存敏感、跨队列零冲突、组内低 CV）：

| 极性方向 | 候选基因（犬/人） | CD 抗原 | 一致队列数 | NBL2 vs II | 3-Tier 斜率 | WT vs KO (裸鼠) | Late vs Early | 生物学意义与分选价值 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **高成瘤富集** | **`ENTPD3`** (`CD39L3`) | Yes | **4/4** | +0.74 | +0.60 | +1.29 | +1.00 | 胞外核苷酸酶，4 队列全一致上调，高丰度易检测 |
| **高成瘤富集** | **`CA12`** | No (胞外域) | **4/4** | +1.68 | +1.30 | +2.02 | +1.27 | 膜结合碳酸酐酶 XII，缺氧/微环境酸化耐受核心表面蛋白 |
| **高成瘤富集** | **`FZD2`** | No (胞外域) | **4/4** | +3.06 | +0.71 | +1.09 | +0.48 | 非经典 Wnt/EMT 受体，已知驱动上皮恶性转化与侵袭 |
| **高成瘤富集** | **`F11R`** (`CD321`/JAM-A) | Yes | **4/4** | +0.52 | +0.41 | +0.52 | +0.47 | 跨膜连接粘附分子，4 队列稳健上调 |
| **高成瘤富集** | **`PROM1`** (`CD133`) | Yes | **3/4** | **+7.19** | −0.12 | **+2.63** | +0.89 | 经典肿瘤干细胞表面标志物，在 NBL2 与高成瘤 WT 均极强富集 |
| **高成瘤富集** | **`TNFSF10`** (`CD253`/TRAIL) | Yes | **3/4** | +1.15 | +0.18 | +1.84 | +0.58 | 表面配体，3 队列强上调 |
| **高成瘤富集** | **`ITGB3`** (`CD61`/整合素 β3) | Yes | **3/4** | −0.12 | +0.78 | +0.53 | +0.62 | 失巢凋亡抵抗与 ECM 粘附切换核心整合素 |
| **高成瘤富集** | **`SDC1`** (`CD138`)* | Yes | **3/4** | +1.94 | +0.91 | +0.81 | +0.18 | 跨膜硫酸乙酰肝素蛋白聚糖，超高表达且严格单调 |
| **低成瘤富集** | **`SLC1A1`** | No | **3/4** | **−6.64** | −0.29 | −1.89 | −0.75 | 肾小管上皮分化特征转运体，低成瘤上皮株极高表达 |
| **低成瘤富集** | **`ADRA2A`** | No | **3/4** | −5.64 | −4.01 | −0.99 | +0.05 | 上皮稳态膜受体，随 EMT 急剧丢失 |
| **低成瘤富集** | **`GABBR2` / `LRP8` / `QSOX2`** | No | **3/4** | −5.24 ~ −0.66 | −1.74 ~ −0.57 | −1.03 ~ −0.96 | — | 跨 3 队列稳定偏向低成瘤/上皮分化态，可用于负选门控 |

> \*注：`SDC1`（CD138）同时名列 Tier 2 高信噪比 qPCR 面板 Top 5（`baseMean = 25,405`, 组内中位 `CV = 0.012`）。此外经典受体 **`EGFR`** 在 `NBL2 vs II`（+1.22）与 `WT vs Bcl-xL KO`（+1.42）两个核心成瘤队列强上调，亦建议纳入流式/免疫荧光验证面板。

#### Tier 2：跨复苏高稳定性单调 qPCR / 转录本 QC 面板
来自 [tier2_qpcr_qc_panel.csv](../results/tables/tier2_qpcr_qc_panel.csv)（严格要求 `strict_monotonic = True`、高表达 `baseMean ≥ 150`、组内中位 `CV ≤ 0.12`、非周期、非冻存黑名单、`|Spearman ρ| ≥ 0.70`）：
- **正向风险 QC 标志物（越高 → 成瘤风险越强）**：`ENTPD3`（4/4, CV=0.018）、`ASAH1`（4/4, CV=0.014, 酸性神经酰胺酶/存活调控）、`CA12`（4/4, CV=0.023）、`STK38L`（4/4, CV=0.020, Hippo/NDR2 激酶）、`SDC1`（3/4, CV=0.012）、`COL5A1`（3/4, ρ=0.905, CV=0.017）、`EPB41L1`、`KDM5B`（组蛋白去甲基化酶）、`FBLIM1`、`SULT1C4`、`ZNF516`。
- **反向安全 QC 标志物（越高 → 越接近低成瘤稳态）**：`IPO5`（3/4, ρ=−0.826, CV=0.012）、`FAM83B/SACK1B`、`QSOX2`、`LRP8`、`NLE1`、`USP43`、`ALMS1`（提示：`NUP43`/`NUP37`/`NCAPD3` 虽未落入 MSigDB Hallmark 列表但涉及核孔/染色体凝聚，实操筛选时建议优先选用非有丝分裂相关的 `IPO5`/`QSOX2`/`LRP8`/`USP43` 配合经典紧密连接基因 `CLDN1`/`CLDN2`/`EPCAM` 组成联合比值指数）。

#### Tier 3：上游核心调控通路与转录因子开关
来自 [tier3_upstream_tf_pathway_switches.csv](../results/tables/tier3_upstream_tf_pathway_switches.csv)：
- **PROGENy 保守激活通路**：**`Hypoxia`**（缺氧适应，均值 +3.37，EMT 与 WT 均显著激活）、**`TGFb`**（NBL2/II +5.19，3-Tier EMT +9.11）、**`p53` 应激反馈轴**（+4.01）、以及晚代次/WT 显著活化的 **`JAK-STAT`** 与 **`PI3K`**。
- **CollecTRI 关键转录因子开关**：正向激活 **`ATF6`**（内质网应激/存活适应，均值 +2.45）、**`EPAS1`（HIF-2α，缺氧/干性核心驱动，均值 +2.19，在 NBL2/II +4.12 且 Late/Early +2.94！）**、`SREBF1/2`（脂质/胆固醇代谢重编程）；负向抑制 **`E2F1/E2F3/E2F4/E2F2`**（跨 3–4 队列显著下调，再次印证 Go-or-Grow 状态切换）。

### 3. `GSE85534` 犬源 MDCK 冻存复苏稳定性审计（服务你的分装冻存流程）

![GSE85534 Canine MDCK Fresh vs. Cryopreserved Stability Audit](../results/figures/fig3_gse85534_freezethaw_stability.png)

- **好消息**：Fresh（n=54）与 Cryopreserved（n=45）犬源 MDCK 单细胞的全局转录组高度保守（Pseudobulk `r = 0.920`），且线粒体比例未发生显著上升（中位 3.49% vs 2.44%，MWU `p = 0.128`），说明你“分装冻存 → 复苏传代几次后建库”的方案在技术上完全可行。
- **风险管控**：即便整体保守，仍有 **937 个基因**在冻存复苏后呈现显著漂移（结合应激/即刻早期先验基因共固化为 **962 基因黑名单** [freeze_thaw_sensitive_blacklist.csv](../results/tables/freeze_thaw_sensitive_blacklist.csv)）。所有 Tier 1/2 候选标志物均已自动剔除该黑名单。

---

## 三、真实犬源 10x 单细胞实测与 4 维稀有亚群检测结果（`GSM6618605`）

### 1. 犬源 10x 实测中暴露并解决的 3 个关键实战暗坑
1. **犬源线粒体基因命名暗坑（实测审计）**：如果照搬人源脚本用正则 `^MT-` 过滤，仅能抓到 **12 个**犬线粒体基因；使用我们的 `chrMT` 注释表可完整抓出全部 **37 个**犬线粒体基因，避免高损伤死细胞漏网。
2. **犬源无 Symbol 基因丢失问题（双 ID 策略价值实证）**：在单细胞高风险稀有亚群的 Top 13 显著上调标志物中，有 **6 个在 CanFam3.1 GTF 中缺少犬源 Symbol**；我们的双 ID 映射成功将其中的 `ENSCAFG00000013413` 还原为转移侵袭核心 GTP 酶 **`RHOC`**（且为膜相关蛋白）、`ENSCAFG00000046564` 还原为 `HINT1`，同时保留了极显著上调的犬特异未知基因 `ENSCAFG00000041995`（`log2FC = +1.75, padj = 6.37e-6`）不被丢弃。
3. **细胞周期主导效应与双轨解耦（Fig 4）**：在 2,611 个洁净未感染犬源 MDCK 单细胞（过滤环境病毒 RNA 谷值 `viral_pct < 0.05%` 并经 Scrublet 去除 5.94% 双细胞）中，原始 Track A 的 PC2 与细胞周期高度相关（`|r| = 0.582`）；而经向量化精确 OLS 回归的 Track B 将周期相关降至 **`PC1 |r|=0.001, PC2 |r|=0.001`**，立即让 UMAP 左上方与左中部的**孤立稀有亚群岛屿**清晰浮现！

![Canine MDCK 10x scRNA-seq Dual-Track Cell Cycle](../results/figures/fig4_scrna_dualtrack_cellcycle.png)

### 2. 4 维稀有亚群收敛与犬染色体 `inferCNVpy` 核型亚克隆实测（Fig 5–6）

![4-Dimensional Rare Subpopulation Detection](../results/figures/fig5_scrna_4d_rare_subpopulations.png)

![inferCNVpy Canine Chromosomes 1-38 & X](../results/figures/fig6_scrna_infercnv_karyotype.png)

在**单一未处理犬源 MDCK 细胞株**内部，4 个完全独立的检测维度实现了高度统计学收敛（详见 [scrna_4d_convergence_audit.csv](../results/tables/scrna_4d_convergence_audit.csv)）：
- **维度 1（跨队列共识 UCell 抗 dropout 打分）**：UCell 与 Scanpy 打分高度一致（`r = 0.785`），定位出顶部 3% 稀有高风险尾（79 细胞）与底部 3% 低风险尾（79 细胞），且在低增殖 G1-like 亚群（862 细胞）中尾部形态完全保持（Fig 5A）。
- **维度 2（无监督 Gini+IsolationForest + Bootstrap 微簇稳定性）**：在高分辨率 Leiden（`r = 1.5`）切出的 8 个小簇中，**10 轮 80% 抽样 Bootstrap 稳定性检验精准区分出 3 个真实稀有微簇**（Cluster 11: `2.68%, Jaccard=0.961`；Cluster 17: `1.11%, Jaccard=0.899`，具有最高成瘤评分与最高 G1 占比 13.8%；Cluster 0: `4.79%, Jaccard=0.838`），过滤掉了另外 5 个过分裂伪微簇（`Jaccard 0.27–0.44`）（Fig 5B）。
- **维度 3（犬 1–38 & X 染色体 `infercnvpy` 核型亚克隆，17,054 基因）**：成功在单细胞水平重建犬基因组拷贝数图谱，检出 **6 个核型亚克隆**（Fig 6A–B）——清晰可见 **`chr17` 大片段增益亚克隆**（Subclone 2, 19.5%）、**`chr11`（犬 `CDKN2A/B` 抑癌位点所在染色体！）与 `chr7/chr26` 局灶缺失的高变异稀有亚克隆**（Subclone 4, `2.14%`, 56 细胞，具有最高 CNV 负荷 `0.0226` 与最高成瘤评分！）。单细胞 CNV 负荷与 Bulk 推导的共识成瘤评分呈极显著正相关（**Spearman `rho = +0.183, p = 4.07 × 10^-21`**）。
- **维度 4 与四维收敛（Fig 5C–D）**：
  - `Dim 2（无监督稀有微簇）` × `Dim 3（高 CNV 核型亚克隆）`：**重叠 73 细胞，Fisher OR = 11.64, `p = 6.96 × 10^-36`**！
  - `Dim 1（Bulk 共识尾部）` × `Dim 3（高 CNV 负荷）`：**重叠 20 细胞，Fisher OR = 7.39, `p = 5.31 × 10^-10`**！
  - `Dim 1` × `Dim 4（EMT+抗凋亡+失巢抵抗功能轴）`：**Fisher OR = 4.52, `p = 4.95 × 10^-4`**！
  - 最终收敛识别出 **109 个（4.17%）多维高风险稀有细胞**（≥2 维度同时命中，高表达 `TMSB10`、`RHOC`、`CRIP1`、`SYTL1`、`FTL`、`ACADVL`）与 **14 个（0.54%）低风险二倍体稳态上皮种子**（低成瘤评分 + 低 CNV 负荷 + 低功能风险）。

---

## 四、未来 10 样本可复用管线验证（合成数据端到端回归测试）

我们基于真实犬源 `ENSCAFG` 基因空间构建了模拟你真实结构的 10 样本测试集（`Parental × 1`、`Weak × 3`、`Medium × 3`、`Strong × 3`），人为植入 **60 个单调成瘤基因**、**20 个仅在 Medium 组突变的随机单克隆漂移伪影基因**、**Weak 组 2.5% 高成瘤逃逸细胞**及 **Parental 8% 预存种子**，端到端运行 [04_future_mdck_scrna_pipeline.py](../scripts/04_future_mdck_scrna_pipeline.py)（测试脚本：[test_future_pipeline_synthetic.py](../tests/test_future_pipeline_synthetic.py)）：

| 自动化回归检验指标 | 实测结果 | 验收标准 | 状态 |
| :--- | :---: | :---: | :---: |
| 植入 `Strong_Up` 单调梯度基因召回率 | **100.0%** (30/30) | ≥ 90% | PASS |
| 植入 `Weak_Up` 单调梯度基因召回率 | **100.0%** (30/30) | ≥ 90% | PASS |
| Medium 组随机单克隆漂移假阳性泄漏 | **0 / 20 (0.0%)**（100% 标记为漂移伪影） | = 0 | PASS |
| Layer 3（Tier A 外部正交跨队列确认）召回率 | **98.3%** (59/60) | ≥ 80% | PASS |
| 弱成瘤组 3 管中 2.5% 高成瘤逃逸细胞检出 | **召回率 100.0%，精确度 100.0%** | ≥ 80% | PASS |

---

## 五、面向你后续 10 样本单细胞测序的实验与测序设计建议

![Experimental & Sequencing Design Power Guide](../results/figures/fig7_sequencing_power_and_sop.png)

基于二项分布 95% 把握度模型（假设 10x 常规质控 + 去双细胞留存率 80%，详见 [sequencing_design_power_table.csv](../results/tables/sequencing_design_power_table.csv)）：

1. **建议捕获有效细胞数（非对称分配，把预算花在刀刃上）**：
   - **共同亲本（`Parental`, n=1，仅此 1 个样本池）**：建议上机目标捕获 **15,000–18,000 个细胞**（质控后约 12,000–14,500 细胞）。这样即使亲本中预存的弱/强成瘤种子比例低至 **0.25%–0.50%**，也能以 ≥95% 把握度捕获到 **≥20–50 个独立成簇的种子细胞**。
   - **强 / 中 / 弱三组（各 3 管平行复苏，共 9 管）**：建议每管目标捕获 **8,000–10,000 个细胞**（质控后 6,500–8,000 细胞/管，每组合计 ~20,000–24,000 有效细胞）。这样**单管即可独立以 ≥95% 把握度抓出 0.5% 级别的隐藏高成瘤逃逸细胞（≥20 个细胞）**，3 管合并后甚至能下探至 **0.25% 级别**并完成 `infercnvpy` 核型验证。
2. **建议测序深度（针对犬源 3' UTR 注释特征）**：
   - 建议 **40,000–50,000 raw reads/cell**（PE150 约 120–150 Gb/万细胞）。由于犬源参考基因组 3' UTR 注释完整度略低于人源 GRCh38，且你需要检测表面蛋白（如 `FZD2`、`PROM1`、`ITGB3`）与低表达转录因子（`ZEB1`、`SNAI2`、`EPAS1`）以及做高质量 `infercnvpy` 滑动窗口，不建议压缩到 20,000 reads/cell。
   - **参考基因组建议**：优先用最新版 **`CanFam4 (UU_Cfam_GSD_1.0)` 或 `ROS_Cfam_1.0` Ensembl GTF** 建 Cell Ranger 索引（我们的双 ID 管线已同时兼容 `CanFam3.1` 与 `ROS_Cfam_1.0`）。
3. **冻存复苏与建库批次控制 SOP（防止批次与成瘤等级共线）**：
   - **严格避免“先测完弱组 3 管，下周再测强组 3 管”**！正确排布是**按重复轮次分批（Balanced Block Design）**：第 1 批同步复苏并建库 `{Parental, Weak_R1, Medium_R1, Strong_R1}`，第 2 批 `{Weak_R2, Medium_R2, Strong_R2}`，第 3 批 `{Weak_R3, Medium_R3, Strong_R3}`（或在条件允许时 10 管同日同步复苏传代至相同融合度 75–80% 消化，全部冻存液/消化酶批号一致）。
   - **消化解离控制**：MDCK 细胞间紧密连接强，消化过长（>15 min）会诱发大量 `FOS/JUN/HSP` 解离应激并导致低成瘤/高成瘤组因消化时间不同产生系统假差异（参考 `PMC13163717` 中高/低成瘤 MDCK 消化时长可达 15 min vs 5–10 min！）。建议采用预热 Accutase/温和重组胰酶 + 镜下精确控时 + 40 μm 细胞筛双次过滤 + 上机前记录每管**精确消化分钟数与细胞活率**作为协变量写入 `future_samples_manifest.csv`。
