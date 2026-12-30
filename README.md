# MDCK 细胞成瘤性公共数据集预实验与可复用单细胞分析管线

本仓库保存 **犬源 MDCK 细胞成瘤性公共转录组预实验分析（Bulk RNA-seq + 微阵列 + 单细胞 RNA-seq）** 的全部代码、犬-人双 ID 参考注释、三层应用导向候选标志物表、300-DPI 可视化图表，以及面向后续 **10 样本 MDCK 正式单细胞实验**（`Parental ×1` + `Weak / Medium / Strong ×3` 平行冻存复苏管）的可复用分析管线。

- **完整结果解读报告**：[`docs/walkthrough.md`](docs/walkthrough.md)
- **原始设计与统计学方案（防伪重复框架）**：[`docs/implementation_plan.md`](docs/implementation_plan.md)
- **三层候选标志物汇总表（Excel）**：[`results/tables/mdck_biomarker_panel_3tiers.xlsx`](results/tables/mdck_biomarker_panel_3tiers.xlsx)

---

## 一、研究背景与核心发现概览

### 1.1 整合的 5 个公共犬源 MDCK 数据集

| 数据集 | 平台 / 类型 | 对比设计 | 在本预实验中的作用 |
| :--- | :--- | :--- | :--- |
| **GSE164488** | Bulk RNA-seq | `MDCK-NBL2` vs `MDCK-II`（同培养条件）；3 阶 EMT 渐变梯度 | 检验相同培养条件下亚株内在成瘤倾向、单调梯度基因与组内 CV |
| **PMC11649150** | Bulk RNA-seq | 裸鼠实测高成瘤 `WT` vs 低成瘤 `Bcl-xL KO (BY-02)` | 锚定真实体内成瘤差异方向与抗线粒体凋亡轴（已验证 `BCL2L1` 方向） |
| **GSE14837** | Affymetrix 芯片 | `Late` vs `Early` 传代 | 评估长期传代成瘤演化趋势与保守调控开关 |
| **GSE85534** | scRNA-seq | `Fresh`（n=54）vs `Cryopreserved`（n=45） | 审计冻存复苏扰动稳定性，构建 **962 基因冻存/解离敏感黑名单** |
| **GSE214938 / GSM6618605** | 10x 3' scRNA-seq | 未感染犬源 MDCK（质控去双细胞后 n=2,611） | 实测犬 `chrMT` 质控、双轨细胞周期解耦、4 维稀有亚群检测与 `infercnvpy` |

### 1.2 核心科学发现（摘要）

1. **跨队列零冲突共识基因**：在 4 个独立对比中零冲突且至少 2/4 队列一致支持 **918 个高成瘤共识基因（`High_Tumorigenic`）** 与 **1,155 个低成瘤上皮稳态基因（`Low_Tumorigenic_Epithelial`）**（其中 ≥3/4 队列严格一致分别有 **157** 个和 **209** 个）。
2. **“Go-or-Grow” 细胞周期悖论**：MSigDB Hallmark GSEA 与 CollecTRI 在 3/4 个独立对比（`3-Tier EMT`、`WT vs Bcl-xL KO`、`Late vs Early`）中一致观察到 `E2F Targets`（NES = −2.10 至 −3.70）、`G2-M Checkpoint`（NES = −1.92 至 −3.36）及上游 `E2F1/3/4` **负向富集**，`MKI67/TOP2A` 在实测高成瘤 WT 反而低于低成瘤 Bcl-xL KO。**结论**：不可仅依赖增殖标志判断成瘤性，必须使用双轨细胞周期策略（Track A 量化周期占比；Track B 回归周期 + G1 分层提取周期无关标志物）。
3. **三层应用导向标志物面板（已剔除周期与 962 个冻存敏感基因）**：
   - **Tier 1 表面膜蛋白（FACS 分选，共 60 个：55 高成瘤 + 5 低成瘤）**：高成瘤代表 **`ENTPD3`** (`CD39L3`, 4/4)、**`CA12`** (4/4)、**`FZD2`** (4/4)、**`F11R`** (`CD321`, 4/4)、**`PROM1`** (`CD133`, 3/4)、**`TNFSF10`** (`CD253`, 3/4)、**`ITGB3`** (`CD61`, 3/4)、**`SDC1`** (`CD138`, 3/4) 及经典受体 `EGFR`；低成瘤负选门控代表 **`SLC1A1`**、**`ADRA2A`**、**`GABBR2`**、**`LRP8`**、**`QSOX2`**。
   - **Tier 2 高信噪比单调 qPCR / QC 面板（共 50 个）**：正向高风险代表 `ENTPD3`、`ASAH1`、`CA12`、`STK38L`、`SDC1`、`COL5A1`、`EPB41L1`、`KDM5B`、`FBLIM1`、`SULT1C4`、`ZNF516`；反向低风险代表 `IPO5`、`FAM83B/SACK1B`、`QSOX2`、`LRP8`、`NLE1`、`USP43`、`ALMS1`。
   - **Tier 3 上游调控开关（共 25 个）**：PROGENy 激活通路 `Hypoxia`、`TGFb`、`p53`、`JAK-STAT`、`PI3K`；CollecTRI 激活转录因子 `ATF6`、`EPAS1`（HIF-2α）、`SREBF1/2`，负向抑制 `E2F1/2/3/4`。
4. **冻存复苏稳定性（`GSE85534`）**：Fresh vs Cryo 全局 Pseudobulk 高度保守（`r = 0.920`），MT% 无显著升高（`p = 0.128`）；937 个实测冻存漂移基因叠加 20 个解离应激先验基因形成 **962 基因黑名单**，自动从候选标志物中过滤。
5. **犬源 10x 单细胞暗坑与 4 维稀有亚群收敛（`GSM6618605`, n=2,611）**：
   - 犬 `chrMT` 注释可检出 **37 个**线粒体基因（若照搬人源 `^MT-` 正则仅能抓到 12 个）；OLS 向量化回归将 PC2 细胞周期相关从 `|r|=0.582` 降至 `0.001`。
   - 四个独立检测维度高度收敛，定位出 **109 个（4.17%）多维高风险稀有细胞** 与 **14 个（0.54%）低风险二倍体稳态上皮种子**（`Dim2 × Dim3 OR=11.64, p=6.96e-36`；`Dim1 × Dim3 OR=7.39, p=5.31e-10`；`Dim1 × Dim4 OR=4.52, p=4.95e-4`；`Spearman(CNV_burden, Tumor_Index) = +0.183, p=4.07e-21`）。
   - `infercnvpy`（犬 chr1–38 & X）检出 6 个核型亚克隆，包括 **`chr17` 增益亚克隆**（19.5%）与 **`chr11`（`CDKN2A/B` 所在染色体）/ `chr7` / `chr26` 局灶缺失高 CNV 稀有亚克隆**（2.14%）。

---

## 二、仓库目录结构

```text
MDCK-tumorigenic-public-data/
├── README.md                              # 本文件：总览、逐文件说明与复用指南
├── requirements.txt                       # Python 依赖清单
├── .gitignore                             # 排除超大原始数据、中间对象与缓存
├── docs/                                  # 完整方案与分析报告（GitHub 可直接渲染图文）
│   ├── implementation_plan.md
│   └── walkthrough.md
├── scripts/                               # 全部可复现分析脚本与未来 10 样本管线
│   ├── utils_canine.py
│   ├── 00_build_canine_resources.py
│   ├── 01_download_public_data.py
│   ├── 02_bulk_multicohort_analysis.py
│   ├── 03_scrna_pilot_rare_subpops.py
│   ├── 04_future_mdck_scrna_pipeline.py
│   └── 05_power_calc_and_report.py
├── templates/                             # 未来正式 10 样本实验输入模板与配置
│   ├── future_samples_manifest.csv
│   └── pipeline_config.yaml
├── tests/                                 # 自动化端到端合成数据回归测试
│   └── test_future_pipeline_synthetic.py
├── resources/                             # 构建好的犬-人双 ID 注释、表面蛋白与基因集（已追踪）
│   ├── canine_gene_annotation.tsv
│   ├── human_surfaceome.tsv
│   ├── curated_gene_sets.json
│   ├── msigdb_hallmark.json
│   ├── kegg_pathways.json
│   └── cache/                             # [已忽略 .gitignore] ~43 MB，由 scripts/00 自动重新生成
├── results/
│   ├── tables/                            # 全部 20 个分析结果表（19 CSV + 1 Excel）
│   └── figures/                           # 全部 7 组出版级图表（PNG + PDF，共 14 文件）
└── data/                                  # [已忽略 .gitignore] 大型原始与中间数据
    ├── raw/                               # ~218 MB（含 112 MB GSM6618605_matrix.mtx.gz），由 scripts/01 下载
    └── processed/                         # ~577 MB（含分析后的 .h5ad），由 scripts/03 生成
```

---

## 三、逐文件详细清单

以下清单覆盖本仓库 **全部 54 个纳入 Git 追踪的文件**，方便后续快速定位每个文件的作用、输入输出及核心字段含义。

### 3.1 根目录与核心文档（5 个文件）

| 文件路径 | 大小 | 用途说明 |
| :--- | :---: | :--- |
| [`README.md`](README.md) | — | 仓库总览、发现摘要、逐文件清单、复现步骤与未来 10 样本管线使用说明 |
| [`requirements.txt`](requirements.txt) | 0.3 KB | 运行全部脚本所需的 Python 3.12 依赖包最低版本清单（`scanpy`、`pydeseq2`、`decoupler`、`infercnvpy`、`gseapy`、`diptest` 等） |
| [`.gitignore`](.gitignore) | 0.2 KB | 排除 `data/raw/`（含超 GitHub 100 MB 上限的 mtx 矩阵）、`data/processed/`、`resources/cache/` 与 Python/系统临时缓存 |
| [`docs/walkthrough.md`](docs/walkthrough.md) | 19 KB | 完整中文预实验报告（内嵌 7 张高清图、三层标志物表解读、4 维收敛结果与实验/测序设计 SOP） |
| [`docs/implementation_plan.md`](docs/implementation_plan.md) | 27 KB | 经对齐批准的完整分析方案，详细记录三层防伪重复统计学框架与犬源注释/双轨周期设计理念 |

### 3.2 分析脚本与工具模块（`scripts/`，7 个文件）

所有脚本均使用 `Path(__file__).resolve().parent.parent` 解析仓库根目录，**无硬编码本机路径**，克隆后可在任意目录直接运行。

| 脚本文件 | 核心功能 | 主要输入 | 主要输出 |
| :--- | :--- | :--- | :--- |
| [`scripts/utils_canine.py`](scripts/utils_canine.py) | 公共工具库：`CanineAnnotationMapper`（双 ID 映射与 `chrMT` 识别）、`compute_ucell_rank_scores`（抗 dropout UCell 秩打分）、`compute_gini_rare_genes`、`analyze_bimodality_and_tails`（Hartigan's dip + GMM）、`moderated_ttest_matrix`、`fast_scrublet_doublets`、`fast_ols_regress_out`（向量化精确回归）、`setup_pub_style` | `resources/` | 供 `02`–`05` 与测试脚本导入调用 |
| [`scripts/00_build_canine_resources.py`](scripts/00_build_canine_resources.py) | 从 Ensembl FTP（`CanFam3.1.104` + `ROS_Cfam_1.0.113` GTF + `homo_sapiens/Compara.104`）、NCBI `gene_info`、UniProt REST 与 `gseapy` 构建犬源资源 | 官方在线 FTP/API（缓存至 `resources/cache/`） | `resources/` 下全部 5 个 `.tsv`/`.json` 文件 |
| [`scripts/01_download_public_data.py`](scripts/01_download_public_data.py) | 自动下载并校验全部 5 个公共犬源 MDCK 数据集（`GSE164488`、`PMC11649150`、`GSE14837`、`GSE85534`、`GSE214938/GSM6618605`） | NCBI GEO / PLOS ONE | `data/raw/` 下各数据集压缩包与表格 |
| [`scripts/02_bulk_multicohort_analysis.py`](scripts/02_bulk_multicohort_analysis.py) | 多队列 Bulk（`PyDESeq2` 序数/成对对比、方向验证与 regularized LFC、经验贝叶斯 moderated t-test）、Hallmark GSEA、PROGENy、CollecTRI、`GSE85534` 冻存稳定性审计与三层标志物筛选 | `data/raw/` + `resources/` | 13 个 `results/tables/` 文件（含 Excel）及 `fig1`–`fig3`（PNG+PDF） |
| [`scripts/03_scrna_pilot_rare_subpops.py`](scripts/03_scrna_pilot_rare_subpops.py) | 针对 `GSM6618605` 过滤环境病毒 RNA（`<0.05%`）与双细胞，运行犬 `chrMT` 审计、双轨细胞周期、4 维稀有亚群扫描（UCell、Gini+IsolationForest+Bootstrap、犬 chr1–38+X `infercnvpy`、功能轴）与四维收敛检验 | `data/raw/GSM6618605/` + `resources/` + `results/tables/` | `data/processed/gsm6618605_mdck_uninfected_analyzed.h5ad`（本地）、6 个 `scrna_*` 表及 `fig4`–`fig6`（PNG+PDF） |
| [`scripts/04_future_mdck_scrna_pipeline.py`](scripts/04_future_mdck_scrna_pipeline.py) | **可复用生产级 CLI 管线**：支持 `10x_mtx` / `h5ad` 输入，完整实现三层防伪重复框架（Layer 1 Pseudobulk 单调检验 + G1 分层、Layer 2 `Parental` 异质性与 kNN 溯源、Layer 3 外部预实验共识/黑名单/表面蛋白交叉验证）与全样本 4 维稀有细胞扫描 | `--manifest` CSV + `--config` YAML + `resources/` + 预实验共识/黑名单表 | 指定 `--outdir` 下的全套分级标志物表、QC、周期比例与样本级稀有亚群统计表 |
| [`scripts/05_power_calc_and_report.py`](scripts/05_power_calc_and_report.py) | 基于二项分布 95% 把握度模型计算不同稀有细胞占比下的最小捕获细胞数与测序深度（PE150 Gb 估算）并绘制 SOP 图 | 内置参数（留存率 80% 等） | `results/tables/sequencing_design_power_table.csv` 与 `fig7_sequencing_power_and_sop.{png,pdf}` |

### 3.3 配置模板与自动化测试（`templates/` & `tests/`，3 个文件）

| 文件路径 | 内容 / 核心字段与用途 |
| :--- | :--- |
| [`templates/future_samples_manifest.csv`](templates/future_samples_manifest.csv) | 未来 10 样本实验输入清单模板。列：`sample_id`（样本唯一名）、`group`（`Parental`/`Weak`/`Medium`/`Strong`）、`tumorigenicity_rank`（`NA`/`0`/`1`/`2`）、`replicate_vial`（`vial_1`–`vial_3`）、`passage`（代次如 `P15`）、`input_format`（`10x_mtx` 或 `h5ad`）、`input_path`（Cell Ranger `filtered_feature_bc_matrix` 或 `.h5ad` 路径）。可按需追加消化分钟数/批次/活率等协变量列。 |
| [`templates/pipeline_config.yaml`](templates/pipeline_config.yaml) | `scripts/04` 的参数配置文件（所有 `resources:` 默认使用仓库相对路径，可从任意工作目录启动）。主要区块：`resources`（参考注释/黑名单路径）、`qc`（基因/UMI/MT%/Scrublet 阈值）、`cell_cycle`（双轨与 G1 标签）、`layer1_pseudobulk_monotonic`（FDR/LFC/Spearman/组内 CV/单调与无重叠门槛）、`layer2_parental_trace`（双峰 dip 检验、尾部与 kNN 参数）、`rare_subpopulations`（UCell 尾分位、Gini、IsolationForest、Leiden 分辨率与 `infercnvpy` 滑窗）、`random_seed`。 |
| [`tests/test_future_pipeline_synthetic.py`](tests/test_future_pipeline_synthetic.py) | 基于真实犬源 `ENSCAFG` 基因空间构造 10 样本合成数据（植入 30 `Strong_Up` + 30 `Weak_Up` 单调基因、20 个仅 Medium 突变的克隆漂移伪影、Weak 组 2.5% 高成瘤逃逸细胞与 Parental 8% 预存种子）做端到端回归测试。实测结果：单调基因召回 100%、漂移假阳性泄漏 0/20、Tier A 交叉验证召回 98.3%、逃逸细胞召回与精确度均为 100%。 |

### 3.4 犬源参考注释与基因集资源（`resources/`，5 个文件）

| 文件路径 | 规模 | 主要字段 / 键与说明 |
| :--- | :---: | :--- |
| [`resources/canine_gene_annotation.tsv`](resources/canine_gene_annotation.tsv) | 62,072 行 (7.2 MB) | 合并 `CanFam3.1.104` 与 `ROS_Cfam_1.0.113` 并关联 Ensembl Compara 104 人源同源（14,945 严格 1:1，38 个 `chrMT` 基因）。列：`ensembl_gene_id`, `canine_symbol`, `chromosome`, `start`, `end`, `gene_biotype`, `source_release`, `human_ensembl_id`, `human_ortholog_symbol`, `orthology_type`, `orthology_confidence`, `canine_symbol_upper`, `primary_display_name`, `is_mt`。 |
| [`resources/human_surfaceome.tsv`](resources/human_surfaceome.tsv) | 2,997 行 (484 KB) | UniProt 人工审阅人源质膜/胞外域蛋白库（含 313 个 CD 抗原），用于筛选可流式分选的 Tier 1 标志物。列：`uniprot_acc`, `human_symbol`, `protein_name`, `n_tm_domains`, `has_extracellular_domain`, `is_cd_antigen`, `facs_priority`。 |
| [`resources/curated_gene_sets.json`](resources/curated_gene_sets.json) | 23 套基因集 (34 KB) | 本项目定制功能轴与细胞周期基因集（含 `CellCycle_S`, `CellCycle_G2M`, `MDCK_Epithelial_Polarity_TJ`, `MDCK_Partial_Hybrid_EMT`, `MDCK_Full_Mesenchymal_EMT`, `Mito_AntiApoptosis`, `Mito_ProApoptosis`, `Anoikis_Resistance` 及相关 Hallmark 周期遮罩集等）。 |
| [`resources/msigdb_hallmark.json`](resources/msigdb_hallmark.json) | 50 套通路 (96 KB) | MSigDB Hallmark 全部 50 条经典通路基因集（如 `Hypoxia`, `TGF-beta Signaling`, `IL-6/JAK/STAT3 Signaling`, `Wnt-beta Catenin Signaling` 等），供预富集与 GSEA 使用。 |
| [`resources/kegg_pathways.json`](resources/kegg_pathways.json) | 320 套通路 (442 KB) | KEGG 全部 320 条通路基因集（含 `Adherens junction`, `AMPK signaling pathway` 等），供功能注释扩展使用。 |

### 3.5 分析结果数据表（`results/tables/`，20 个文件）

#### A. 核心汇总与三层标志物表（6 个文件）

| 文件路径 | 规模 | 核心用途与关键字段说明 |
| :--- | :---: | :--- |
| [`results/tables/mdck_biomarker_panel_3tiers.xlsx`](results/tables/mdck_biomarker_panel_3tiers.xlsx) | 4 个 Sheet (300 KB) | **一站式汇总工作簿**，包含：① `Tier1_Surfaceome_FACS`（60 行，流式分选表面蛋白）；② `Tier2_qPCR_QC_Panel`（50 行，高信噪比单调 qPCR QC 面板）；③ `Tier3_Upstream_TF_Pathways`（25 行，上游 TF/通路开关）；④ `Consensus_Top500`（500 行，跨队列综合共识排名前 500 基因）。 |
| [`results/tables/cross_cohort_consensus_genes.csv`](results/tables/cross_cohort_consensus_genes.csv) | 12,676 行 (7.7 MB) | 跨 4 队列总表（也是 `scripts/04` Layer 3 的外部验证先验）。关键列：`ensembl_gene_id`, `canine_symbol`, `human_ortholog`, `lfc_per_tier`, `strict_monotonic`, `spearman_rho_3tier`, `within_rep_cv_median`, `progression_pattern`, `lfc_nbl2_vs_ii`, `lfc_high_vs_low_reg`, `lfc_late_vs_early`, `freeze_thaw_sensitive`, `is_cell_cycle`, `is_surfaceome`, `facs_priority`, `is_cd_antigen`, `functional_axes`, `n_cohorts_high`, `n_cohorts_low`, `meta_signed_score`, `direction`, `concordant_cohorts`。 |
| [`results/tables/tier1_surfaceome_facs_markers.csv`](results/tables/tier1_surfaceome_facs_markers.csv) | 60 行 (52 KB) | Tier 1 表面膜蛋白 FACS 候选清单（55 高成瘤 + 5 低成瘤），在总表字段基础上增加 `is_high_facs` 与 `tier_role`。 |
| [`results/tables/tier2_qpcr_qc_panel.csv`](results/tables/tier2_qpcr_qc_panel.csv) | 50 行 (39 KB) | Tier 2 跨复苏高稳定性单调 qPCR/QC 面板，在总表字段基础上增加信噪比评分 `qc_snr_score` 与 `tier_role`。 |
| [`results/tables/tier3_upstream_tf_pathway_switches.csv`](results/tables/tier3_upstream_tf_pathway_switches.csv) | 25 行 (6 KB) | Tier 3 跨队列保守上游通路（PROGENy）与转录因子（CollecTRI）开关。列：`regulator`, `type`, 各队列 `score_*` / `p_*`, `mean_activity`, `n_sig_pos`, `n_sig_neg`, `concordant_sig`, `abs_mean`。 |
| [`results/tables/freeze_thaw_sensitive_blacklist.csv`](results/tables/freeze_thaw_sensitive_blacklist.csv) | 962 行 (178 KB) | `GSE85534` 实测冻存扰动基因（937 个）叠加解离/即刻早期应激先验基因（20 个）构成的过滤黑名单（供 `scripts/04` Layer 3 调用）。列：`ensembl_gene_id`, `canine_symbol`, `human_ortholog`, `is_mt`, `pb_cpm_fresh`, `pb_cpm_cryo`, `lfc_cryo_vs_fresh`, `mwu_pval`, `mwu_padj`, `in_dissoc_stress_prior`, `empirical_cryo_perturbed`, `freeze_thaw_sensitive`。 |

#### B. 分队列差异表达与通路/TF 推断结果（7 个文件）

| 文件路径 | 规模 | 核心用途与关键字段说明 |
| :--- | :---: | :--- |
| [`results/tables/gse164488_nbl2_vs_mdck2_deg.csv`](results/tables/gse164488_nbl2_vs_mdck2_deg.csv) | 12,617 行 (1.9 MB) | `GSE164488` 基线同培养条件下 `MDCK-NBL2 vs MDCK-II` 的 PyDESeq2 差异表（`baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, `canine_symbol`, `human_ortholog`）。 |
| [`results/tables/gse164488_emt_3tier_gradient.csv`](results/tables/gse164488_emt_3tier_gradient.csv) | 12,676 行 (6.2 MB) | `GSE164488` 三阶 EMT（T0 上皮 → T1 部分 EMT → T2 完全 EMT）序数趋势与两两对比结果（含 `lfc_per_tier`, `padj_ordinal`, `mean_lcpm_T0/T1/T2`, `strict_monotonic_up/down`, `within_rep_cv_median/max`, `spearman_rho_3tier`, `progression_pattern`）。 |
| [`results/tables/pmc11649150_wt_vs_bclxlko_aligned.csv`](results/tables/pmc11649150_wt_vs_bclxlko_aligned.csv) | 35,554 行 (5.2 MB) | `PMC11649150` 方向对齐后的裸鼠高成瘤 `WT` vs 低成瘤 `Bcl-xL KO (BY-02)` 表达表（含 `tpm_WT_HighTumor`, `tpm_BY02_LowTumor`, `lfc_high_vs_low_raw`, 正则化 `lfc_high_vs_low_reg`, `pvalue`, `padj`, `signed_z`, `GeneDescription`）。 |
| [`results/tables/gse14837_late_vs_early_deg.csv`](results/tables/gse14837_late_vs_early_deg.csv) | 16,392 行 (3.0 MB) | `GSE14837` 芯片晚代次 vs 早代次经验贝叶斯 moderated t-test 结果（`mean_A`, `mean_B`, `lfc_late_vs_early`, `s2_raw`, `s2_post`, `t_mod`, `pval`, `padj`）。 |
| [`results/tables/hallmark_gsea_multicohort.csv`](results/tables/hallmark_gsea_multicohort.csv) | 200 行 (69 KB) | 4 个对比 × 50 条 MSigDB Hallmark 的预排序 GSEA 结果（`Term`, `ES`, `NES`, `NOM p-val`, `FDR q-val`, `FWER p-val`, `Tag %`, `Gene %`, `Lead_genes`, `cohort`）。 |
| [`results/tables/progeny_pathway_activity.csv`](results/tables/progeny_pathway_activity.csv) | 56 行 (4 KB) | 4 个对比 × 14 条 PROGENy 信号通路活性推断结果（`cohort`, `pathway`, `activity_score`, `pvalue`）。 |
| [`results/tables/collectri_tf_activity.csv`](results/tables/collectri_tf_activity.csv) | 2,464 行 (167 KB) | 4 个对比的 CollecTRI 转录因子活性推断结果（`cohort`, `tf`, `activity_score`, `pvalue`）。 |

#### C. 犬源 10x 单细胞实测（`GSM6618605`）与测序把握度表（7 个文件）

| 文件路径 | 规模 | 核心用途与关键字段说明 |
| :--- | :---: | :--- |
| [`results/tables/scrna_4d_convergence_audit.csv`](results/tables/scrna_4d_convergence_audit.csv) | 6 行 (0.7 KB) | 4 维稀有亚群两两收敛 Fisher 精确检验审计表（`dim_A`, `dim_B`, `n_A`, `n_B`, `overlap`, `jaccard`, `odds_ratio`, `fisher_p`）。 |
| [`results/tables/scrna_dim1_dim4_bimodality_stats.csv`](results/tables/scrna_dim1_dim4_bimodality_stats.csv) | 18 行 (4 KB) | Dim1（UCell 肿瘤指数）与 Dim4（功能轴）在全细胞及 G1 亚群中的偏度、Hartigan's dip 双峰检验与双组分 GMM 参数（`dip_stat`, `dip_pval`, `gmm_delta_bic`, `gmm_minor_weight`, `gmm_cohens_d`, `q_low`, `q_high`）。 |
| [`results/tables/scrna_dim2_gini_rare_genes.csv`](results/tables/scrna_dim2_gini_rare_genes.csv) | 17,241 行 (2.6 MB) | 全基因单细胞 Gini 稀有高表达稀疏度打分（`gene`, `gini`, `gini_norm`, `n_cells_detected`, `pct_cells_detected`, `max_expr`, `mean_expr`, `is_mt`, `is_freeze_thaw`）。 |
| [`results/tables/scrna_dim2_rare_microclusters.csv`](results/tables/scrna_dim2_rare_microclusters.csv) | 8 行 (1 KB) | 高分辨率 Leiden（`r=1.5`）切出的 8 个小簇及其 10 轮 80% 抽样 Bootstrap Jaccard 稳定性与成瘤/G1 均值（`cluster_r1.5`, `n_cells`, `pct_cells`, `bootstrap_jaccard_mean`, `mean_ucell_Tumor_Index`, `mean_axis_EMT`, `mean_axis_ApopResist`, `pct_G1`）。 |
| [`results/tables/scrna_dim3_cnv_subclones.csv`](results/tables/scrna_dim3_cnv_subclones.csv) | 6 行 (0.7 KB) | `infercnvpy` 犬 chr1–38 & X 检出的 6 个核型亚克隆摘要（`cnv_leiden`, `n_cells`, `pct_cells`, `mean_cnv_burden`, `mean_cnv_score`, `mean_ucell_Tumor_Index`, `mean_axis_EMT`, `mean_axis_ApopResist`）。 |
| [`results/tables/scrna_rare_subpop_markers.csv`](results/tables/scrna_rare_subpop_markers.csv) | 300 行 (35 KB) | 多维稀有高风险（109 细胞）与低风险二倍体稳态种子（14 细胞）等分组差异标志基因（`names`, `scores`, `logfoldchanges`, `pvals`, `pvals_adj`, `rare_group`, `canine_symbol`, `human_ortholog`, `is_surfaceome`, `is_freeze_thaw`）。 |
| [`results/tables/sequencing_design_power_table.csv`](results/tables/sequencing_design_power_table.csv) | 18 行 (1.6 KB) | 不同稀有占比（0.10%–5.00%）× 最小目标细胞数下的 95% 二项把握度表，直接给出单管/三管合并需捕获细胞数、推荐 reads/cell 与估算 PE150 Gb/样本。 |

### 3.6 可视化图表（`results/figures/`，7 组 × PNG/PDF = 14 个文件）

| 图号 | 文件（PNG 预览 / PDF 矢量图） | 内容解读 |
| :---: | :--- | :--- |
| **Fig 1** | [PNG](results/figures/fig1_bulk_multicohort_overview.png) · [PDF](results/figures/fig1_bulk_multicohort_overview.pdf) | `GSE164488` 同培养条件 PCA 渐变排序、NBL-2 vs MDCK-II 火山图及跨 4 队列共识分布总览 |
| **Fig 2** | [PNG](results/figures/fig2_pathways_tf_and_3tier_markers.png) · [PDF](results/figures/fig2_pathways_tf_and_3tier_markers.pdf) | 跨队列 Hallmark GSEA（Go-or-Grow 悖论）、PROGENy/CollecTRI 调控热图及 Tier 1 表面蛋白热图 |
| **Fig 3** | [PNG](results/figures/fig3_gse85534_freezethaw_stability.png) · [PDF](results/figures/fig3_gse85534_freezethaw_stability.pdf) | `GSE85534` 犬源 MDCK Fresh vs Cryopreserved 全局相关性、MT% 对比与冻存扰动基因分布 |
| **Fig 4** | [PNG](results/figures/fig4_scrna_dualtrack_cellcycle.png) · [PDF](results/figures/fig4_scrna_dualtrack_cellcycle.pdf) | `GSM6618605` 10x 单细胞双轨细胞周期前后 UMAP/PC 对比（PC2 `\|r\|`：0.582 → 0.001） |
| **Fig 5** | [PNG](results/figures/fig5_scrna_4d_rare_subpopulations.png) · [PDF](results/figures/fig5_scrna_4d_rare_subpopulations.pdf) | 4 维稀有亚群检测结果：UCell 尾部/G1 保持、Bootstrap 微簇稳定性、功能轴与 4D Fisher 收敛矩阵 |
| **Fig 6** | [PNG](results/figures/fig6_scrna_infercnv_karyotype.png) · [PDF](results/figures/fig6_scrna_infercnv_karyotype.pdf) | `infercnvpy` 犬 chr1–38 & X 拷贝数热图、6 个核型亚克隆分布（含 chr17 amp 与 chr11 `CDKN2A/B` del） |
| **Fig 7** | [PNG](results/figures/fig7_sequencing_power_and_sop.png) · [PDF](results/figures/fig7_sequencing_power_and_sop.pdf) | 稀有亚群 95% 检出把握度曲线、推荐捕获细胞数分配与平衡分批复苏建库 SOP 图 |

<details>
<summary><b>点击展开直接预览全部 7 张 PNG 图表</b></summary>

#### Fig 1. Multi-Cohort Bulk Transcriptome Overview
![Multi-Cohort Canine MDCK Bulk Transcriptome Analysis](results/figures/fig1_bulk_multicohort_overview.png)

#### Fig 2. Conserved Pathways, Upstream Regulators & Tier-1 Surfaceome Panel
![Conserved Pathways, Upstream Regulators & Tier-1 Surfaceome Panel](results/figures/fig2_pathways_tf_and_3tier_markers.png)

#### Fig 3. GSE85534 Fresh vs. Cryopreserved Stability Audit
![GSE85534 Canine MDCK Fresh vs. Cryopreserved Stability Audit](results/figures/fig3_gse85534_freezethaw_stability.png)

#### Fig 4. Canine MDCK 10x scRNA-seq Dual-Track Cell Cycle
![Canine MDCK 10x scRNA-seq Dual-Track Cell Cycle](results/figures/fig4_scrna_dualtrack_cellcycle.png)

#### Fig 5. 4-Dimensional Rare Subpopulation Detection
![4-Dimensional Rare Subpopulation Detection](results/figures/fig5_scrna_4d_rare_subpopulations.png)

#### Fig 6. inferCNVpy Canine Chromosomes 1–38 & X
![inferCNVpy Canine Chromosomes 1-38 & X](results/figures/fig6_scrna_infercnv_karyotype.png)

#### Fig 7. Experimental & Sequencing Design Power Guide
![Experimental & Sequencing Design Power Guide](results/figures/fig7_sequencing_power_and_sop.png)

</details>

---

## 四、环境安装与完整复现流程

### 4.1 安装依赖

建议使用 Python 3.12：

```bash
git clone https://github.com/DestinyXuanQAQ/MDCK-tumorigenic-public-data.git
cd MDCK-tumorigenic-public-data
pip install -r requirements.txt
```

### 4.2 复现预实验全流程

仓库已直接附带构建好的 `resources/*.{tsv,json}` 与全部 `results/` 结果；如需从头重新下载并重跑全部计算：

```bash
# （可选）重新构建犬-人双 ID 注释、表面蛋白与通路基因集（生成 resources/cache/）
python3 scripts/00_build_canine_resources.py

# 1. 下载 5 个公共犬源 MDCK 数据集至 data/raw/
python3 scripts/01_download_public_data.py

# 2. 重跑多队列 Bulk、冻存审计与三层标志物表（输出 results/tables/ 与 fig1–fig3）
python3 scripts/02_bulk_multicohort_analysis.py

# 3. 重跑 GSM6618605 犬源 10x 单细胞与 4D 稀有亚群检测（输出 .h5ad、scrna_* 与 fig4–fig6）
python3 scripts/03_scrna_pilot_rare_subpops.py

# 4. 重跑二项分布把握度曲线与 SOP 图（输出 fig7）
python3 scripts/05_power_calc_and_report.py
```

### 4.3 关于 `.gitignore` 排除的大文件说明

由于 GitHub 单文件硬上限为 100 MB，以下可自动重建的大体积目录未上传至仓库：

- `data/raw/`（约 218 MB）：含 `GSM6618605_matrix.mtx.gz`（112 MB），运行 `scripts/01_download_public_data.py` 可完整重下。
- `data/processed/`（约 577 MB）：含分析后的 `gsm6618605_mdck_uninfected_analyzed.h5ad` 与合成测试临时目录，运行 `scripts/03` 自动生成。
- `resources/cache/`（约 43 MB）：Ensembl GTF / Compara 104 / NCBI 原始下载缓存，运行 `scripts/00` 自动生成。

---

## 五、用于未来 10 样本 MDCK 正式 scRNA-seq 实验指南

### 5.1 环境自检（合成 10 样本回归测试）

无需真实测序数据，克隆仓库后即可直接验证管线在当前环境运行正常：

```bash
python3 tests/test_future_pipeline_synthetic.py
```

期望看到 `[PASS] ALL SYNTHETIC 10-SAMPLE PIPELINE ASSERTIONS PASSED!`（包含单调基因召回、漂移伪影零泄漏、Layer 3 交叉验证及 2.5% 逃逸细胞检出校验）。

### 5.2 运行正式 10 样本数据

1. **复制并填写样本清单**：参考 [`templates/future_samples_manifest.csv`](templates/future_samples_manifest.csv)，将 `input_path` 替换为你的 Cell Ranger `filtered_feature_bc_matrix` 目录（`input_format=10x_mtx`）或单样本 `.h5ad` 文件（`input_format=h5ad`）。
2. **（可选）调整阈值参数**：在 [`templates/pipeline_config.yaml`](templates/pipeline_config.yaml) 中修改 QC 门槛、组内 CV 上限或 `infercnvpy` 滑窗大小。默认 `resources:` 路径已设为仓库相对路径，无需修改即可从任意目录调用。
3. **启动端到端管线**：

```bash
python3 scripts/04_future_mdck_scrna_pipeline.py \
  --manifest path/to/your_10samples_manifest.csv \
  --config templates/pipeline_config.yaml \
  --outdir results/future_10sample_run
```

4. **主要输出文件解读**（位于 `--outdir`）：
   - `sample_qc_summary.csv` & `cell_cycle_proportions.csv`：每管质控统计与 Track A 细胞周期比例。
   - `layer1_pseudobulk_all_cells.csv` & `layer1_pseudobulk_G1_only.csv`：Layer 1 样本级 Pseudobulk 单调检验（全细胞与纯 G1 分层双轨）。
   - `layer2_parental_knn_projection.csv` & `layer2_parental_bimodality.json`：Layer 2 亲本异质性双峰检验及各分组细胞向共同亲本的 kNN 溯源比例。
   - `final_tiered_markers.csv` & `rare_subpop_summary_by_sample.csv`：经 Layer 3 交叉验证分级的最终标志物清单（`Tier_A_HighConfidence_CrossValidated` / `Tier_B_LineSpecific_Monotonic_Stable` / `Tier_C_CycleOrStressLinked`）及每管 4 维稀有细胞占比。

> 实验设计建议（非对称细胞数：亲本 15k–18k、强/中/弱每管 8k–10k；测序深度 40k–50k raw reads/cell；按重复轮次分批平衡复苏建库）详见 [`docs/walkthrough.md`](docs/walkthrough.md) 第五节与 `Fig 7`。
