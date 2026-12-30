# MDCK 细胞成瘤性单细胞测序预实验分析实施计划

## Goal Description

本计划旨在围绕你即将开展的 **MDCK 细胞成瘤性单细胞测序课题**（同一培养条件下，共同亲本 `n=1` 经连续单克隆化筛选出强/中/弱成瘤三株，分装冻存后每组取 3 管复苏传代至同代次平行建库，共 10 个 10x scRNA-seq 样本），先基于**真实可下载的犬源 MDCK 公共多队列数据（Bulk RNA-seq + 芯片 + 10x/MARS-seq scRNA-seq）**完成端到端预实验分析，交付：

1. **真实数据分析结果与图表**：跨队列挖掘稳定区分高/低成瘤性的共识分子特征、通路与调控开关，并在真实犬源 MDCK 单细胞数据中实测细胞周期双轨处理与 4 维稀有亚群检出方法。
2. **应用导向的三层候选分子标志物清单**：① 细胞表面膜蛋白（Surfaceome，用于后续 FACS 流式分选稀有亚群做功能/裸鼠验证）；② 跨复苏/跨代次高稳定性 qPCR/转录本 QC panel；③ 上游核心转录因子与信号通路开关。
3. **可直接平滑迁移至后续 10 样本 10x scRNA-seq 的 Python 模块化管线**（`Scanpy` + `PyDESeq2` + `decoupler`/`gseapy` + `infercnvpy`），内置针对“单亚克隆 × 3 管平行复苏 + 亲本 n=1”的**三层防伪重复统计框架**与**稀有亚群检测测序设计建议**。

### 整体分析架构与数据流

```mermaid
flowchart TD
    subgraph R0["0. 犬源-人源双ID参考资源层"]
        A0["CanFam Ensembl ENSCAFG + Symbol 主索引"]
        A1["Canis -> Human 1:1 同源映射表 + 犬染色体坐标"]
        A2["表面蛋白库 Surfaceome / Hallmark / EMT / 凋亡 / 细胞周期基因集"]
    end

    subgraph R1["1. 犬源 MDCK 多队列 Bulk 跨队列共识层"]
        B1["GSE164488: MDCK-II vs NBL2 及 上皮->部分EMT->完全EMT (n=24 RNA-seq)"]
        B2["PMC11649150: WT高成瘤 vs Bcl-xL KO低成瘤 (实测裸鼠成瘤 RNA-seq)"]
        B3["GSE14837: MDCK 早代次 vs 晚代次 (n=6 芯片, 传代漂移)"]
        B4["GSE85534: MDCK Fresh vs Cryo 单细胞 (冻存复苏黑名单/稳定性基线)"]
        B1 & B2 & B3 & B4 --> M1["跨队列共识评分 + 冻存稳定性过滤"]
        M1 --> T1["三层标志物: 1.表面蛋白FACS 2.高稳定qPCR QC 3.上游TF/通路开关"]
    end

    subgraph R2["2. 真实犬源 MDCK 10x 单细胞预演层"]
        C1["GSE214938/GSM6618605: 10x 3' MDCK 筛选未感染基线细胞"]
        C1 --> C2["犬源质控 + 双细胞去除 + 双轨细胞周期处理"]
        C2 --> D1["维度1: 共识模块打分 + 极端尾部/GMM双峰稀有细胞"]
        C2 --> D2["维度2: 无监督高Gini/IsolationForest + 高分辨率微簇扫描"]
        C2 --> D3["维度3: inferCNVpy 犬染色体 1-38+X 拷贝数亚克隆"]
        C2 --> D4["维度4: 抗凋亡/失巢凋亡/混合EMT/代谢可塑性状态轴"]
    end

    subgraph R3["3. 面向未来 10 样本实验的可复用管线与设计指南"]
        F1["10x MTX/H5 标准输入: 亲本(1) + 弱(3) + 中(3) + 强(3)"]
        F1 --> F2["三层防伪重复框架 + 4维稀有亚群扫描 + 亲本预存种子反查"]
        F3["稀有亚群检出效能计算器: 细胞数 / 测序深度 / 复苏批次SOP"]
    end

    R0 --> R1
    R0 --> R2
    T1 --> D1
    R1 & R2 --> R3
```

---

### 深度解析：为什么针对你的实验设计强烈推荐“三层防伪重复统计框架”？

> [!NOTE]
> 这是你刚才特别要求解释的核心统计与生物学设计 rationale。

你的后续 10 样本设计具有一个**极其关键但容易踩坑的结构**：每组（强/中/弱）是 **1 株经过连续单克隆化定型的亚株**，分装冻存后取 3 管平行复苏传代至同一代次建库（`n_clone = 1/组, n_vial = 3/组`），外加共同亲本 1 株（`n = 1`）。

如果直接套用常规单细胞或常规 RNA-seq 差异分析，会同时遭遇**两级伪重复（Pseudoreplication）陷阱**：

| 常见做法 | 隐藏的统计/生物学陷阱 | 实际后果 |
| :--- | :--- | :--- |
| **陷阱 1：细胞级伪重复**（直接对强 vs 弱数万个单细胞做 Wilcoxon / MAST） | 把同一个样本里的 5,000–10,000 个细胞当作相互独立的统计学重复 | 样本量被人为放大几千倍，哪怕两管复苏的微小批次偏移都会给出 `p < 1e-100`，产生成千上万个假阳性基因 |
| **陷阱 2：克隆级伪重复**（即使用 Pseudobulk 按 3 管 vs 3 管做 DESeq2） | 每组 3 管只是**同一个单克隆细胞株的 3 个平行复苏副本**，无法将“真正导致强成瘤的基因”与“连续单克隆化瓶颈中随机固定下来的伴随突变/随机染色体重排/中立表达漂移（Passenger clonal drift）”区分开 | 强 vs 弱的两两差异中，可能有 50%–80% 只是这两株细胞各自随机漂移的“克隆指纹”，换一株强成瘤 MDCK 就完全失灵 |

**为什么“三层防伪重复框架”能最大化化解上述问题，同时把你的四组设计价值榨干？**

1. **第一层：Pseudobulk 跨复苏稳定性过滤 + 弱→中→强单调序贯趋势检验（压掉细胞级伪重复 + 过滤单株随机漂移）**
   - 先按管聚合为 Pseudobulk（弱 3、中 3、强 3），检验组内 3 个平行复苏管之间的变异系数（CV）与组内相关性（ICC），直接剔除对冻存/复苏/轻微传代敏感的不稳定基因。
   - **关键杠杆在于你有“弱 → 中 → 强”三个有序梯度**：一个随机克隆漂移基因（只在某 1 株里偶然升高或降低）通常呈现非单调模式（如“仅中组高”或“仅弱组低”），而真正驱动成瘤性强弱的基因/通路更可能随成瘤等级呈现**单调剂量效应（Weak < Medium < Strong 或相反）**。用序贯回归 / 似然比检验（LRT）+ Spearman 单调相关性 + 组间最小分离度（非重叠区间），可大幅过滤随机单克隆漂移。
2. **第二层：亲本（n=1）单细胞异质性反查（区分“亲本预存克隆选择” vs “亚克隆后新生漂移”）**
   - 因为强/中/弱三株都来自共同亲本的连续亚克隆，**亲本单细胞数据是一座天然的进化对照池**。
   - 如果某个候选基因模块或 CNV 核型特征在强/弱组间差异显著，且在**亲本单细胞群内部**已经呈现明显双峰分布、长尾分布或高变共表达微簇（即亲本里原本就混居着极少数“强成瘤样”和“弱成瘤样”种子细胞，单克隆化只是把它们分选了出来），那么该标志物具有极强的进化可信度，并且立刻证明它适合用于**稀有亚群检测**！
   - 反之，若某基因在亲本中完全均一、只在强/中/弱各自内部突发差异，则需标注为“亚克隆后新生演进/潜在漂移特征”，结合 CNV/轨迹谨慎解释。
3. **第三层：与公共犬源 MDCK 多队列共识基因集 + 冻存黑名单正交加权（引入独立外部克隆证据）**
   - 因为单课题内每组成瘤等级只有 1 个克隆来源（`n_clone = 1`），最可靠的补强方式就是引入**独立实验室、独立 MDCK 细胞株与独立成瘤机制**的外部犬源数据（如本次预实验构建的 `GSE164488` + `PMC11649150` + `GSE14837` 共识集与 `GSE85534` 冻存稳定性基线）。
   - 同时满足“你自身弱→中→强单调稳定”与“外部 MDCK 多队列方向一致”的基因将被提升为 **Tier A 高置信核心标志物**；而仅在你的特定亚株出现、外部未见报道的基因则保留在 **Tier B 株系特异/新机制候选池**（不会盲目丢弃新发现，但清晰分层风险）。

---

## User Review Required

> [!IMPORTANT]
> **环境安装与数据下载确认**：当前云端 VM 仅预装基础 Python 3.12（未预装生信包）。批准计划后，我将通过 `pip` 安装 `scanpy`、`anndata`、`pydeseq2`、`scipy`、`statsmodels`、`scikit-learn`、`gseapy`、`decoupler`、`infercnvpy`、`scrublet`、`matplotlib`、`seaborn`、`openpyxl`、`xlrd` 等分析包，并从 NCBI GEO FTP、PLOS ONE 与 Ensembl BioMart/REST 下载上述公共数据集（总计约 170 MB，全部为公开数据，下载与计算均在 `mdck_tumorigenicity_pilot/` 下进行）。

> [!WARNING]
> **犬源 10x 单细胞实测数据集说明（`GSE214938` / `GSM6618605`）**：经全面检索 NCBI GEO，公开库中目前尚无“直接对比多梯度成瘤性 MDCK 亚株”的 10x scRNA-seq 数据集；已核实的最优真实犬源 MDCK 10x 3' 原始单细胞矩阵为 **`GSM6618605`**（`GSE214938`，MDCK 低 MOI 感染实验的 10x 3' 原始 UMI 矩阵，30,959 个犬+病毒基因）。我们将在质控阶段**严格过滤掉所有检测到病毒转录本的细胞（`viral_umi == 0`）**，仅提取未感染的纯净犬源 MDCK 基线单细胞（预计数千个细胞）来实测犬源质控、双轨细胞周期、4 维稀有亚群检出与 `infercnvpy` 核型推断；同时用 **`GSE85534`**（Fresh vs Cryo MDCK 单细胞）专门量化冻存复苏对 MDCK 转录组的扰动黑名单。如果你希望额外替换或补充其他数据集，请告知。

> [!IMPORTANT]
> **关于 `PMC11649150`（WT 高成瘤 vs Bcl-xL KO 低成瘤）附件格式**：该论文附件 `journal.pone.0311069.s002.zip`（52.7 MB）经头部校验包含完整基因级差异表达与注释表（`S2_File/1_DEA/DEG/B_vs_A.gene_DE.addAnno.xls`）及 GO/KEGG 富集结果，但不含 raw FASTQ/raw counts；因此它在多队列整合中将作为**直接裸鼠验证的成瘤性差异方向与显著性正交验证队列**，而 `GSE164488`（24 样本 raw counts）和 `GSE14837`（6 样本芯片表达矩阵）则从原始表达矩阵端到端重算。

---

## Proposed Changes

所有代码、数据、中间结果与图表将组织在工作区目录 `mdck_tumorigenicity_pilot/` 下，按 6 个清晰模块串联执行：

```text
mdck_tumorigenicity_pilot/
├── README.md                              # 项目说明与快速复用指南
├── requirements.txt                       # 精确可复现的 Python 依赖清单
├── resources/                             # 犬-人双ID映射表、犬染色体坐标、通路与表面蛋白基因集
├── data/
│   ├── raw/                               # 原始下载的 GEO / PLOS 数据（GSE164488, PMC11649150, GSE14837, GSE85534, GSM6618605）
│   └── processed/                         # 标准化 h5ad / parquet / DEG 表
├── scripts/
│   ├── 00_build_canine_resources.py       # 构建犬-人1:1同源映射、犬染色体坐标与注释库
│   ├── 01_download_public_data.py         # 校验并下载全部 5 个公开犬源 MDCK 数据集
│   ├── 02_bulk_multicohort_analysis.py    # Bulk 多队列重分析、冻存黑名单、跨队列共识与三层标志物输出
│   ├── 03_scrna_pilot_rare_subpops.py     # 真实犬源 MDCK 10x 单细胞双轨细胞周期与 4 维稀有亚群实测
│   ├── 04_future_mdck_scrna_pipeline.py   # 面向未来 10 样本 10x 数据的生产级可复用管线（含三层防伪重复）
│   └── 05_power_calc_and_report.py        # 稀有亚群测序效能计算器 + 汇总图表与综合交付报告生成
├── templates/
│   ├── future_samples_manifest.csv        # 未来 10 样本输入清单模板
│   └── pipeline_config.yaml               # 可调参数配置文件（阈值、参考版本、基因集路径）
├── tests/
│   └── test_future_pipeline_synthetic.py  # 模拟 10 样本（亲本1+弱3+中3+强3，植入1%稀有亚群）端到端回归测试
└── results/
    ├── tables/                            # 三层标志物表 (CSV/XLSX)、跨队列共识表、稀有亚群特征表、效能表
    └── figures/                           # 高分辨率出版级图表 (PNG + PDF)
```

---

### 模块 1：环境配置与犬源-人源双 ID 注释资源构建

#### [NEW] `requirements.txt` & `scripts/00_build_canine_resources.py`
- 安装核心 Python 分析栈：`scanpy`、`anndata`、`pydeseq2`、`scipy`、`statsmodels`、`scikit-learn`、`gseapy`、`decoupler`、`infercnvpy`、`scrublet`、`igraph`、`leidenalg`、`matplotlib`、`seaborn`、`openpyxl`、`xlrd`、`pyyaml`。
- **双 ID 映射表构建（`resources/canine_gene_annotation.tsv`）**：
  - 从 Ensembl BioMart（优先主站/镜像，辅以 `GSE135553` 的 `CanFam98.gtf.gz` + NCBI `gene_info` / `gene_orthologs` 作为可靠兜底，确保绝不因单点接口波动中断）拉取完整的犬源基因注释表，包含：
    - `ensembl_gene_id` (`ENSCAFG...`，主索引)
    - `canine_symbol`（保留原始犬源 Symbol；无 Symbol 者保留 `ENSCAFG...` 不丢弃）
    - `chromosome`, `start`, `end`, `gene_biotype`（专供 `infercnvpy` 按犬 1–38 号常染色体 + X 染色体排序，以及精确识别犬线粒体 `MT` 基因）
    - `human_ortholog_symbol`, `orthology_type`（严格区分 `ortholog_one2one` 与一对多，用于人类通路/TF/细胞周期/表面蛋白库映射）
- **核心功能基因集固化（`resources/curated_gene_sets.json`）**：
  - **Surfaceome 细胞表面蛋白库**：结合 CSPA（Cell Surface Protein Atlas）与 UniProt/GO 质膜定位（`GO:0005886` + 跨膜/外膜表面蛋白高置信子集），标记适合 FACS 抗体筛选的表面膜蛋白。
  - **MDCK 成瘤性专题基因集**：MSigDB Hallmark（特别关注 EMT、G2M_CHECKPOINT、E2F_TARGETS、MYC_TARGETS、PI3K_AKT_MTOR、WNT_BETA_CATENIN、TGF_BETA、APOPTOSIS、GLYCOLYSIS、OXIDATIVE_PHOSPHORYLATION、KRAS_SIGNALING）+ 文献汇总 MDCK 核心轴（Partial/Hybrid EMT vs Full EMT、极性/紧密连接 `CDH1/CLDN1/OCLN/TJP1/PARD3/SCRIB/LLGL2`、抗凋亡 `BCL2L1/BCL2/MCL1/BAX/CYCS`、失巢凋亡抵抗 Anoikis、干性/重编程标记、Tirosh 细胞周期 S/G2M 基因集）。

---

### 模块 2：公共犬源 MDCK 多队列数据获取与清洗

#### [NEW] `scripts/01_download_public_data.py`
下载并校验以下 5 个已核实可直连的犬源 MDCK 公共队列（均做 MD5/行列完整性与样本注释核验）：

| 队列 | 来源与物种 | 样本设计 | 核心分析角色 |
| :--- | :--- | :--- | :--- |
| **`GSE164488`** | 犬源 MDCK Bulk RNA-seq raw counts (`879 KB`) | 24 样本：MDCK-II（上皮稳定亚株）vs MDCK-NBL2（ATCC CCL-34 经典亲本）基线对比 + **上皮 (Untreated) → 部分 EMT (Partial EMT) → 完全 EMT (Full EMT)** 三级梯度（每组 `n=3`） | 主队列：演练三级梯度单调趋势建模、跨亚株基线对比、组内稳定性过滤与通路/TF 推断 |
| **`PMC11649150`** | 犬源 MDCK RNA-seq DEG 全表 (`journal.pone.0311069.s002.zip`, `52.7 MB`) | WT 高成瘤（10/10 裸鼠成瘤）vs Bcl-xL KO BY-02 低/无成瘤（0/10 裸鼠成瘤） | 正交成瘤金标准验证队列：校验候选标志物在真实动物成瘤差异中的方向一致性 |
| **`GSE14837`** | 犬源 MDCK Affymetrix Canine 2.0 芯片 (`1.07 MB`) | MDCK 早代次 (`n=3`) vs 晚代次 (`n=3`)，相同培养条件 | 传代演化/自发转化对照队列：识别连续传代中极性/紧密连接丧失与转化漂移基因 |
| **`GSE85534`** | 犬源 MDCK MARS-seq 单细胞 (`467 KB`) | Fresh MDCK (`54` 细胞) vs Cryopreserved 冻存复苏 MDCK (`45` 细胞) | 冻存复苏稳定性基线：经验性界定冻存-复苏高敏波动基因黑名单（服务你的分装冻存流程） |
| **`GSE214938` (`GSM6618605`)** | 犬源 MDCK 10x Genomics 3' scRNA-seq (`112 MB`) | 低 MOI 10x 原始矩阵（30,959 犬+病毒基因），严格过滤 `viral_umi == 0` 提取数千个纯净未感染犬源 MDCK 细胞 | 真实 10x 单细胞预演队列：实测犬源质控、双轨细胞周期与 4 维稀有亚群检出方法 |

---

### 模块 3：多队列 Bulk 深度分析、跨队列共识与三层标志物清单

#### [NEW] `scripts/02_bulk_multicohort_analysis.py`
1. **`GSE164488` 全流程分析**：
   - 使用 `PyDESeq2` 完成两套核心对比：
     - **基线亚株差异**：`MDCK-NBL2` (Untreated d0/d4) vs `MDCK-II` (Untreated d0/d4)，挖掘相同培养条件下不同 MDCK 亚株的内在恶性倾向差异。
     - **三级梯度单调趋势建模**：按 `Epithelial (0) → Partial EMT (1) → Full EMT (2)` 建立序贯趋势检验（DESeq2 连续协变量模型 + Spearman 单调相关性 + 组内 `n=3` 重复 CV 稳定性过滤），区分“仅在完全 EMT 变化”与“在部分 EMT 即启动的早期预警标志物”。
2. **`PMC11649150` 真实成瘤性队列解析**：
   - 解压提取 `B_vs_A.gene_DE.addAnno.xls`，核验 `B` vs `A` 方向（结合原文验证 `BCL2L1`/Bcl-xL 下调、`CYCS`/BAX 通路上调方向），统一映射到犬源 Ensembl ID 与人类 1:1 同源 Symbol。
3. **`GSE14837` 早/晚代次芯片重分析**：
   - 解析 `GPL3738` 探针注释（同步下载平台注释表）聚合到基因水平，执行经验贝叶斯调节 t 检验（moderated t-test, Benjamini-Hochberg FDR）评估传代驱动的转录漂移。
4. **`GSE85534` 冻存复苏扰动黑名单**：
   - 比较 Fresh vs Cryo MDCK 单细胞的 Pseudobulk 与单细胞分布偏移，识别易受冻存复苏应激影响（如热休克 HSP、即刻早期 IEG `FOS/JUN/EGR1`、核糖体/线粒体比例漂移）的基因集，标记 `freeze_thaw_sensitive = True`。
5. **上游调控网络与通路富集**：
   - `gseapy` prerank GSEA（MSigDB Hallmark + KEGG + Reactome）对比多队列共享通路。
   - `decoupler`（CollecTRI 转录因子活性 + PROGENy 14 条经典肿瘤信号通路活性，如 MAPK、PI3K、TGFb、EGFR、NFkB、WNT、p53、Hypoxia、JAK-STAT）。
6. **跨队列共识融合与三层实用标志物产出**（输出 `results/tables/mdck_biomarker_panel_3tiers.xlsx` 及分表 CSV）：
   - 对每个基因计算综合证据分（跨队列一致方向数、梯度单调性、信噪比/最小表达丰度、组内 CV 稳定性、是否规避冻存黑名单、是否细胞周期独立）：
     - **Tier 1 — 细胞表面膜蛋白标志物（FACS 分选面板）**：高置信跨膜/质膜表面蛋白，标注明暗极性（高成瘤富集型 vs 低成瘤富集型），直接服务于后续流式分选稀有亚群做体外软琼脂/裸鼠验证。
     - **Tier 2 — 高稳定性 qPCR / 转录本 QC 面板**：精选 20–40 个高表达、低组内 CV、非周期依赖、跨冻存稳定、呈单调梯度的正负向标志物（可用于构建“MDCK 成瘤风险指数”并做日常传代放行监控）。
     - **Tier 3 — 上游核心调控因子与信号开关**：核心 TF 与通路枢纽节点（结合 `decoupler` 与多队列共现），解释成瘤性分化的上游驱动机制。

---

### 模块 4：真实犬源 MDCK 10x 单细胞预演与 4 维稀有亚群检出实测

#### [NEW] `scripts/03_scrna_pilot_rare_subpops.py`
在 **`GSM6618605`（未感染纯净犬源 MDCK 10x 3' 细胞）**上端到端实测你后续实验的单细胞核心分析流程：

1. **犬源 10x 原始矩阵过滤与质控**：
   - 从原始 barcode 矩阵基于 UMI 拐点曲线（knee/inflection + `min_genes`, `min_counts`）提取真实细胞，剔除所有 `viral_umi > 0` 的病毒感染细胞。
   - 精确识别犬源线粒体基因（来自 `canine_gene_annotation.tsv` 的 `MT` 染色体列表，而非简单正则 `^MT-`，因为犬源 Ensembl 线粒体基因常命名为 `ND1/COX1/ATP6` 等无 `MT-` 前缀——这是犬源 scRNA-seq 最常见暗坑！）。
   - 执行 `Scrublet` 双细胞去除与 MAD 自适应异常值过滤。
2. **双轨细胞周期并行处理**：
   - **Track A（未回归周期）**：用犬-人同源映射的 Tirosh S/G2M 基因集打分并分期（G1 / S / G2M），保留增殖态占比视图。
   - **Track B（非周期依赖视图）**：采用 `S_score - G2M_score` 差值回归 + **G1 期细胞亚集内独立降维聚类**双验证，剥离增殖噪音，暴露内在的 EMT/极性/抗凋亡/干性异质性。
3. **4 维稀有高/低成瘤样亚群识别实测**：
   - **维度 1（共识模块打分 + 尾部/双峰检验）**：利用模块 3 产出的犬源 MDCK 高/低成瘤共识基因集，在单细胞上同时运行 **Scanpy 均值控制打分** 与 **Rank-based（类 AUCell/UCell 抗 dropout）打分**；拟合两分量高斯混合模型（GMM）+ Dip 双峰检验 + 经验 95%/99% 分位阈值，定位单一未处理 MDCK 群体内部是否已预存 1%–5% 的“高成瘤样/部分 EMT 逃逸细胞”与“低成瘤样上皮稳态细胞”。
   - **维度 2（无监督稀有细胞检测 + 高分辨率微簇稳定性）**：实现 **GiniClust 思路**（基于高 Gini 系数基因筛选稀有特异表达特征）结合 **IsolationForest / 局部密度异常分数（类 FiRE）** + 多分辨率 Leiden 扫描（`res = 0.4, 0.8, 1.5, 2.5`）及 Bootstrap 亚簇稳定性评估，捕捉先验基因集之外的未知稀有微簇。
   - **维度 3（单细胞拷贝数变异亚克隆推断 — `infercnvpy`）**：将犬源 `ENSCAFG` 映射到犬染色体 `1–38 + X` 基因组坐标，以群体中位数/低变异核心细胞为基线运行 `infercnvpy` 滑动窗口 CNV 推断与 CNV 亚克隆聚类，评估单株 MDCK 内部是否存在携带染色体片段增益/缺失（呼应 78±2 核型漂移）的稀有亚克隆，并检验 CNV 得分与转录组高成瘤得分的相关性。
   - **维度 4（抗凋亡 / 失巢凋亡抵抗 / 混合 EMT / 代谢可塑性状态轴）**：在单细胞水平构建 4 个功能状态轴（线粒体凋亡抗性 `BCL2L1/MCL1` vs `BAX/CYCS/TNFRSF10A`、失巢凋亡抵抗、上皮-混合E/M-间质二维象限、糖酵解 vs OXPHOS），绘制单细胞功能状态地形图。
   - **交叉收敛验证**：计算 4 个维度识别出的稀有细胞集合的重叠度（Jaccard / 超几何富集），验证高置信稀有亚群是否同时在转录组打分、无监督微簇、功能轴和 CNV 上收敛。

---

### 模块 5：面向未来 10 样本实验的可复用生产管线与测序设计计算器

#### [NEW] `scripts/04_future_mdck_scrna_pipeline.py`、`templates/future_samples_manifest.csv`、`templates/pipeline_config.yaml`
设计为可直接命令行运行的标准化模块（`python scripts/04_future_mdck_scrna_pipeline.py --manifest templates/future_samples_manifest.csv --config templates/pipeline_config.yaml --outdir out/`），核心特性：
- **标准输入接口**：支持 Cell Ranger 输出的 `.h5` 或 `matrix.mtx.gz + features.tsv.gz + barcodes.tsv.gz`，自动兼容 `CanFam3.1` 与 `CanFam4 (UU_Cfam_GSD_1.0)` 的 Ensembl ID / Symbol 混合命名。
- **三层防伪重复统计模块**：
  1. `layer1_pseudobulk_monotonic()`：按样本管（9 管：弱3/中3/强3）聚合 Pseudobulk，分别对“全部细胞”和“仅 G1 期细胞”运行 `PyDESeq2` 序贯趋势模型（`~ tumorigenicity_rank`）+ 组内 CV/ICC 稳定性打分 + 两两非重叠区间检查。
  2. `layer2_parental_heterogeneity_trace()`：将强/中/弱标志物基因集与 CNV 亚克隆图谱回投到**亲本（`n=1`）单细胞数据**中，计算亲本内的模块方差、Hartigan's Dip 双峰性/偏度与 kNN 邻域映射（label transfer / cosine similarity），定量回答“强/弱亚株的表型在亲本中占比多少（预存克隆选择 vs 新生演进）”。
  3. `layer3_orthogonal_consensus_integration()`：自动加载本次预实验产出的 `mdck_biomarker_panel_3tiers.csv` 与 `freeze_thaw_blacklist.csv`，输出 **Tier A（内外双重验证高置信）** vs **Tier B（你实验特有候选新机制）** 分层标志物，并自动输出 4 维稀有亚群检出报告（包括：弱成瘤组中隐藏的“强成瘤样逃逸细胞”精确比例与跨 3 管一致性、亲本中预存的“强/弱成瘤样种子”比例）。

#### [NEW] `scripts/05_power_calc_and_report.py`
- **稀有亚群检出测序设计计算器**：基于二项分布 / 负二项抽样模型，针对不同目标稀有亚群比例（`0.1%`, `0.5%`, `1%`, `2%`, `5%`）与最小可靠成簇细胞数（如 `≥ 20` 或 `≥ 50` 个单细胞才能稳定独立聚类和调用差异基因，把握度 `≥ 95%`），定量计算：
  - 每个样本管（含亲本 vs 弱/中/强每管）建议捕获的**目标有效单细胞数**
  - 针对犬源参考基因组注释率与捕获低表达 TF/表面蛋白的**建议单细胞测序深度（reads/cell）**
  - 针对“冻存管复苏传代几次再送测序”的**批次控制 SOP 建议**（同步复苏时间、固定融合度 70–80% 消化、温和短时间解离防应激伪影、避免按分组分批建库导致批次与成瘤性完全共线）。
- **出版级可视化与综合报告产出**：自动汇总所有表与图，并在 Artifact 目录生成结构化分析总结报告。

---

## Verification Plan

### Automated Tests
1. **数据与注释完整性校验**（在 `00`、`01` 完成后自动断言）：
   ```bash
   python3 -c "
   import pandas as pd
   ann = pd.read_csv('resources/canine_gene_annotation.tsv', sep='\t')
   assert len(ann) > 18000, 'Canine gene table too small'
   assert ann['human_ortholog_symbol'].notna().mean() > 0.55, 'Ortholog mapping rate too low'
   assert (ann['chromosome'] == 'MT').sum() >= 10, 'Canine MT genes missing'
   print('Resource checks passed:', ann.shape, 'MT genes:', (ann['chromosome']=='MT').sum())
   "
   ```
2. **Bulk 多队列与单细胞实测端到端执行验证**：
   ```bash
   python3 scripts/00_build_canine_resources.py
   python3 scripts/01_download_public_data.py
   python3 scripts/02_bulk_multicohort_analysis.py
   python3 scripts/03_scrna_pilot_rare_subpops.py
   python3 scripts/05_power_calc_and_report.py
   ```
   验收标准：所有脚本零报错退出；`GSE164488` 基线与三级梯度识别出生物学一致的 EMT/极性/增殖特征（如 `CDH1/CLDN1` 随 EMT 下降、`VIM/FN1/ZEB1/SNAI2` 上升）；`PMC11649150` 方向校验确认 `BCL2L1` 符合实验敲除方向；`GSM6618605` 成功过滤出未感染犬源 MDCK 细胞并输出完整的双轨周期视图、4 维稀有亚群表与 `infercnvpy` 图谱；全部图表非空且尺寸/可读性核验通过。
3. **未来 10 样本生产级管线合成数据回归测试**（[NEW] `tests/test_future_pipeline_synthetic.py`）：
   ```bash
   python3 tests/test_future_pipeline_synthetic.py
   ```
   从真实犬源 MDCK 单细胞基线构建一个包含 10 个标准 10x 样本的模拟数据集（`Parental` × 1、`Weak` × 3、`Medium` × 3、`Strong` × 3），人为植入已知的：
   - ① 单调成瘤梯度基因（应被 Layer 1 召回）；
   - ② 仅在 `Medium` 组突变的随机单克隆漂移基因（应被 Layer 1 单调趋势过滤剔除）；
   - ③ 弱成瘤组中 2% 隐藏的“强成瘤样逃逸细胞”与亲本中 5% 预存的强/弱种子（应被 Layer 2 + 4 维稀有亚群模块准确检出，召回率与精确度自动化断言通过）。

### Manual Verification
- 我将使用 `view_file` 逐张人工审查生成的核心图表（多队列火山图/热图、三层标志物总览、犬源 10x 双轨 UMAP、4 维稀有亚群收敛图、`infercnvpy` 核型热图、测序效能曲线），确保无文字重叠、色阶清晰、生物学解读严谨，最后汇总为可读性强的 Walkthrough 报告交付给你。
