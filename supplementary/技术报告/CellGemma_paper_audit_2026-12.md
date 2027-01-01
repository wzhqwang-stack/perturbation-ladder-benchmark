# CellGemma 论文全文审计：基线体系、指标、地板/天花板与预训练语料

审计对象：`Predicting Transcriptional Responses to Diverse Perturbations with CellGemma`（Google DeepMind，2026-12-01）
审计目的：核清论文②「已有工作基线中没有置换/随机地板」这一声称，是否被 CellGemma 推翻、强化或无关；并给出可直接入文的英文限定句。
审计方式：只读。下载官方 PDF 全文（92 页）后用 PyMuPDF 抽文本，对 92 页做全文正则检索 + 逐页精读；另核 Hugging Face 模型卡、DeepMind 产品页、alphaXiv 元数据、CZ CELLxGENE 收录页。所有原文摘录均可在所引 PDF 页码复核。

---

## 1. 结论摘要

**CellGemma 强化（而非推翻）论文②「无置换地板」的声称，但要求把措辞从「没有地板」收窄为「没有置换/标签打乱地板」。** 该文在 32 个 held-out 设置上并列了 8 个学习型基线，另设 mean-shift、unperturbed-control（零效应）与 split-half 重复上界三个参照；全文没有任何 permutation / label-shuffled / chance / random-profile 基线（`shuffl` 零命中，`permut` 仅 1 次且是「permutation-invariant attention」）。**它确实有地板和天花板**——地板是「预测零变化」的 control cell，天花板是 split-half 重复上界，且 headline 指标就在这两点之间归一化；因此论文②若含「既有工作没有 floor/ceiling」类表述，必须改写。
**整体置信：高置信**（基线枚举、指标定义、上界定义均有一手原文；唯一低置信项是 717 个预训练数据集是否含 Pelka/Chen 2021 结直肠图谱，见 §7、§10）。

一句话回答任务四问：论文编号 `deepmind-media:gemma/cellgemma-report`（无 DOI），发布日期 **2026-12-01**；基线**不含** chance/permutation/shuffled 地板；对论文②声称的判定为**强化（需限定改写）**。

---

## 2. 论文定位与发布日期

| 项 | 值 | 证据 |
|---|---|---|
| 标题 | Predicting Transcriptional Responses to Diverse Perturbations with CellGemma | PDF p.1；alphaXiv 标题页 |
| 发布者/机构 | Google DeepMind（合作：UPenn、Google Research、UMich） | PDF p.1 作者栏 |
| 发布日期 | **2026-12-01** | PDF p.1 首行 `2026-12-01`；alphaXiv「提交于 2026年12月1日」；HF 模型 `lastModified` 2026-12-01T13:21:17Z |
| DOI | **无**（全文无论文级 DOI；仅参考文献含 DOI） | 全文检索 `doi` 仅命中 p.43–46 参考文献条目 |
| 论文编号 | **`deepmind-media:gemma/cellgemma-report`**（alphaXiv 注册 id）；PDF 路径 `gemma/cellgemma-report` | alphaXiv URL；PDF 实际地址 `https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf` |
| 预印本状态 | 非 arXiv、非 bioRxiv；DeepMind 自托管报告 + alphaXiv 索引（v1） | PDF 参考文献中的 arXiv/bioRxiv 条目均属他人工作；全文无自身 arXiv/bioRxiv 编号 |
| 篇幅 | 92 页 | PDF `page_count=92` |
| 文件校验 | SHA-256 `2bc6a2c2274f14bbab0afdad8dfdecb010e6844645d7f0885d92acf4bac69df8`；18,031,541 bytes | 本地下载后计算 |

**取证路径（三条线指向同一 PDF）**
1. DeepMind 产品页 `https://deepmind.google/models/gemma/cellgemma` 的 “Read the paper”。
2. Hugging Face 模型卡 `https://huggingface.co/google/cellgemma-e4b` 顶部链接区。说明：该页 `cardData` 无 `paper` 字段，正文抽取只解析出 Hugging Face / GitHub / Launch Blog / Documentation 四个链接，Paper 链接的 href 因 HF 直连被网络阻断未能读取；但模型卡正文与论文标题、摘要、32-setting 表格逐项一致，可确认同源。
3. 官方发布博客（uniblog 转载页）明确写 “Read the full scientific preprint: … (PDF)”，href 即 `https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf`，与 alphaXiv id `deepmind-media:gemma/cellgemma-report` 的路径完全对应。

> 本地存档：[cellgemma-report.pdf](<论文①-manuscript/_eval/cellgemma/cellgemma-report.pdf>)（92 页，18.0 MB）；机读文本 `cellgemma-report.txt` 同目录，供复核页码与检索命中。

---

## 3. 完整基线清单

### 3.1 主表口径：8 个学习型方法 + 3 个参照，共 11 列

下表把 CellGemma 本身也列出以便对照：共 12 行 = CellGemma + 8 个 competing methods + 3 个参照；主表实际比较列为 11 列（不含 CellGemma）。

原文（p.6）：

> “We evaluate **eight competing methods** spanning four architectural classes alongside the **mean-shift baseline**, all scaled to the full transcriptome: (i) single-cell foundation models, represented by the autoregressive C2S-Scale 27B [42] … alongside scGPT retained as the canonical masked-expression encoder; (ii) distributional models optimizing Maximum Mean Discrepancy (MMD) … comprising Tx1-3B [16] and STATE-SE 600M [2] coupled with a STATE-ST set-transformer head; (iii) prior-network and conditional chemical and genetic models, including TxPert [64], GEARS [43], and a full-transcriptome multilayer perceptron (MLP) …; and (iv) linear decomposition baselines, represented by the alternating least squares (ALS) decomposition Rhaister [57] and the empirical mean-shift baseline.”

| # | 方法 | 类别 | 覆盖设置 | 关键证据 |
|---|---|---|---|---|
| 1 | **CellGemma** | 自回归 LM（Gemma 4 E4B） | 32/32 | p.6；p.5「the only method that covers all 32 settings」 |
| 2 | C2S-Scale 27B | 自回归 LM（Gemma 2 27B） | 32 | p.6；p.5「text conditioning enables CellGemma and C2S-Scale to evaluate all 32 settings」 |
| 3 | TxPert | 图注意力 + 多知识图谱 | 30 | p.6；p.6「30.8% across its 30 applicable settings」 |
| 4 | GEARS | GNN + GO 图 | 16 | p.6；p.8「GEARS on 0 of 16」 |
| 5 | scGPT | masked-expression 编码器 | 11–30 区间内 | p.6；p.35 架构与重训头 |
| 6 | STATE-SE 600M | MMD 分布模型 + STATE-ST head | 11–30 区间内 | p.6；p.34 |
| 7 | Tx1-3B | MMD 分布模型 + STATE-ST head | 11–30 区间内 | p.6；p.34 |
| 8 | MLP | 两层全连接，Morgan 指纹 / ESM-2 | 11–30 区间内 | p.6；p.36 |
| 9 | **Rhaister** | 加性线性模型（ALS 分解） | 13 | p.6；p.36；p.53 明确写 Rhaister 为 `Additive linear model` |
| 10 | **Mean Shift（MS）** | 非学习参照：总体平均位移 | 32 | p.6；p.34 式 M.12 |
| 11 | **Upper Bound（UB）** | 非学习参照：split-half 重复上界 | 32 | p.34；p.38 式 M.13 |
| 12 | **Control Cell（CC）** | 非学习参照：预测零变化 | 32 | p.33；p.66 表头 `CC` |

> 注：p.66 的表头为 `CG TxPert GEARS scGPT Tx1-3B SE600M Rhaist MLP C2S MS UB CC`，并在表注写明 “Reference baselines (italics): MS, mean shift; UB, upper bound; CC, control cell.” —— 这就是完整的 11 列，**没有任何 permutation / random / shuffled 列**。

### 3.2 逐项对照任务清单

| 任务要求核查的基线 | 是否在 CellGemma 基线中 | 证据 |
|---|---|---|
| GEARS | **是** | p.6 第 (iii) 类；p.35–36 实现细节；p.8「0 of 16」 |
| scGPT | **是** | p.6 第 (i) 类；p.35 架构 |
| State | **是**（STATE-SE 600M + 重训 STATE-ST head） | p.6 第 (ii) 类；p.34 |
| CPA | **否**（仅引言引用，未进基准） | `\bCPA\b` 全文仅 1 次：p.2 引言 “latent-space models … such as scGen [32], CPA [33], and chemCPA [22]”；基准段落与 12 张结果表（A.9–A.20）均无 CPA 列 |
| 线性 | **是**（Rhaister，ALS 加性线性） | p.6 第 (iv) 类；p.53 `Additive linear model` |
| MLP | **是**（两层，Morgan/ESM-2 条件化） | p.6 第 (iii) 类；p.36 |
| mean | **是**（Mean Shift，式 M.12） | p.6；p.34 |
| **chance / permutation / shuffled / random 地板** | **否** | 见 §3.3 负证据 |

**结论：基线含 mean、linear、MLP、GEARS、scGPT、State；不含 CPA；不含任何 chance/permutation/shuffled/random 地板。**

### 3.3 「无置换地板」的负证据（可复核的检索留痕）

对 92 页机读全文做大小写不敏感正则检索，结果如下：

| 检索词 | 命中数 | 命中位置与含义 | 是否构成地板 |
|---|---|---|---|
| `shuffl` | **0** | — | 否 |
| `permut` | **1** | p.34：「an 8-layer bidirectional transformer with **permutation-invariant** attention over unordered cell sets」——描述 STATE-ST 对集合顺序不变，与标签置换检验无关 | 否 |
| `chance` | **2** | p.6：「assigning zero places unsupported splits below the **0.50 chance level** on bounded metrics like ROC-AUC」；p.38：「ROC-AUC, where **chance expectation is 0.50**」——仅说明 ROC-AUC 的随机期望，未作为基线计算 | 否 |
| `random` | 24+（全部逐条核过） | p.5「random splits」；p.10/p.38/p.56「random subsample」（训练数据降采样）；p.31「control pseudobulks are sampled uniformly at random」「randomly within this pool」；p.32「random pairing」（OT 消融）；p.34「randomly partitioned into two equal halves」（上界构造）；p.38「random guessing」 | 否 |

补充：p.8 的 Figure 3 图注把归一化零点写成 “scaled from zero (**unperturbed control**; predicting no change)”，再次确认其地板是零效应对照，而非「借用另一条件的真实扰动谱」。

> 残余风险：图内文字为位图，文本抽取可能漏掉图中标注。但方法枚举（p.6）、11 列表头（p.66）、12 张逐设置表（A.9–A.20）三处独立列名一致，且都不含 permutation 列，故该负证据定为**高置信**。

---

## 4. 评价指标与划分定义

### 4.1 划分：7 类 withheld 轴 × 10 数据集 = 32 settings

原文（p.5）：

> “We evaluate these regimes across four drug, three genetic, two cytokine, and one clinical dataset, spanning in vitro cell lines and in vivo patient cohorts (**seven regimes, 10 datasets, 32 settings**). … holdout splits are harmonized across co-trained screens by canonical chemical structure, perturbation modality, target gene symbol, and cellular context so that perturbations held out for evaluation do not appear in another dataset's training split.”

Figure 2b 的七类轴与配额（p.7）：Unseen Pert. × Cell Contexts（6/32）、Unseen Context（6/32）、Unseen Donor（2/32）、Unseen Study（1/32）、Unseen Perturbagen（11/32）、Unseen Mechanism（3/32）、Unseen Gene Pair（3/32，both/one/both-unseen）。合计 32。

数据集（p.6、p.7）：Tahoe-100M、EmeraldBay、SciPlex 3、L1000、Nadig/Replogle（HepG2/Jurkat/K562/RPE1 四系）、VCC、Norman、Parse 10M PBMC、Dong PBMC、TISCH2。

### 4.2 指标：19 项，两大族 + 分布距离

原文（p.6）：

> “Magnitude and direction metrics, comprising **Pearson correlation on differentially expressed genes (DEGs; Pearson Δ), DEG R², and the Spearman rank correlation of predicted versus observed log fold changes over significant DEGs (DE Spearman LFC)** … Ranking metrics (**ROC-AUC, PR-AUC, significance recall, and gene-set overlap**) …”

精确定义（p.37）：

- **Pearson Δ**：`r_δ` = 预测效应向量 `δ̂ = ȳ_pred − x̄_ctrl` 与真实效应向量 `δ = ȳ_real − x̄_ctrl` 在全部 G 个基因上的 Pearson 相关；这是论文的 headline 指标。
- **DEG R²**：在 top-K DEG（K = 10/20/50/100，按真实 Wilcoxon 统计量或 |LFC| 排序）上，平均真实谱与平均预测谱的 R²。
- **DE Spearman LFC**：在真实显著 DEG（FDR < 0.05）上，预测 LFC 与真实 LFC 的 Spearman 相关。
- **DE direction match**：显著 DEG 上预测符号与真实符号一致的比例。
- **ROC-AUC / PR-AUC**：以真实显著性 `I(FDR_real < 0.05)` 为二值标签、以 `−log10(max(FDR_pred, 1e−10))` 为排序分数，逐扰动计算。
- **DEG overlap（Overlap@N）**：Jaccard，N ∈ {50, 100, 200, 500, |S_real|}。
- **DEG MMD / 1-Wasserstein**：在 top-K DEG 坐标上、每条件 N ≤ 500 细胞的分布距离（RBF 核，γ = 1/K）。

### 4.3 聚合：Normalized Recovery 与 Benchmark Score

原文（p.38，式 M.13）：

> “NormalizedRecovery(m) = (1/|S_m|) Σ_{s∈S_m} (v_{m,s} − v_{ctrl,s}) / (v_{upper,s} − v_{ctrl,s})”

- 0 = unperturbed control（预测零变化）；1 = split-half 重复上界（原文称 “replicate noise floor”）。
- Benchmark Score（式 M.14）= 在全部 32 设置上取均值，模型不支持的设置记 0，用以惩罚覆盖不足。

### 4.4 统计与不确定性

- 逐设置为「held-out perturbation–cell line pairs」的均值，误差为 **s.e.m.（对 pair 求）**（p.66 表注）。
- 与最强竞争方法的逐设置比较用 **单侧 Wilcoxon signed-rank，按 perturbation 与 cell line 配对，BH 校正**（p.66 表注）；全基准共 146 组配对比较（p.9）。
- 数据缩放的阴影带是 **bootstrap over settings 的 ±1 s.e.m.**（p.56），不是对采样种子。

---

## 5. 是否报告 ceiling / noise floor

**是。CellGemma 明确报告了天花板，并把指标定义在「零效应地板—重复上界」之间。**

地板（p.33）：

> “**Unperturbed Control Baseline.** As a non-responsive baseline, the unperturbed control predictor assumes zero perturbation effect (Δ̄ = 0), outputting the paired control cell's unperturbed expression profile … This establishes the **lower performance bound** corresponding to predicting no biological change.”

天花板（p.34）：

> “**Split-Half Replicate Upper Bound.** To establish an **empirical performance ceiling** that reflects intrinsic biological noise and experimental variability, we evaluate a split-half replicate upper bound. For each perturbation condition, observed ground-truth perturbed cells are randomly partitioned into two equal halves: one half is treated as the pseudo-prediction while the remaining half serves as the ground-truth evaluation reference.”

归一化（p.38）：

> “0 still denotes the unperturbed control error and **1 denotes the replicate noise floor**.”

各数据集 ceiling 的跨度（p.6）：

> “experimental signal ceilings vary across datasets (**from 0.59 on L1000 to 0.98 on Norman**), making raw metric values incomparable across assays.”

**判断**：CellGemma 具备论文②框架三件套中的两件——**零效应地板 + 重复上界天花板**，且用二者做线性归一化；缺的正是第三件「borrow-a-real-profile 的置换地板」。这使论文②的边际贡献更锐利，而不是被抹平。

**一处需要留意的内部不一致**：p.8–9 写 “Under the convention of recent evaluation frameworks [3], where the **mean-shift baseline defines zero**, every learned baseline scores negative.”；但式 M.13 与 Figure 3 图注（p.8）都把 **unperturbed control 定为 0**、上界定为 1，mean shift 在该尺度上是 0.327（p.6），并非 0。p.8–9 那句是「若改用 mean-shift 作零点」的修辞性换轴，不是本文实际口径。审计时按 M.13 为准；但这句话本身在论文②引用时不要照抄，否则会与「control = 0」的定义冲突。

---

## 6. 是否处理采样随机性（温度 0.7、多采样、多种子）

**部分处理；基准评测的采样次数与种子未报告。**

原文只有一句（p.26）：

> “For evaluation, we run inference with CellGemma using **stochastic temperature sampling (T = 0.7)**.”

模型卡把该设置写成「与评测一致」的推荐值：`do_sample=True`、`temperature=0.7`、`max_new_tokens=8192`（HF 模型卡 “Best Practices → Sampling Parameters”）。解码器是**确定性** MLP（p.27–28，式 M.9），因此每个条件的预测只随 LM 的一次（或多次）随机解码而变。

审计结论：

| 项 | 状态 | 证据 |
|---|---|---|
| 温度 | 报告，T = 0.7 | p.26；HF 模型卡 |
| 每条件生成次数 | **未报告** | 全文仅 p.26 一句；`greedy` 0 命中；无 “n samples / draws / generations per condition” 表述 |
| 随机种子 | **未报告**（基准部分） | `seed` 命中均为湿实验 “Seed & single-drug dose” 或细胞铺板，非评测种子 |
| 采样方差 | **未报告**；误差棒是跨条件 s.e.m.，不含解码噪声 | p.66 表注；p.56 bootstrap over settings |
| 例外：虚拟筛选 | 报告 M = 10 repeats at T = 0.7 | p.39：「(M = 10 repeats per perturbation at T = 0.7)」——仅用于 GPNMB 虚拟筛选，不是 32-setting 基准 |

**含义**：32-setting 的 Pearson Δ 是否对 T = 0.7 的单次解码稳健，无法从论文判断；论文②若批评「随机性未被量化」，CellGemma 是一个可引用的当代例证（它有随机解码，但没有 seed/draw 方差）。这一点与论文②的「三种子」纪律形成清晰对照。

---

## 7. 预训练语料是否含 CELLxGENE / 是否可能见过 Chen 2021、Pelka 结直肠数据

### 7.1 确定的事实：CELLxGENE 是 CPT 的主语料之一

原文（p.24）：

> “continued pre-training (CPT) on 445 million cell sentences spanning **CZ CELLxGENE and the Human Cell Atlas (45%)**, scBaseCount (45%), and WikiCrow gene summaries (10%)”

原文（p.30）：

> “**CZ CELLxGENE & HCA.** A single-cell pretraining corpus aggregating **717 curated public scRNA-seq datasets** across diverse human tissues, primary cell types, and developmental stages from CZ CELLxGENE Discover and the Human Cell Atlas (HCA)”

规模（p.48 图）：CZ（CELLxGENE + HCA）**143.4 M → 143.4 M** emitted cell sentences；Stage 1 合计 445.7 M → 245.1 M。论文把这一阶段描述为 “baseline single-cell corpora”（p.23）、摘要写 “pretraining on **unperturbed** single-cell atlases”（p.3）。

### 7.2 两套不同的结直肠图谱，且都在 CELLxGENE 上

- **论文① 的 “Chen 2021” 是 HTAN VUMC COLON MAP，不是 Pelka。** Chen, B. 等，Cell 2021（PubMed 34910928，“Differential pre-malignant programs and microenvironment chart distinct paths to malignancy in human colorectal polyps”）；CZ CELLxGENE collection `a48f5033-3438-4550-8574-cdff3263fdfd`。论文① 使用的 DIS dataset 为 `e40c6272…`（65,088 细胞/30 供者/33,703 基因/TruDrop），VAL 为 57,723 细胞/26 供者/59 标本（来源：`_eval/audit_A_data_claims.md` 第 102–103 行，当轮 CXG Curation API + h5py 实测）。
- **Pelka 2021 是另一套独立图谱。** CZ CELLxGENE collection `4d82bd8e-8827-410b-8fc7-685b7dd92585`，页面摘要写 “transcriptionally profiled **371,223 cells** from colorectal tumors … Publication Pelka et al. (2021) colorectum colon”；论文① 使用的 h5ad 为 168,295×38,361、62 供者（同上审计第 104 行）。（该 Collection 页为 JS 渲染，正文抽取为空；371,223 这一数字取自搜索引擎对该 URL 的索引摘要，故列为二手定位、一手待核。）
- 结论：**不能把 “Chen 2021” 与 “Pelka” 当作同一套数据**。论文① 的主队列是 Chen 2021（COLON MAP），Pelka 是独立的外部对照/复现队列；两者都在 CELLxGENE 上，但 dataset ID、细胞数、供者数均不同。

### 7.3 是否「见过」：高置信推测，但论文未披露

- 论文只给 **717 这个总数**，没有列出数据集清单、没有给 CELLxGENE collection/dataset ID。因此**无法从论文确认** Chen 2021（COLON MAP）或 Pelka 2021 是否在那 717 个里。
- 但论文① 的 DIS/VAL 本身就是 CELLxGENE 上的两个 dataset，而 CellGemma 的 CPT 明确声明使用 “717 curated public scRNA-seq datasets … from CZ CELLxGENE Discover and the Human Cell Atlas”。在这一覆盖口径下，**论文① 主队列被纳入 CPT 的概率很高**。定级：**高置信推测，非论文确认事实**。
- 关键限定：CPT 用的是**基线（未扰动）表达**，不是扰动标签。即使见过 Chen 2021 / Pelka 2021，泄露的是结直肠肿瘤与癌前病变的**基线表达分布、细胞类型构成、供者结构**，不是药物或 CRISPR 的扰动响应。对论文② 的 T4（bulk CRC 药物数据）不构成扰动标签泄露；但若论文② 或论文① 在同一批 CRC 单细胞上比较表征/基线，必须声明这一层潜在重叠。
- **论文自身的 overlap 审计没有覆盖这一层**。p.33 的 “Pretraining Cutoff and Overlap Verification” 只做了三件事：Gemma 4 文本预训练 cutoff（2025-01）、gene token 随机初始化、以及 CellGemma 训练数据与 Gemma 4 文本语料的 13-gram 重合（0 重合）。它**没有**做 CPT（CELLxGENE/HCA/scBaseCount）与 10 个微调/评测数据集之间的**细胞层面重合审计**。这是可被审稿人追问的口子。

### 7.4 一个反向细节：CELLxGENE 并非「只收未扰动数据」

CZ CELLxGENE 的投稿规范明确**拒收 drug screens**，但**接受 genetic perturbation**（CRISPR activation / interference / knockout screens），并给出 `genetic_perturbation_id`、`genetic_perturbation_strategy` 字段标准（来源：`https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data`）。因此：

- 「CPT 只含未扰动图谱」是作者的**设计陈述**（p.23、p.3），不是归档库的硬约束；
- 若作者未额外过滤，CELLxGENE 中的 CRISPR 筛选数据理论上可进入 CPT；论文未说明过滤规则。
- 这进一步支持把「是否见过某套数据」列为**待证**，而不是替作者下结论。

---

## 8. 判断：对论文②「已有工作无置换/随机地板」的影响

### 8.1 判定：**强化（需限定改写）**，不是推翻，也不是无关

| 论文②的子声称 | CellGemma 的影响 | 判定 |
|---|---|---|
| 「已有工作的基线里没有 permutation/随机地板」 | 8 个学习型基线 + mean-shift + control + upper bound，全文无 permutation/shuffled/chance/random-profile 基线 | **强化**（高 profile 佐证对象） |
| 「其基线多为 mean/linear/MLP」 | CellGemma 有 mean-shift、Rhaister（linear）、MLP，但只占 11 列中的 3 列；另有 GEARS、scGPT、STATE-SE、Tx1-3B、TxPert、C2S-Scale 六个学习型基线 | **部分削弱**，需改写为「mean/linear/MLP 仍是常见参照，但与学习型基线并列」 |
| 若隐含「已有工作没有 floor / ceiling」 | CellGemma 明确有 control-cell 地板与 split-half 天花板，并以其归一化（式 M.13） | **会被推翻**，必须删掉这类 blanket 表述 |

### 8.2 为什么不是「推翻」

论文②的「置换地板」定义是**借用同层另一条件的真实扰动谱/Δ**（`borrow a real profile/delta of another condition in the same layer, seed-fixed`，论文② §2.3）。CellGemma 的 control cell 是**零效应**（Δ̄ = 0），mean shift 是**总体平均位移**，upper bound 是**同条件两半互相预测**——三者都不是「借用另一条件的真实谱」。因此 CellGemma 没有覆盖论文②所指的那个地板，声称在事实上成立。

### 8.3 为什么必须改写

CellGemma 是 2026-12 的高可见度释放，审稿人很可能拿它反问「你说没人做地板，那 control cell / split-half upper bound 算什么？」。论文②现有句子：

> “First, **no prior benchmark includes a random-permutation baseline**: a ‘floor mirror’ that quantifies how far merely borrowing any real perturbation profile goes …” (Introduction, 论文② v1.1, 第 15 行)

这句本身**不需要改**（它说的是 permutation baseline，不是说没有 floor）。需要改的是任何把「地板」泛化为「floor/ceiling 都没人做」的表述；同时建议在 §2.3 或 §3.2 主动加一句限定，把 CellGemma 作为「有地板有天花板、但没有置换地板」的当代对照，先发制人。

### 8.4 两条最关键的原文证据（可直接引用）

**证据 1（基线枚举，p.6）**

> “We evaluate **eight competing methods** spanning four architectural classes alongside the **mean-shift baseline**, all scaled to the full transcriptome: … C2S-Scale 27B … scGPT … Tx1-3B … STATE-SE 600M … TxPert … GEARS … a full-transcriptome multilayer perceptron (MLP) … the alternating least squares (ALS) decomposition **Rhaister** … and the **empirical mean-shift baseline**.”

证明：基线体系是 8 学习型 + mean-shift，加上 §5 的 control/upper bound，共 11 列；**没有 permutation 列**。

**证据 2（地板与天花板定义，p.33–34）**

> “we evaluate simple non-learned baselines alongside an **empirical upper bound**: **Unperturbed Control Baseline.** … assumes zero perturbation effect (Δ̄ = 0) … This establishes the **lower performance bound** corresponding to predicting no biological change.”（p.33）
> “**Split-Half Replicate Upper Bound.** To establish an **empirical performance ceiling** … one half is treated as the pseudo-prediction while the remaining half serves as the ground-truth evaluation reference.”（p.34）

证明：CellGemma 的地板是零效应、天花板是同条件重复一致性；二者都不是「借用另一条件真实谱」的置换地板。这正是论文②可以引用的「最近的强基线工作也只做到 control/ceiling、没做 permutation floor」的实证。

---

## 9. 可直接放进论文② §2/§3 的英文限定句

### 9.1 推荐版（放 §2.3 “Engines and baselines” 末尾，或 §2.2 之后）

> Baseline coverage in comparable large-scale evaluations is narrower than it appears. The concurrent CellGemma report (Wang et al., 2026) evaluates eight competing methods (TxPert, C2S-Scale 27B, a Morgan/ESM-2 MLP, GEARS, Rhaister, STATE-SE 600M, Tx1-3B and scGPT) against a mean-shift reference, an unperturbed-control (zero-effect) reference and a split-half replicate upper bound across 32 held-out settings, and normalizes its headline metric between the latter two; it reports no permutation or label-shuffled floor. Its non-learned references are therefore a zero-effect floor and a ceiling, not the borrow-a-real-profile floor used here.

中文对照：同类大规模评测的基线覆盖比看上去窄。同期 CellGemma 报告在 32 个 held-out 设置上，用 mean-shift、unperturbed-control（零效应）与 split-half 重复上界三个参照，对照 8 个学习型方法，并把 headline 指标在 control 与上界之间归一化；它没有报告 permutation 或标签打乱地板。因此其非学习参照是「零效应地板 + 天花板」，不是本文所用的「借用真实扰动谱」地板。

### 9.2 一句话版（放 §3.2 开头或 Discussion 第一段）

> Among the benchmark-scale evaluations we surveyed, including the concurrent CellGemma release (Wang et al., 2026; eight competing baselines plus mean-shift, unperturbed-control and split-half-replicate references over 32 held-out settings), none reports a permutation or label-shuffled floor, so the gains reported there are not referenced to the borrow-a-real-profile floor used here.

### 9.3 若保留「多为 mean/linear/MLP」的改写版

> Mean-shift, additive-linear and MLP references remain the common non-learned or low-capacity comparators, but in the most recent large-scale release they sit alongside eight competing baselines rather than replacing them (Wang et al., 2026).

### 9.4 引用条目（建议加入参考文献）

> Wang, E., Mahmoudieh, P., Zhou, W., Zhu, D., Alber, S., Galkin, M., Fesser, L., Cameron, G., George, J. M., Humayun, A., Steiner, D., Chen, J., Sahni, A., Kim, S. I., Kelley, K., Mirrokni, V., Ghahramani, Z., Perozzi, B., June, C. H., Arany, Z., Kohli, P., Hassabis, D., Hadsell, R., Barral, J., Baker, D. J., & Azizi, S. (2026). *Predicting Transcriptional Responses to Diverse Perturbations with CellGemma*. Google DeepMind. https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf

（无 DOI；如需稳定标识，可用 alphaXiv id `deepmind-media:gemma/cellgemma-report`。若期刊要求 DOI，建议在 cover letter 说明该报告为 DeepMind 自托管预印本、尚无 DOI。）

### 9.5 放置建议与连带修改

1. **§2.3 末尾**加 9.1；**§3.2 开头**可加 9.2（二选一，不要同时放，避免重复）。
2. **Table 1** 若要加 CellGemma 行：`Permutation-profile baseline = none (verified absent from full text)`；`Seed stability = not reported (fixed T = 0.7; decode count and seeds not stated)`；`Control-reuse correction = not addressed`；`Vocabulary-overlap audit = not applicable (single model release)`；`Real-drug anchor = none`。表注的 verification snapshot 需从 2026-11-07 更新为 2026-12-02，并注明 CellGemma 发布于 snapshot 之后。
3. **Introduction 第 15 行**的 “no prior benchmark includes a random-permutation baseline” 可保留；若想更稳，改为 “no prior benchmark we could locate includes a random-permutation baseline”，并在括号中加 “including the December 2026 CellGemma release”。

---

## 10. 待证项

| 项 | 现状 | 建议查法 | 影响 |
|---|---|---|---|
| Pelka/Chen 2021 是否在那 717 个 CELLxGENE 数据集中 | 论文只给总数；CELLxGENE 确有该 Collection（371,223 细胞） | 向作者索取 717 个 dataset ID 清单；或用 CELLxGENE Census 按 `dataset_id` 与 Pelka collection 交集核对；也可查 CellGemma 训练语料的 released manifest（若有） | 决定「是否见过结直肠基线」是事实还是推测 |
| 32-setting 基准的每条件生成次数与种子 | 论文只写 T = 0.7；无 draw/seed 说明 | 查官方 eval 代码/Colab；或邮件问作者；若代码未释放，则在论文②中按「not reported」处理 | 决定能否批评其「采样方差未量化」 |
| 图内是否藏有 permutation 基线 | 文本层 0 命中，但图为位图 | 对 Figure 1–3 与 A.5 做高分辨率目视/OCR，确认轴标签无 permutation | 把负证据从「高置信」升到「确定」 |
| Upper bound 的抽样不确定性 | 只描述一次 random split-half，未给 CI | 查附录是否有 UB 的重复抽样方差；若无，可作为「ceiling 本身无误差棒」的方法学评述 | 与论文②的 ceiling 讨论直接相关 |
| HF 模型卡 Paper 链接的真实 href | cardData 无 paper 字段；HF 直连被网络阻断 | 在可访问 HF 的网络环境读 `README.md` 原始 markdown 的链接区 | 仅影响取证路径的完整性，不影响论文身份 |

---

## 11. 建议的下一步

1. **优先做 §10 第 1 项**：拿到 717 个数据集的 ID 清单（或至少确认 Pelka collection 是否在内）。这是唯一可能把「CellGemma 见过论文①结直肠基线」从推测变成事实的线索，也直接决定论文①/②在讨论「预训练泄露」时的措辞强度。
2. **其次做 §10 第 2 项**：确认基准解码次数。若确实是一次 T = 0.7 解码，论文②可以把 CellGemma 与「三种子」的自身设计对照，写成一句很有力的方法学评述（「即便最接近的当代工作也只报告了单一随机解码」）。
3. **不必再深挖**：基线清单、指标定义、ceiling/noise floor、无 permutation 地板这四项已达「确定/高置信」，继续检索只会产出同等级证据；除非第 1 项拿到 manifest，否则不建议再投入。

---

## 12. 附：原文摘录索引（页码 → 用途）

| 页码 | 摘录（首句） | 用途 |
|---|---|---|
| p.1 | “many approaches failing to outperform empirical baselines such as cell population-level mean responses” | 论文②「基线主导」的佐证 |
| p.1 | “Against eight competing methods across 32 held-out settings, it recovers 49% … 33% … 31% …” | 基线数量与 headline 数字 |
| p.4 | “None of the seven published deep-learning or foundation models exceeds this mean-shift baseline on average (led by TxPert at 31%)” | 学习型基线整体劣于 mean shift |
| p.5 | “seven regimes, 10 datasets, 32 settings” | 划分定义 |
| p.6 | “We evaluate eight competing methods … alongside the mean-shift baseline …” | **基线完整枚举（证据 1）** |
| p.6 | “from 0.59 on L1000 to 0.98 on Norman” | 各数据集 ceiling 跨度 |
| p.6 | “below the 0.50 chance level” | 唯一的 “chance” 提法（ROC-AUC 期望） |
| p.8 | “scaled from zero (unperturbed control; predicting no change)” | 确认零点是 control，不是 mean shift |
| p.8–9 | “every learned baseline scores negative” | mean-shift 换轴修辞（与 M.13 口径不同，引用需小心） |
| p.26 | “stochastic temperature sampling (T = 0.7)” | 采样设置唯一说明 |
| p.30 | “717 curated public scRNA-seq datasets … CZ CELLxGENE Discover and HCA” | 预训练语料 |
| p.33 | “Unperturbed Control Baseline … lower performance bound” | **地板定义（证据 2a）** |
| p.34 | “Split-Half Replicate Upper Bound … empirical performance ceiling” | **天花板定义（证据 2b）** |
| p.34 | “permutation-invariant attention” | 全文唯一的 “permutation” |
| p.38 | 式 M.13 + “1 denotes the replicate noise floor” | 归一化与 noise floor |
| p.39 | “M = 10 repeats per perturbation at T = 0.7” | 唯一报告重复次数之处（虚拟筛选，非基准） |
| p.48 | “CZ (CELLxGENE + HCA) 143.4 M → 143.4 M” | CPT 规模 |
| p.53 | 表内分列 “Rhaister” 与 “Additive linear model” | 线性基线的定性 |
| p.66 | 表头 `… MS UB CC` + “Reference baselines … MS, mean shift; UB, upper bound; CC, control cell” | 11 列完整表头，无 permutation 列 |

---

### 审计边界

- 本审计只回答「CellGemma 做了什么、没做什么」，不评价其模型性能是否真实；所有数字均为论文自报，未复跑。
- 「无 permutation 地板」是**负证据**（全文检索 + 三处列名交叉核对），不是作者明示；若作者在未公开的代码/附录图中有 permutation 实验，本结论需更新。
- 预训练是否含 Pelka/Chen 2021 为**推测**，不是事实；已在 §7.3 与 §10 明确标注。
