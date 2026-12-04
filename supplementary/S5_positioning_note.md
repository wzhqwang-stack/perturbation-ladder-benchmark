# 定位段与竞品对比（正文素材 v1，2026-11-02）

> 依《审查报告》行动清单 #1 重写。用途：正文 Introduction/Related Work 的定位段 + 投稿对比矩阵 + 标题候选。

## 0. 论文② 与 CKI 的关系边界（先答边界问题）

**基准主体与 CKI 无关，CKI 通过两条腿接入：**
1. **T4 锚点层（正文结果之一）**：GSE124715/125933（CKI 处理的 HepG2/MDA-MB-231/H1975，bulk RNA-seq）作为「跨体系迁移演示」——证明现成引擎直接迁移不可行（no-go），而零训练签名检索能复现已发表的 CKI 机制方向（TTK/MPS1、SMC2；5FU 负对照同样显著，特异性来自检索出的基因家族分化）。这是全文唯一涉及 CKI 数据的部分。
2. **选型依据（讨论部分）**：基准结论（模型只在训练分布内插有效、跨层退化、基线纪律）直接决定论文③ CKI 虚拟细胞引擎的设计路线——机制锚定检索/方向预测，而非现成轮廓迁移。

写作含义：正文标题、摘要、方法主体不应出现 CKI；T4 与讨论段出现；这样既保基准的中立性（不被审稿人视为「为自家药定制」），又保论文③链路的可追溯性。

## 1. 中文定位段（Introduction 收尾段草稿）

> 近年来多项基准工作系统评估了扰动响应预测模型：Li 等以 13 方法×25 数据集比较了未见单基因扰动、组合扰动与跨细胞类型迁移三类任务；Cell-Eval 与 Virtual Cell Challenge 建立了社区评测；scPerturBench 覆盖 27 种方法。这些工作共同确立了「模型优势依赖效应量与评测视角」的图景。然而三点仍属空白：其一，现有基准缺少随机置换这一「下界镜」基线——它量化了「借用任意一个真实扰动轮廓」即可达到的表观水平，从而把「模型是否学到了条件特异规律」与「指标天花板」区分开；其二，跨研究迁移场景中扰动基因面板的重叠度此前只有间接刻画（VCBench 报告被测基因的 Jaccard 重叠与扰动基因集 ESM2 嵌入的平均余弦相似度），精确交集从未被测——我们实测 norman 与 adamson 的扰动基因宇宙完全不相交（105 vs 86 个扰动基因，无重叠），迫使协议从「公共条件互训」改写为「零公共条件全未见基因转移」；其三，没有任何基准触及跨体系、跨模态的极端外推——即从 CRISPR 单细胞引擎到真实药物（乃至中药复方）bulk 转录组的迁移。本文以受控递进的四层设计（同研究组合留出→跨细胞系→跨研究→跨体系）逐层加压，在每一层配置置换/均值/线性三基线并以三种子量化稳定性，最后以复方苦参注射液（CKI）为锚点完成跨体系演示：直接迁移全线失败，而零训练签名检索独立复现了已发表的 CKI「细胞周期停滞」机制方向。这一结果既划定了现成引擎的能力边界，也为构建机制锚定的新一代虚拟细胞引擎提供了设计依据。

## 2. English positioning paragraph (manuscript-ready)

> Recent benchmarks have systematically compared perturbation-response models across unseen-perturbation, combinatorial, and cell-type-transfer tasks, establishing that model advantage depends strongly on effect size and evaluation perspective. Three gaps remain. First, no prior benchmark includes a random-permutation baseline — the "floor mirror" that quantifies how far borrowing any real perturbation profile goes, separating genuine condition-specific learning from metric ceiling effects. Second, the overlap of perturbation vocabularies across studies has been characterised only indirectly (VCBench reports Jaccard overlap of measured genes and mean ESM2 cosine similarity between perturbed-gene sets); the exact intersection has not been measured. We measure it: the perturbation universes of the Norman and Adamson screens are completely disjoint (105 vs 86 perturbed genes, no overlap), forcing a protocol redesign from "shared-condition transfer" to fully-unseen-gene cross-study transfer. Third, no benchmark probes the extreme of cross-system, cross-modality transfer — from CRISPR-based single-cell engines to bulk pharmacology of a multi-component TCM formulation. We therefore stress-test three representative engines (GEARS, scGen, CPA) across a controlled four-level ladder, arm every level with permutation/mean/linear baselines under three seeds, and anchor the ladder to Compound Kushen Injection (CKI): direct transfer fails at every level, whereas zero-training signature retrieval independently recovers the published cell-cycle-arrest mechanism of CKI. These results delineate the capability boundary of current engines and motivate mechanism-anchored retrieval as the design principle for next-generation virtual-cell engines.

## 3. 竞品对比矩阵（投稿 Table：与既有基准的关系）

| 维度 | Li et al. 2026 Sci Adv 12(37) aed3414 | Cell-Eval（STATE 文内框架，Cell 2026） | scPerturBench，Nat Methods 2026;23(2):451–464 | in-the-wild，arXiv:2604.27646（Mao et al.） | **本文** |
|---|---|---|---|---|---|
| 任务轴 | 未见单基因 / 组合 / 跨细胞类型（3 任务×24 指标×25 数据集×13 方法） | 社区评测框架（随 STATE 发布，生物学相关指标集） | 细胞情境泛化（i.i.d/o.o.d）+ 扰动泛化（基因/化学），27 方法×29 数据集×6 指标 | 未见细胞情境 / 未见扰动 / 跨数据集泛化 | T3 组合留出 / T1 跨细胞系 / **T2 跨研究零重叠** / 剂量维 / **T4 跨体系跨模态** |
| 置换（random profile）基线 | 无（context-mean / perturbation-mean / linear / MLP） | 未见报告（框架含多种基线，未见置换型） | 无（四类常规基线，见其方法表） | 未见报告 | **每层配置（下界镜）** |
| 多种子稳定性量化 | 单 run 为主 | 未见报告 | 未见报告 | 未见报告 | **3 seeds mean±std 全层 + 基线/模型方差对比** |
| 跨研究词表重叠度报告 | 无 | 无 | 无（跨数据集需面板交集，未量化报告） | 间接（Jaccard 基因重叠 + ESM2 嵌入相似度；无精确交集） | **105 vs 86、精确交集实测与协议改写** |
| 模态 | sc | sc | sc | sc | **sc + bulk（T4）** |
| 真实药物/TCM 锚点 | 无（化学扰动有，免疫细胞药物响应） | 无 | 化学扰动有（sciplex3 等） | 无 | **CKI 检索复现已发表机制（P_perm<0.001）** |
| 控制复用偏置处理 | 未涉及 | 未涉及 | 未涉及 | 未涉及 | **控制拆分稳健性检验（Nicol et al. 2026 指引）** |
| 方法覆盖 | 13（含基础模型） | 社区参评 | 27 | 多模型 | 3 引擎+3 基线（深度而非广度） |

**四条互证文献（本轮核验后新增，正文必须引用）**：
1. **Nicol PB, Shivakumar S, Irizarry RA.** Spurious correlation inflates performance in single-cell perturbation prediction. bioRxiv 2026.05.07.723486（doi:10.64898/2026.05.07.723486）——指出「复用同一控制群体定义预测与真实 delta」会系统性虚高相关性指标；本文附录已按控制拆分（ctrl_A/ctrl_B）做稳健性检验并引用该文。
2. **Ahlmann-Eltze C, Huber W, Anders S.** Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. Nat Methods 2025;22:1657–61（doi:10.1038/s41592-025-02772-6）——本文 linear 基线结论的独立背书。
3. **Verma R, Adduri A, …, Roohani Y.** PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets. bioRxiv 2026（doi:10.64898/2026.10.02.756297）——同期工作，三轴泛化的方法学研究，正文 Related Work 需提及。
4. **in-the-wild（Mao et al.）结论与本文高度一致**：常用设置高估性能、朴素数据聚合反而降性能、"linear 类方法捕捉全局趋势但无法恢复细粒度扰动特异效应"——与本文 T2/T3 结论互为独立佐证。

诚实声明：Cell-Eval 的 DOI 因 cell.com 反爬未取到（PII S0092-8674(26)00921-9），投稿前补；scPerturBench 的「无置换基线」依据其方法表与仓库 README 判断（未逐行核对全文），定位为「未见报告」而非「确定没有」。本文方法广度（3 引擎）刻意让位于深度（基线纪律+种子稳定性+跨体系锚点+控制偏置对照），定位为「诊断性 stress-test」而非「覆盖性 census」——与 Li 2026 互补。

## 4. 标题候选（重定位后）

1. **Baseline-disciplined stress-testing of perturbation-response engines: from combinatorial CRISPR screens to a TCM formulation**
2. **How far do perturbation-response engines generalize? A permutation-baselined ladder from CRISPR combinations to cross-system drug anchors**
3. **随机置换基线下扰动响应引擎的泛化边界：从 CRISPR 组合到跨体系药物锚点**（中文刊备用）

## 5. 与行动清单的衔接
- 本文件即行动清单 #1 的交付物；#2 delta-R² 附录、#3 T2 分层报告在正文方法/结果节落实；#4 RUNBOOK 已交付（仓库根 RUNBOOK.md）；#5 登记表已校正。
## 6. 2026-11-07 四竞品全文/代码级细读回填（四子代理核查）

- 细读文件：论文②-竞品细读\{Li_2026_SciAdv, CellEval_STATE_2026, scPerturBench_2026, in-the-wild_Mao_arXiv}.md；修订依据汇总：论文②-投稿支持\竞品回填_Table1修订_2026-11-07.md
- scPerturBench：置换基线升级为「代码+结果级确定没有」（4 自建基线 controlMean/trainMean/baseMLP/baseReg；三张结果表无置换行）；**重要修正：其扰动泛化场景用 3 seeds（seed1/2/3，切分+训练全链路重复），细胞情境场景单 run**——我方种子卖点改述为「全部四层 3 seeds + mean±std + 基线/模型方差对比」；control-reuse 代码级坐实未处理（calculateDelta 同一 control 均值定义两 delta，Nicol 模式逐行对应）；无跨研究场景（全数据集内泛化）→ T2 唯一性更强；linearModel/baseReg/trainMean 在其结果表多组 Rank 1
- Li：结论句收窄为过去式+Task 3 限定；引用规范 12(37):eaed3414；13 方法不含基线另计
- Cell-Eval：repo 新增 --ceiling（disjoint 半分+Spearman-Brown）=数据上界镜，与我方下界镜互补——Table 2 须写明
- in-the-wild：三条结论证实；DecoderOnly 自称 mode-collapse 下界（我方勿写「无任何下界」）；其 Fig4c 报告特征基因重叠→我方「词表重叠」表述收口为「扰动词表」
- 正文 Table 2 与定位段已按上修订（EN v1.0，2026-11-07）