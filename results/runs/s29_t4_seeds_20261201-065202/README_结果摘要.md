# s29 T4 三种子结果摘要（seed 149 / 150 / 151）

运行目录：`results_runs/s29_t4_seeds_20261201-065202`（脚本 `code/scripts/s29_t4_seeds.py`，原 `run_t4_cki.py` 未改动）
生成时间：2026-12-01 06:55；耗时 193.1 s；B=1000；样本标准差 ddof=1（n=3）。

## 0. 结论先行

| 问题 | 结论 |
|---|---|
| 两种协议的 R²(DE)（三 seed 均值±sd） | GSE124715：mean_passthrough **−0.4090 ± 0.0000**，linear_transfer **−0.3236 ± 0.0007**；GSE125933：mean_passthrough **−0.2430 ± 0.0000**，linear_transfer **−0.2057 ± 0.0055** |
| GSE124715 四臂 CKI 是否仍以 TTK 为有符号 rank-1 | **是，3/3 seed 稳定**（12/12 臂×seed 组合均为 TTK，cos 0.310–0.370） |
| H1975 CKI_1mg / CKI_2mg 的 rank-1 是否随 seed 改变 | **不改变**：CKI_1mg 三 seed 均为 **GBF1**（0.4519/0.4538/0.4568），CKI_2mg 三 seed 均为 **SMC2**（0.3968/0.4026/0.4059） |

一句话：种子扩容没有推翻稿件 §3.7 的两条定性陈述；定量上只有 linear_transfer 随种子有微小波动（R² sd ≤ 0.0055），mean_passthrough 与种子完全无关。

## 1. 复现闸门（seed=149 必须先与既有 run 逐值一致）

先在 seed=149 上跑完两个 GSE，与既有 run 对照，全部通过后才继续 150/151。容差 1e-9，实测最大差异 8.33e-17（纯浮点求和顺序残差）。

| 对照项 | 旧 run | 结果 |
|---|---|---|
| per_condition 四指标（`t4_signature_retrieval.csv` 同源表） | `baselines_t4_gse124715_T4_s149_cpu20261102-233912-2dcc`（16 行）、`baselines_t4_gse125933_T4_s149_cpu20261102-234019-5f37`（12 行） | 未配对 0 行；max\|Δ\| pearson 5.6e-17 / mse 1.1e-16 / r2 2.2e-16 / jaccard 4.2e-17 |
| 方法级均值（旧 `metrics.json` 的 summary） | 同上 | max\|Δ\| = 0 |
| 置换零假设 obs_max_cos / null_max_p95 / p_emp | 124715 有 `t4_retrieval_null.csv`（8 query）；125933 该 run 无 null CSV，取 `metrics.json` 的 `meta.retrieval_null_CKI`（6 query） | 124715：5.6e-17 / 8.3e-17 / p_emp 不一致 0 条；125933：0 / 0 / 0 条；p_emp 全为 1/1001 |
| 旧 \|cos\| top-10 检索表逐余弦 | 124715 80 行、125933 60 行 | 全部可解析；max\|Δ\| 8.3e-17；\|cos\| rank-1 不一致 0 条 |
| 与 s28 有符号重算（seed149）对照 | `s28_t4_signed_20261130-215229/t4_signed_retrieval.csv` | 70 行 top-5 顺序不一致 0 条；余弦 max\|Δ\| 8.3e-17 |

## 2. 指标：两种协议 × 两个 GSE（`t4_seeds_metrics.csv`）

每个 seed 的值 = 该 GSE 内各条件指标的均值（与 `run_t4_cki` 的 summary 口径一致）；GSE124715 n=8 条件，GSE125933 n=6 条件。

| GSE | 方法 | 指标 | seed149 | seed150 | seed151 | mean ± sd |
|---|---|---|---|---|---|---|
| GSE124715 | mean_passthrough | pearson_deg | 0.4571 | 0.4571 | 0.4571 | 0.4571 ± 0.0000 |
| GSE124715 | mean_passthrough | mse_deg | 0.7932 | 0.7932 | 0.7932 | 0.7932 ± 0.0000 |
| GSE124715 | mean_passthrough | r2_deg | −0.4090 | −0.4090 | −0.4090 | **−0.4090 ± 0.0000** |
| GSE124715 | mean_passthrough | jaccard_top20 | 0.0000 | 0.0000 | 0.0000 | 0.0000 ± 0.0000 |
| GSE124715 | linear_transfer | pearson_deg | 0.4721 | 0.4742 | 0.4726 | 0.4730 ± 0.0011 |
| GSE124715 | linear_transfer | mse_deg | 0.7371 | 0.7368 | 0.7364 | 0.7368 ± 0.0004 |
| GSE124715 | linear_transfer | r2_deg | −0.3230 | −0.3243 | −0.3234 | **−0.3236 ± 0.0007** |
| GSE124715 | linear_transfer | jaccard_top20 | 0.0162 | 0.0164 | 0.0096 | 0.0141 ± 0.0038 |
| GSE125933 | mean_passthrough | pearson_deg | 0.5311 | 0.5311 | 0.5311 | 0.5311 ± 0.0000 |
| GSE125933 | mean_passthrough | mse_deg | 0.6417 | 0.6417 | 0.6417 | 0.6417 ± 0.0000 |
| GSE125933 | mean_passthrough | r2_deg | −0.2430 | −0.2430 | −0.2430 | **−0.2430 ± 0.0000** |
| GSE125933 | mean_passthrough | jaccard_top20 | 0.0000 | 0.0000 | 0.0000 | 0.0000 ± 0.0000 |
| GSE125933 | linear_transfer | pearson_deg | 0.5376 | 0.5363 | 0.5391 | 0.5377 ± 0.0014 |
| GSE125933 | linear_transfer | mse_deg | 0.6131 | 0.6176 | 0.6150 | 0.6152 ± 0.0023 |
| GSE125933 | linear_transfer | r2_deg | −0.2001 | −0.2111 | −0.2060 | **−0.2057 ± 0.0055** |
| GSE125933 | linear_transfer | jaccard_top20 | 0.0043 | 0.0043 | 0.0043 | 0.0043 ± 0.0000 |

条件级均值±sd 见 `s29_summary.json → per_condition_three_seed`（28 行：124715 16 行 + 125933 12 行）。

两条协议的关系（三 seed 一致）：linear_transfer 在两个 GSE 上的 R²(DE) 都略高于 mean_passthrough（124715：−0.3236 vs −0.4090，差 +0.0854；125933：−0.2057 vs −0.2430，差 +0.0373），量级与单 seed 时的结论一致，未被种子波动改变。

## 3. 检索：有符号 rank-1 稳健性（`t4_seeds_retrieval.csv`，每 seed 每 query 有符号 top-5）

排序规则：按有符号 cosine 降序（与 s28 一致）；`k562_condition` 保留原脚本的条件名（含 `+ctrl` 后缀）。

### 3.1 GSE124715 四臂 CKI 单药 → TTK（3/3 seed 通过）

| 臂 | seed149 | seed150 | seed151 | rank-1 | 领先 #2 的余弦幅度 |
|---|---|---|---|---|---|
| HEPG2 CKI@24h | 0.3648 | 0.3676 | 0.3696 | TTK ×3 | 0.0017 / 0.0022 / 0.0042（#2 = CNOT1） |
| HEPG2 CKI@48h | 0.3126 | 0.3128 | 0.3163 | TTK ×3 | 0.0053 / 0.0049 / 0.0056（#2 = RNF20） |
| MDA CKI@24h | 0.3636 | 0.3655 | 0.3680 | TTK ×3 | 0.0079 / 0.0079 / 0.0101（#2 = CNOT1） |
| MDA CKI@48h | 0.3106 | 0.3102 | 0.3138 | TTK ×3 | 0.0100 / 0.0053 / 0.0107（#2 = RNF20 或 SUPT6H） |

12/12 个「臂 × seed」组合的有符号 rank-1 均为 TTK，且同时是有符号与 \|cos\| 两种排序下的 rank-1（`rank_by_abs_cos` 全为 1），不存在「靠强负相关条件占位」的问题。

### 3.2 H1975 单药 → GBF1 / SMC2（3/3 seed 通过）

| query | seed149 | seed150 | seed151 | rank-1 | #2（余弦） |
|---|---|---|---|---|---|
| CKI_1mg | GBF1 0.4519 | GBF1 0.4538 | GBF1 0.4568 | 稳定 | PHB 0.4328 / 0.4377 / 0.4360 |
| CKI_2mg | SMC2 0.3968 | SMC2 0.4026 | SMC2 0.4059 | 稳定 | SRBD1 0.3870 / 0.3921 / 0.3972 |

CKI_1mg 的领先幅度 0.0162–0.0207，CKI_2mg 为 0.0086–0.0105，均明显大于 124715 HEPG2 CKI@24h 的 0.0017。

### 3.3 其余臂（对照，未变）

5FU 阳性对照：24h → RRP12（HEPG2/MDA 均同），48h → WDR12，三 seed 完全一致。联合臂：CKI_1mg+G50 → UTP6，CKI_2mg+G75 → PPRC1，三 seed 一致。联合臂的 rank-1 在 \|cos\| 序下名次靠后（s28 记录为 14/7/100/116），属于「有符号最大值不是强正相关」的情形，与本次种子问题无关。

## 4. 判读与注意事项

1. **mean_passthrough 的 sd=0 不是「稳健」，而是「与种子无关」**：该协议的预测就是 ctrl 自身，DE 基因与真实均值都只来自表达矩阵，`k562_deltas()` 的细胞抽样完全不进入计算。因此它的三 seed ±sd 实质是点估计；pearson 那 6.8e-17 是求和顺序的浮点残差，不是抽样变异。写成「三 seed 均值±sd」时建议注明这一点。
2. **linear_transfer 的种子依赖只来自 `global_delta`**（1092 个条件平均 delta 的均值向量），幅度很小：R² sd 为 0.0007（124715）与 0.0055（125933），约为均值的 0.2% 与 2.7%。
3. **jaccard_top20 在 124715 的 linear_transfer 上相对波动最大**（0.0096–0.0164，sd 0.0038，CV≈27%）。原因是 top-20 集合的边界对 `global_delta` 的末位重排敏感，绝对值本身接近 0（8 个条件里只有 2–3 个有非零重叠），不宜作定量结论；用 R²(DE) 作主指标更稳。
4. **TTK 的余量**：HEPG2 CKI@24h 三 seed 均以 TTK 为 rank-1，但领先 CNOT1 仅 0.0017–0.0042，属于薄余量。本报告只能证明「在 149/150/151 这三个种子的细胞抽样下稳定」；若换成不同抽样规模（如每条件 100 或 500 细胞）或不同基因面板，是否翻转未测（推测可能翻转，需另跑）。
5. 三个 seed 的库规模与基因空间完全一致（124715：1092 条件 × 4699 基因；125933：1092 × 4819），差异仅来自每条件 ≤200 细胞、ctrl ≤2000 细胞的抽样。
6. 置换零假设的 rng 严格为 `default_rng(SEED*7919 + 该 GSE 内 query 序号)`，序号在每个 GSE 从 0 起（与原脚本 `len(null_rows)` 行为一致），因此 null 只由 (SEED, 序号) 决定，不受 query 内容或执行顺序影响。

## 5. 文件清单与复跑

| 文件 | 内容 |
|---|---|
| `t4_seeds_metrics.csv` | 16 行 = GSE × 指标 × 方法；列 seed149/seed150/seed151/mean/sd |
| `t4_seeds_retrieval.csv` | 210 行 = 14 query × 5 rank × 3 seed；列 line,query,seed,rank,k562_condition,cosine |
| `s29_summary.json` | 逐 seed 聚合、复现闸门明细（含每项 max\|Δ\|）、rank-1 稳健性、每 seed 每 query 的 top-5、条件级三 seed 均值±sd |
| `log.txt` | 完整运行日志（数据读取、库规模、闸门逐项、汇总表） |
| `README_结果摘要.md` | 本文件 |
| `_scratch/` | 核查用临时脚本（`_inspect_tmp.py`、`_check_tmp.py`）与首轮 stdout，非结果，可忽略 |

复跑（PowerShell，中文路径需引号）：

```
cd "D:\资料\课题\虚拟细胞\cki\论文②\论文②投稿包"
& "D:\资料\课题\虚拟细胞\cki\论文②\venv\Scripts\python.exe" -u code\scripts\s29_t4_seeds.py
```

脚本每次新建 `results_runs/s29_t4_seeds_<时间戳>/`，不覆盖既有 run；seed=149 闸门不过则打印 `S29_ABORT_SEED149_MISMATCH` 并以退出码 1 结束，不进入 150/151。

注：同批另有 `results_runs/s29_t4_seeds_20261201-064914/`（仅 log.txt）——首轮运行在通过闸门后因 `compare_s28()` 传参 bug 崩溃，无任何测量结果，本文件所有数字均来自 `s29_t4_seeds_20261201-065202`。
