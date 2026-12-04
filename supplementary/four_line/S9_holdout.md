# S9. 四线留一：K = 10 四参数校准的真 held-out 复核

本文件由 `code/scripts/s30_holdout_fold.py` 单次生成（只读 `supplementary/four_line/deltas_4lines.npz`），
表中每个数字均由该脚本计算，无手工抄写。伴生：Table S6（面板与协议）、Table S7（四线主表）、S7C（K-sweep，seeds 300–304）。

## S9.1 结论

**四折的真 held-out 值 = HepG2 0.821±0.017 / Jurkat 0.824±0.027 / K562 0.857±0.028 / RPE1 0.823±0.015，与归档的 0.8206 / 0.8236 / 0.8574 / 0.8225 逐折相差 ≤ 5e-05。**

也就是说：**归档的 0.823 本来就是排除了 10 个拟合条件之后算出来的**，把它改称"目标信息上界"没有依据。
真正的"把拟合条件放回评估"变体只比 held-out 高 0.0005–0.0012
（10/638 = 1.6% 的条件，其 in-sample R² 约 0.854–0.902，
按 1.6% 权重折算约 +0.001，与实测一致）。§3.8 需要改的是那句附注，不是数字。

RPE1 折：真 held-out 0.823，比最佳单源 0.638 **高 0.184**（升，不是降）。

## S9.2 口径（与 S6.3 / S7C 一致，只改一处）

| 维度 | 本复核 |
|---|---|
| 真值 / delta | `T_<line>` = 真实条件均值轮廓，`D_<line>` = 该条件 delta（`T = C + D`，实测 max abs 偏差 ≤ 2.4e-7） |
| DE | 冻结缓存里的 `DE` 字典（逐条件按均值差绝对值排序取 top-20；与 `metrics.de_top_genes` 规则复核 2550/2552 完全一致，K562 有 2 例在第 20 位为 float32 并列（差值 ~1e-7）；本复核一律用缓存 DE） |
| 指标 | `metrics.r2_deg(pred, T[i], DE[i])`，`pred = C + 预测 delta`（与正文同一函数，未改口径） |
| 拟合 | 10 个随机目标条件 × 6,546 基因 → 65,460 个方程，最小二乘解 4 个参数：三源权重 + 目标均值项 `md`（`md` = 10 个拟合条件的 `D_tgt` 均值），与 `srcw_md_K10` 同参数化 |
| 评估 | **只取 idx[10:]，即 628 个非拟合条件**（每次抽样各自 628，逐条件互斥） |
| 重复 | 5 次，seeds 300–304，`rng = default_rng(300+rep)`，`idx = rng.permutation(638)` |
| 基线 | identity_mean3 / 最佳单源 / permutation(seed 7) / mean_delta_src 全部在**同一个 628 子集**上重算 |

一处差异需要说明：基线在"同集"上取值，故第三位小数可能与 Table S7A 的 638 条件全panel 值略有出入
（例：Jurkat identity_mean3 本表 0.857 vs 全panel 0.858）。这是同集对比的必然结果，不是口径变更。

## S9.3 四折表（R²(DE)）

| 方法 | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| 旧 §3.8 数字（归档 `srcweight_results.json`，被标注为“上界”） | 0.821 | 0.824 | 0.857 | 0.823 |
| 把 10 个拟合条件放回评估（all-638，真正的目标信息上界） | 0.821 | 0.825 | 0.858 | 0.823 |
| Δ（all-638 减 held-out，4 位小数） | +0.0008 | +0.0012 | +0.0007 | +0.0005 |
| 目标均值项改用全 638 目标均值（替代泄漏变体） | 0.819 | 0.823 | 0.858 | 0.825 |
| srcw_K10（无均值项，3 参数，同一 628 子集） | 0.780 | 0.793 | 0.845 | 0.610 |
| **真 held-out（4 参数，628 条件，5 抽 seeds 300–304）** | 0.821 ± 0.017 | 0.824 ± 0.027 | 0.857 ± 0.028 | 0.823 ± 0.015 |
| identity_mean3（三源均值，同集） | 0.820 | 0.857 | 0.900 | 0.578 |
| 最佳单源（同集） | 0.760 (RPE1) | 0.818 (RPE1) | 0.879 (Jurkat) | 0.638 (HepG2) |
| permutation（seed 7，同集） | 0.551 | 0.605 | 0.713 | 0.443 |
| mean_delta_src（同集） | 0.627 | 0.644 | 0.746 | 0.364 |

"最佳单源"按归档 `multiline_models.json` 的 `identity_<line>` 全panel 值取最大者；同集均值见上表。
旧归档与真 held-out 的四位小数差：HepG2 +0.00005 / Jurkat -0.00001 / K562 +0.00003 / RPE1 +0.00005，即三位小数完全不变。
真 held-out 的 ± 为 5 次抽样的 sd（ddof=1）；每次抽样的 628 个条件内部 sd 约 0.17–0.30（见 JSON `sd_pooled`），
故 ± 0.015–0.028 的抽样波动属正常。

## S9.4 RPE1 折逐次抽样

| seed | w HepG2 | w Jurkat | w K562 | w mean-delta | R² fit-10（in-sample） | R² held-out 628 |
|---|---|---|---|---|---|---|
| 300 | 0.659 | 0.240 | 0.082 | +0.806 | 0.891 | 0.830 |
| 301 | 0.539 | 0.196 | 0.141 | +0.830 | 0.858 | 0.803 |
| 302 | 0.756 | 0.180 | 0.171 | +0.794 | 0.808 | 0.839 |
| 303 | 0.578 | 0.229 | 0.189 | +0.842 | 0.843 | 0.830 |
| 304 | 0.480 | 0.309 | 0.071 | +0.767 | 0.870 | 0.811 |

5 次抽样的 held-out 均值 0.823，sd 0.015，
极差 0.803–0.839；
逐条件胜率：对最佳单源 76.3%，
对 identity_mean3 70.8%。
四折全部逐次权重见 `holdout_results.json` 的 `folds.<line>.reps`。

## S9.5 审计：为什么"0.823 未排除拟合条件"这一说法不成立

1. **代码**：`code/scripts/s25_gate_loo4.py:67` 为 `fit, test = idx[:K], idx[K:]`，`:74` 只遍历 `test`；
   `code/scripts/s26_ruler_bridge.py:214` 为 `test = idx[10:]`。两处都把 10 个拟合条件排除在评估之外。
2. **归档复现**：`s25` 用该切分对 `srcweight_results.json` 复算，60/60 项通过、`max_delta = 0.0`
   （`code/scripts/gate_report.json`，2026-11-30）。若归档值含拟合条件，这一复现不可能成立。
3. **本脚本独立重算**（不调用 s25）：5 抽 held-out 均值与归档逐折相差
   HepG2 +0.000050, Jurkat -0.000012, K562 +0.000028, RPE1 +0.000045，全部 ≤ 5e-05。
4. **量化泄漏**：把 10 个拟合条件放回评估集后，四折分别为
   HepG2 +0.0008, Jurkat +0.0012, K562 +0.0007, RPE1 +0.0005，
   即真正的"目标信息上界"仅比 held-out 高约 0.001，低于三位小数的报告精度。
5. **另一种可能的泄漏也不成立**：若目标均值项改用全 638 条件的 `D_tgt` 均值（系数仍只用 10 条件拟合），四折为
   HepG2 0.819, Jurkat 0.823, K562 0.858, RPE1 0.825，与 held-out 相差
   -0.002–+0.003（无系统性抬高），
   且与归档逐折不吻合（如 HepG2 0.819 vs 0.8206）→ 归档既不是这一口径，也不存在能把 0.823 抬高到 0.83 量级的泄漏通道。

**结论**：§3.8 的 0.823 是 held-out 估计；"upper bound rather than a held-out estimate" 该句与代码和归档不符，应删改
（建议句见 S9.7）。若审稿人追问"10 个条件是否参与评估"，答案是可复现的"没有"，并可用本表作为证据。

（推测，非结论：该附注很可能源于 Table S6.3 只写了"在 10 个目标条件上最小二乘拟合四参数"，未写明"评估只用其余 628 个"，
被读成了未排除。建议同时在 S6.3 的 `srcw_md_K10` 行补一句"the ten fitting conditions are excluded from evaluation"，从源头消除歧义。）

## S9.6 可直接进稿件的英文结论（73 words，≤ 80）

> Restricting evaluation to the 628 conditions not used for fitting leaves the four-parameter calibration unchanged: RPE1 0.823 ± 0.015, HepG2 0.821 ± 0.017, Jurkat 0.824 ± 0.027, K562 0.857 ± 0.028, all within 0.0001 of the archived values, which already excluded the ten fitting conditions; re-including them raises any fold by at most 0.0012. The RPE1 estimate therefore remains 0.184 above its best single source (0.638) and 0.245 above the three-source mean (0.577).

## S9.7 §3.8 建议替换句

原文：
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting, and because the ten fitting conditions are drawn from the same target panel and are not excluded from evaluation (Table S6.3), 0.823 is an upper bound on target-informed calibration rather than a held-out estimate.

建议：
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting. The ten fitting conditions are excluded from evaluation in every draw (Table S9), so 0.823 ± 0.015 (five draws) is a held-out estimate of target-informed calibration; re-including them changes it by at most 0.001.

同段若写四位小数：归档 0.8225 / 本次 5 抽均值 0.8225，三位小数同为 0.823；不要把 0.823 改成 0.822。

## S9.8 复现

```bash
python code/scripts/s30_holdout_fold.py     # 只读冻结缓存，约 30 秒
```

自检（本脚本内置，32/32 通过）：`T = C + D`；`DE` 与 `|均值差|` top-20 一致；
全panel 的 identity_mean3 / random / mean_delta_src / identity_<line> 与 `multiline_models.json` 相差 ≤ 5e-05；
5 抽 held-out 与 `srcweight_results.json` 相差 ≤ 5e-05。

## S9.9 Fitted conditions are identifiable

`deltas_4lines.npz` 的 D/T/C 只有行号、没有条件名，所以"哪 10 个扰动进了拟合集"此前只能报 `fit_idx`。本节把 638 个共享条件的行序重建出来，并把五个 draw 映射成条件名；`code/scripts/s32_fit_conditions.py` 单次生成 `fit_conditions.json`（638 个条件名 + 每折 × 每抽的 10 个名字 + RPE1 逐抽四参数 + 本章全部自检记录）。

**顺序规则。** 行序 = `sorted(set.intersection(*vocab))`，其中 `vocab[line]` 是该系 `obs['condition']` 去掉字面量 `"ctrl"` 后的取值集合（`code/scripts/s26_ruler_bridge.py:64`；构建缓存的面板脚本 `multiline_models.py` 未随包分发，故规则由 `s26` 的独立重算确定）。按此规则从四个 h5ad 的 obs 重建得到 **638** 个条件，与 npz 行数一致；638 个全部是单扰动标签（形如 `GENE+ctrl`），无组合扰动。`fit_conditions.json` 的 `conditions` 数组即 638 个名字，下标就是 npz 行号。

**行身份（不止规则一致，而是逐行验过）。** 每个系抽 5 个"细胞数 ≤ 500"的条件（此时面板均值用尽该条件全部细胞，是确定量），直接从原始 `X` 重算均值并与 `T_<line>[row]` 比较：20/20 行最大绝对偏差 ≤ 2.7e-6；同一均值与错位行 `T_<line>[row+1]` 的偏差为 0.376–3.61，20/20 被拒。行序若不是此序，这项抽检不可能通过。旁证：`s26` 在细胞级重算全 6,546 面板时按同一顺序算条件均值，60/60 指标复现归档值、`max_delta = 0.0`（`bridge_results.json`，PASS）。

**抽样复现。** `rng = default_rng(300+rep)`、`idx = rng.permutation(638)`、`fit = idx[:10]`，四个折的 `fit_idx` 与 `holdout_results.json` 20/20 完全一致；四参数 20/20 一致（三源权重与均值项偏差均 < 1e-6）；628 条件 held-out R²(DE) 20/20 一致（最大偏差 4.5e-9，float32 累积顺序）。因为每次抽样的 rng 用同一 seed、n 同为 638，同一次 draw 的 10 个条件在四折中相同（下表因此只按 seed 列一次）。

**表 S9.9a. 五次抽样的 10 个拟合条件**（完整条件名，按 `fit_idx` 顺序）

| seed | npz 行号 `fit_idx` | 条件名 |
|---|---|---|
| 300 | 491, 524, 381, 430, 121, 447, 552, 266, 331, 340 | SBNO1+ctrl, SRP72+ctrl, PDCD11+ctrl, PSAT1+ctrl, DNAJC19+ctrl, RBM10+ctrl, THOC3+ctrl, MED19+ctrl, NDUFAB1+ctrl, NELFE+ctrl |
| 301 | 384, 488, 440, 133, 540, 232, 511, 560, 15, 50 | PDCD6IP+ctrl, RTCB+ctrl, RABGGTA+ctrl, E2F6+ctrl, TAMM41+ctrl, IPO9+ctrl, SNRNP27+ctrl, TIMM9+ctrl, ANKS6+ctrl, CEBPZ+ctrl |
| 302 | 109, 46, 57, 493, 254, 568, 185, 632, 507, 63 | DDX55+ctrl, CD3EAP+ctrl, CHCHD4+ctrl, SDAD1+ctrl, MARS+ctrl, TOMM22+ctrl, GLRX5+ctrl, ZBTB17+ctrl, SMC5+ctrl, CIAPIN1+ctrl |
| 303 | 146, 148, 102, 402, 208, 394, 83, 603, 636, 45 | EIF6+ctrl, ELL+ctrl, DDOST+ctrl, PNN+ctrl, H2AFZ+ctrl, PGS1+ctrl, CPSF1+ctrl, URI1+ctrl, ZNHIT2+ctrl, CD2BP2+ctrl |
| 304 | 459, 157, 268, 39, 479, 477, 181, 7, 355, 251 | RNF14+ctrl, ERAL1+ctrl, METTL1+ctrl, CCAR1+ctrl, RPS26+ctrl, RPS2+ctrl, GINS1+ctrl, ACTR8+ctrl, NOM1+ctrl, LSM6+ctrl |

**表 S9.9b. RPE1 折逐抽四参数**（与 S9.4 同值，此处补行号来源）

| seed | w HepG2 | w Jurkat | w K562 | w mean-delta | R²(DE) held-out 628 |
|---|---|---|---|---|---|
| 300 | 0.659 | 0.240 | 0.082 | +0.806 | 0.830 |
| 301 | 0.539 | 0.196 | 0.141 | +0.830 | 0.803 |
| 302 | 0.756 | 0.180 | 0.171 | +0.794 | 0.839 |
| 303 | 0.578 | 0.229 | 0.189 | +0.842 | 0.830 |
| 304 | 0.480 | 0.309 | 0.071 | +0.767 | 0.811 |

**一个实现注记。** 实际应用的四个系数是"三参数最小二乘的三源权重 + 四项最小二乘的第 4 个系数"（`s25_gate_loo4.py:67–75`；`s26_ruler_bridge.py:214,217`；`s30_holdout_fold.py:149,156,160` 的 `pred_delta(w3, …, wmd=w4[3])`），S9.4 与上表列的就是这四个数，按它们复算即可得同一 R²。若改把四项联合最小二乘解的前三个系数当源权重，R²(DE) 会下降（RPE1 逐抽 0.776 / 0.740 / 0.795 / 0.770 / 0.769 对 0.830 / 0.803 / 0.839 / 0.830 / 0.811）。两套解都存进 `fit_conditions.json`（`weights_3param_srcw_K10`、`weights_4param_srcw_md_K10`、`r2_heldout_628_if_joint4_solution`），复现请用三源权重 + `w_mean_delta`。S6.3 的 "fitted by least squares" 若要更严格，可写成 "source weights and mean-delta coefficient from two least-squares solves"。

**可直接进稿件的英文（47 words，≤ 60）：**

> The ten conditions used to fit the four-parameter calibration are listed by name for every fold and draw (Section S9.9; fit_conditions.json), so each fitted set can be traced from the frozen delta matrices back to the source panels and re-fitted without access to the original row indices.

**复现。**

```bash
python code/scripts/s32_fit_conditions.py    # 读四个 h5ad 的 obs + 20 个条件的 X 行，约 1–2 分钟
```

自检（脚本内置，全部硬断言）：重建条件数 = 638；20/20 行身份对齐、20/20 错位对照被拒；`fit_idx`、四参数、held-out R² 与 `holdout_results.json` 各 20/20。
