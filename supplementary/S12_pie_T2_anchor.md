# PIE T2 正向（norman → adamson，零重叠扰动词表）：知识源条件化能否打破「无一引擎可迁移」

- 引擎：arc-pie 1.0.1（`pie train` / `pie infer`，未用替代实现）；训练只用 norman，测试是 adamson 全部 86 个扰动条件
- 训练：2,000 步、batch 16、bf16、seed 149、单卡 RTX 5060 Ti 16 GB（63.2 分钟，07:20-08:24；nvidia-smi 峰值 15,456 MiB / 16,311）；best ckpt @ step 1000（seed 149）
- 知识源：esm2 / string_space / depmap_gene_effect / perturbation_text / context_text + gene_text；T2 专用源键集 = norman 230 ∪ adamson 86（嵌入逐字复制官方源，见 §2）
- 评测：论文同一实现（逐条件真值均值 vs 预测均值，DE = top-20 |均值差|，ctrl 子样本 n=2,000，condition ≤500 细胞，rng 149，中心化 R²，Jaccard@20）；基因空间 = norman∩adamson 的 1,731 基因

## 0. 一句话结论

**未打破。** PIE 的部署口径（adamson ctrl + 预测 delta）在 86 个条件上 R²(DE) = **+0.3746**，比 GEARS 的 -1.0816 高 +1.46，**但低于零信息的 control 直通（+0.3985）与全部论文基线**（linear 0.399 / mean 0.413 / random 0.631）。把两个引擎放到同一个 control 锚上单看扰动效应，PIE +0.3746 vs GEARS +0.3720——打平。知识源覆盖了 82/86 个未见扰基因，却没有换来可迁移的扰动效应；「零重叠词表下无一引擎能迁移」在实质层面（引擎不如借一个真实 delta/control）依然成立。

三个必须分开的读数：

| 读法 | PIE | GEARS | 说明 |
|---|---|---|---|
| A. as-deployed（各自输出约定） | **+0.3746** | -1.0816 | PIE = adamson ctrl + delta；GEARS = 绝对表达（隐含锚 norman） |
| B. same-anchor（都挂 adamson ctrl，只比 delta） | +0.3746 | +0.3720 | 去掉 control 水平差 |
| C. forced-norman-anchor（PIE 也锚 norman） | -1.1127 | -1.0816 | PIE 失去目标 ctrl 后的样子 |
| 参照：control 直通（mean_passthrough） | +0.3985 | +0.3918 | 零信息基线，同子样本 |

读法 A 的 +1.46 几乎全部来自「PIE 拿到目标数据集的 control 均值」这一条（读法 B 两者打平）；读法 C 说明一旦把 PIE 也锚在训练侧水平，它掉到 -1.1127，与 GEARS 同病。

## 1. 评测自证（先证尺子，再报分数）

### 1.1 同一实现复算 T2 基线（bit 级对账）

| 方法 | 本次复算 R²(DE) | 存档 metrics.json | abs diff | n |
|---|---|---|---|---|
| linear_transfer | 0.4020430463 | 0.4020430463 | 0.0e+00 | 86 |
| mean_passthrough | 0.4066288224 | 0.4066288224 | 0.0e+00 | 86 |
| random | 0.6316996456 | 0.6316996456 | 0.0e+00 | 86 |

三方法 abs diff 全为 0.0（86 条件、1,731 基因、同一 rng 序列）：gene 空间、ctrl 子样本、细胞上限、DE 规则、中心化 R²、Jaccard 与投稿包实现逐位一致。**尺子没问题。**

### 1.2 GEARS T2 正向复算

投稿包 `results_runs` 里**没有** GEARS 的 T2 run 目录（只有 baselines 的 T2 run；简报 #06 记载 gears T2 v2–v4 为失败/空目录）。因此用唯一存档的 norman s149 GEARS 模型（`gears_norman_T3-simulation_s149_r20261030-232742-82a2/gears_model`）走 `run_gears_t1.py` 的 T2 分支逻辑重算：

| 项 | 值 |
|---|---|
| 可行条件数（扰基因 ∈ model.pert_list） | 81/86 |
| R²(DE)（绝对） | **-1.0816** ± 0.766 |
| Pearson(DE) | +0.5584 |
| Jaccard@20（绝对口径，含 control 偏移） | 0.1200 |
| 论文 per-seed 记录 | [-0.348, -1.012, -0.974]（n=[7, 81, 81]），cross-seed -0.7794±0.374 |

复算值落在论文两个 n=81 种子的区间内（−1.012 / −0.974，差 -0.070 / -0.108）；**不是逐位复现**：存档只有 T3 正典模型，T2 当年的 run 目录与划分已不在包里，词表因此给出 81 个可行条件而非 seed-149 的 7 个。方向、量级、「负值」结论一致；两次独立重算 -1.0816 / −1.0828（同模型同代码，差异 0.001）。

## 2. 知识源覆盖率（决定 PIE 是否真的「看见」未见基因）

adamson 86 个扰基因对四个扰动级知识源逐个查键（用模型实际查表的 `key_to_row`，不是 meta 的主键列表）：

| 源 | 原样本地源（键集 = norman 230） | T2 并集源（norman 230 ∪ adamson 86） |
|---|---|---|
| esm2 | 0/86（n_keys 227） | 75/86（n_keys 302） |
| string_space | 0/86（n_keys 228） | 75/86（n_keys 303） |
| depmap_gene_effect | 0/86（n_keys 226） | 75/86（n_keys 301） |
| perturbation_text | 0/86（n_keys 161） | 68/86（n_keys 229） |
| gene_text（输出侧基因轴） | 1731/1731 | 1731/1731 |

- **关键事实 1**：`s06` 适配的本地源把官方 PIE_sources 截到 norman 的 230 个扰动键，adamson 86 个扰基因命中 **0/86**。直接用它跑 T2，PIE 对每个测试扰动都只有 NO_SOURCE 掩码 token，预测退化为 context-only 均值——那不是「知识源条件化」的检验。
- **关键事实 2**：重建 T2 专用源后（`s19`，键集并集、嵌入逐字复制官方源、零拟合），esm2 / string_space / depmap_gene_effect 各 75/86、perturbation_text 68/86；**≥1 个源命中 82/86**，四个源全命中 61/86，四源全缺 **4/86**。
- 四源全缺（PIE 只能给 context-only 预测）：ATP5B, SARS, SLMO2, SRPR。机制自检：这四个条件的 delta 预测两两 max|差| = 0.0e+00（= 0，确认没有扰动信息）。
- 训练侧未变：norman 的 230 个键在同一批源里逐字保留；gene_text 仍覆盖 5,045 基因轴（3,417 有文本 + 1,628 补零，与 T3 那轮相同）；delta_p 网格仍是 19 bin / max 0.813，与 T3 一致。

## 3. 主结果（论文口径六指标）

### 3.1 全部 86 条件

| 方法 | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(均值轮廓) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE（as-deployed）** | **+0.3746** | +0.8362 | 0.4117 | 0.0735 | 0.9842 | 0.1080 | 86 |
| PIE（forced norman anchor，诊断） | -1.1127 | +0.5618 | 1.3454 | 0.1094 | 0.9276 | 0.1080 | 86 |
| ctrl-mimic（= mean_passthrough，同子样本） | +0.3985 | +0.8377 | — | 0.0000 | — | — | 86 |
| linear_transfer（论文，n=86） | +0.3989 | 0.8478 | — | 0.0963 | — | — | 86 |
| mean_passthrough（论文，n=86） | +0.4132 | 0.8429 | — | 0.0000 | — | — | 86 |
| random permutation（论文，n=86） | +0.6307 | 0.8908 | — | 0.2628 | — | — | 86 |
| GEARS（论文 cross-seed，n 均值 56） | -0.7794±0.374 | — | — | 0.1131 | — | — | 7/81/81 |

Jaccard/cosine 对 PIE 是「delta 与真值 delta」的形状指标；对 GEARS（绝对输出）它们的参照系含 control 偏移，二者不可直接比。同锚的 Jaccard 见 §3.3。

### 3.2 与 GEARS 可行子集对齐（同一批 81 个条件）

| 方法 | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(均值轮廓) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE（as-deployed）** | **+0.3686** | +0.8353 | 0.4195 | 0.0758 | 0.9840 | 0.1087 | 81 |
| PIE（forced norman anchor） | -1.0985 | +0.5618 | 1.3520 | 0.1110 | 0.9274 | 0.1087 | 81 |
| **GEARS（本机复算，绝对）** | **-1.0816** | +0.5584 | — | 0.1200 | — | — | 81 |
| GEARS（同锚：delta 挂 adamson ctrl） | +0.3720 | — | — | 0.0506 | — | — | 81 |
| ctrl-mimic（同条件） | +0.3918 | +0.8369 | — | 0.0000 | — | — | 81 |

### 3.3 引擎的「隐含 delta」质量（读法 B 的细节）

引擎 delta：PIE 直接输出 `delta_p_pred`；GEARS 用 `pred − norman ctrl 均值`（训练侧锚）。两者都挂到 **adamson** ctrl 上算指标，只考察扰动效应。

| 引擎 | n | ‖pred delta‖ | 幅度比（pred/true） | cos(delta) | Jaccard@20（同锚） | same-anchor R²(DE) |
|---|---|---|---|---|---|---|
| PIE | 86 | 2.866 | 0.69 | +0.1696 | 0.0735 | +0.3746 |
| GEARS | 81 | 1.960 | 0.46 | +0.2427 | 0.0506 | +0.3720 |

- 真值 delta 的平均范数 4.499；两个引擎都**低估幅度**（PIE 0.69×、GEARS 0.46×）。
- 同锚 R²：PIE +0.3746 vs GEARS +0.3720，打平；**两者都低于各自的 ctrl-mimic（+0.3985 全 86 / +0.3918 同 81 条件）**——引擎的 delta 在 R²(DE) 意义上都不如「什么都不做」。同锚 Jaccard 上 PIE 0.0735 略高于 GEARS 0.0506，cos 上 GEARS 略高（+0.24 vs +0.17）——两个引擎各有一半，谁也不占优。

### 3.4 与 GEARS 逐条件配对（同一批细胞子集）

| 项 | 值 |
|---|---|
| 配对条件数 | 81 |
| PIE（as-deployed）逐条件胜出 GEARS（绝对） | 76/81 |
| 平均差（as-deployed） | +1.4645 |
| 配对均值差（同锚：PIE as-deployed − GEARS same-anchor） | -0.0034 |
| PIE as-deployed R² 中位数 | 0.5192（>0 的条件 72/81） |
| GEARS 绝对 R² 中位数 | -1.1777（>0 的条件 7/81） |

### 3.5 按「扰基因是否有知识源表示」拆开（机制归因）

| 子集 | n | R²(DE) as-deployed | R²(DE) forced-norman | ctrl-mimic |
|---|---|---|---|---|
| 有 ≥1 个扰动源 | 82 | +0.3850 | -1.1022 | +0.4086 |
| 四源全缺（context-only） | 4 | +0.1596 | -1.3276 | +0.1901 |

## 4. 与 GEARS −0.779 的直接对比

| 对照 | PIE | GEARS | Δ(PIE−GEARS) |
|---|---|---|---|
| as-deployed（各自输出约定） | +0.3746 | -1.0816（本机复算 n=81） | +1.4562 |
| same-anchor（都挂 adamson ctrl；均值之差） | +0.3746 | +0.3720 | +0.0026 |
| forced-norman-anchor（各自训练侧锚） | -1.1127 | -1.0816 | -0.0311 |
| 论文 cross-seed 参照（GEARS 只能评可行子集） | +0.3746 | -0.7794（n 均值 56） | +1.1540 |

## 5. 判定与解释

**未打破**。判定规则（先声明）：以 as-deployed R²(DE) 为准；>0 且高于三条基线最高者（random 0.631）→ 打破；>0 且 ≥ control 直通 → 部分；其余（≤0、或低于 control 直通，即扰动分量不如不做）→ 未打破。

1. **符号变了，但不是迁移**：PIE +0.3746 是正的，GEARS -1.0816 是负的；这 +1.46 来自「PIE 的输出是 ctrl + delta、能拿到 adamson 的 control 均值」。同锚一比（§3.3），PIE +0.3746 vs GEARS +0.3720，打平。
2. **连零信息基线都没超过**：control 直通同子样本 +0.3985（论文 mean 0.4132、linear 0.3989、random 0.6307）；PIE +0.3746。引擎的 delta 是净负贡献（同锚 R² 低于 ctrl-mimic）。
3. **覆盖率不是解释**：82/86 的扰基因至少有一个知识源嵌入，61/86 四个源全有；有源组 +0.3850 vs 无源组 +0.1596（无源组那 4 个条件本身更难，其 ctrl-mimic 只有 +0.1901）；关键是在各自子集内，两组的 delta 都不如各自的 ctrl-mimic（+0.3850 < +0.4086；+0.1596 < +0.1901）。知识源给了表示，没有给出可迁移的**效应**。
4. **同病**：一旦把 PIE 也锚到 norman 的水平（读法 C），它掉到 -1.1127，与 GEARS 的 -1.0816 同量级。两个引擎都缺「跨研究的效应幅度 + 方向」，差别只在 control 锚是谁。

## 6. 限制

1. 基因空间是 norman∩adamson 的 1,731 基因（数据决定：adamson 契约 5,060 基因、与 norman 交集 1,731）。GEARS 的 T2 也在同一空间评测，两者可比；PIE 原生 5,045 轴在 adamson 上没有真值。
2. GEARS 的 −0.779 是 cross-seed 均值（n=7/81/81），本机只能用存档 T3 模型复算到 n=81 的 -1.0816；不可逐位对齐，本文以「同条件复算」为准。
3. 单训练种子（149）；PIE 侧没有 seed 方差。best ckpt @ step 1000，last（2000 步）R²(DE) as-deployed = +0.3171——末段过拟合（train loss 0.6 / val loss 2.3），结论按 best 读。
4. 4/86 的扰基因在四个扰动源里全缺（ATP5B, SARS, SLMO2, SRPR），它们的预测不含任何扰动信息；这既是 PIE 的能力边界，也是官方源构建的覆盖率边界。
5. 判定只覆盖「是否打破零重叠词表下引擎不可迁移」；不覆盖「知识源是否在别的设置下有用」（T3 同分布内 PIE 有效，见 PIE_norman_T3s149_report.md）。
6. 附注：runs/norman2adamson_pie_nosrc 是一次「换回 norman-only 源」的配置尝试，pie infer 只读 ckpt 内嵌配置、CLI 覆盖无效，产物与主 run 逐位相同，仅作记录，勿当作消融结果。

## 7. 复现入口

```
python code/s15_build_adamson.py                 # adamson -> PIE 输入（1,731 基因轴）
pie prep dataset=replogle label_format=table name=adamson ... # -> pie_data/adamson/preprocessed
python code/s19_build_t2_sources.py              # 并集键知识源 -> pie_data/sources_t2
python code/s18_coverage_adamson.py --src pie_data/sources_t2 --tag t2_union
powershell -File code/s20_run_t2.ps1 -Stage full # train 2000 -> infer -> s17 eval
python code/s17_pie_t2_eval.py --mode baselines-check   # 评测自证（bit 级）
python code/s16_gears_t2_selfcheck.py                   # GEARS 复算 + preds dump
python code/s24_engine_delta_diag.py                    # 引擎 delta 质量（读法 B）
python code/s21_make_t2_report.py                       # 本报告
```
