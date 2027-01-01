# State 公开预训练 ckpt 在 norman T3-s149 上的推理与「算力 vs 架构」判定

> **脚本路径说明**：本表中的 `code/…` 指研究期独立工作区 `_pie_ladder/code/` 或 `_state_ladder/code/`（见 `PILOT_SCRIPTS_NOTE.md`），不是仓库根 `scripts/`；冻结产物已存档，可不经重跑复核。

- 日期：2026-12-06
- 环境：Windows / Python 3.12.10 / arc-state 0.11.1 / RTX 5060 Ti 16 GB
- 评测口径：`论文②投稿包/code/scripts/metrics.py`（与论文、GEARS 复现完全同一实现）
- 机读结果：[state_pretrained_ckpt_results.json](state_pretrained_ckpt_results.json)

---

## 0. 一句话结论

**不是算力不足。** 但需要先说清一件事：**Arc 公开的 checkpoint 不是通用基础模型，而是三个数据集各自微调、词表封闭的迁移模型，无法直接搬到 norman 上做「满预算评测」**——所以本轮既没有、也不可能用它们得到可与 0.252 / 0.593 直接并列的 R²(DE)。

在唯一可机械执行的子集上（410 基因 × 9 条件），该 ckpt 的 R²(DE)=**0.172**，**低于 control-mimic 基线（0.784）**，更远低于我们 2k 步的 0.874 和 GEARS 的 0.956（同子集）。这个数字不能用来判架构，但它与下面三条独立证据一起，把「算力不足」这个解释排除掉了。

---

## 1. 这些 checkpoint 到底是什么

### 1.1 仓库结构（逐个核实）

`github.com/ArcInstitute/state` 的 CLI 是 `state tx train/predict/infer`；HF 上的 6 个仓库不是「6 个模型」，而是 **36 个 canonical 模型的集合**（README 明示），按「数据集 × 输入表示 × fewshot/zeroshot × 留出上下文」组织：

| 仓库 | 训练数据 | 扰动列 / 词表 | 控制扰动 | 细胞上下文键 | 输出空间 |
|---|---|---|---|---|---|
| `ST-HVG-Tahoe` / `ST-SE-Tahoe` | Tahoe-100M | `drugname_drugconc`，**1,138 个药物×剂量** | `DMSO_TF` | `cell_name`（50 个癌细胞系） | 2,000 HVG |
| `ST-HVG-Parse` / `ST-SE-Parse` | Parse PBMC | `cytokine`，**91 个细胞因子**（4-1BBL/APRIL/BAFF…） | `PBS` | `cell_type_clean` | 2,000 HVG |
| `ST-HVG-Replogle` / `ST-SE-Replogle` | Replogle（K562/RPE1/HepG2/Jurkat） | `gene`，**2,024 个基因符号** | `non-targeting` | `cell_line` | 2,000 HVG |

其中 `X_hvg` = 直接把 2,000 个 HVG 的表达当输入/输出；`X_state` = 用 SE 的 2,058 维隐向量，输出也是隐向量（要转成基因还得再挂 SE 的 decoder）。

### 1.2 加载方式（实测）

- `state tx predict --output-dir <run> --checkpoint final.ckpt --toml <自己的 toml>` 是官方路径；但 run 目录里的 `config.yaml` 保留 Arc 集群的绝对路径（`/data/replogle_llm/k562_zeroshot.toml`），必须自备 TOML。
- 更稳的是直接走 Python API（我们 `code/s33_state_predict.py` 的做法）：从 ckpt 的 `hyper_parameters` 重建 `StateTransitionPerturbationModel`，`load_state_dict(strict=True)`。
- **实测坑**：三个仓库的宽度与序列长度各不相同（Tahoe h768/`cell_set_len`256、Replogle h128/32、Parse h384/512），不能跨仓库套用超参；必须以 **ckpt 自身 `hyper_parameters`** 为准（本轮的 Replogle k562 实测为 h128 / 32 / 120k 步 / batch 64），否则 `load_state_dict` 直接报维度不符。
- 另：torch ≥2.6 的 `weights_only=True` 默认值会让加载静默失败，已按要求设 `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1`。

### 1.3 关键结构性发现

`forward()` 只接受 `pert_emb`（one-hot，维度=词表大小）+ `ctrl_cell_emb`（basal 表达）+ `batch` 索引，**没有 cell-type 条件**——上下文完全由 control 细胞的 basal state 决定。这对跨数据集推理是好事（不需要 cell-type one-hot 对齐），但也意味着**扰动只能取词表内的 one-hot**：`pert_encoder` 是 `Linear(2024→128)`，词表外基因没有任何可用表示。

---

## 2. 泄漏检查（先做，结论：无样本级泄漏，但有细胞系/模态重叠）

| 检查项 | 结果 | 依据 |
|---|---|---|
| norman 是否出现在任一训练集 | **否** | 三个仓库 README 与 `benchmark/dataset_metrics.csv`（171 行）只含 Parse/Replogle/Tahoe，0 行提及 norman；`model_index.json` 也无 norman |
| 训练数据路径 | 无 norman | 各 run `config.yaml`：`/data/tahoe_se/…`、`/data/replogle_llm/k562_zeroshot.toml`、Parse 的 split toml |
| 扰动标签重叠 | 无 | norman 是 `A+B` 组合 CRISPRa；三个词表分别是药物/细胞因子/单基因 |
| **细胞系重叠** | **有（K562）** | Replogle 训练细胞系含 K562，正是 norman 的细胞系 |
| **扰动模态** | **不一致** | Replogle = CRISPRi 敲低；norman = CRISPRa 激活，同基因效应方向常相反 |

补充：`zeroshot/k562` 这一支把 K562 **整列留出**（训练时没见过 K562 细胞），所以严格说没有「同细胞系样本」泄漏；但它在 RPE1/HepG2/Jurkat 上学到的 CRISPRi 基因效应被直接套到 K562 上，且基态由 norman 自己的 control 提供。**结论：可以用，但必须标注为「跨数据集 + 跨模态」迁移，不能当成干净的同分布评测。**

---

## 3. 为什么「零成本回答」这个前提不成立

这是本轮最重要、也最容易被忽略的一节。要把 norman 喂进这个 ckpt，有三道硬约束：

### 3.1 扰动词表：68 个靶基因只覆盖 4 个

| 指标 | 数值 |
|---|---|
| test 条件数 | 116（全部为 `A+B` 或 `A+ctrl`） |
| 不同靶基因数 | 68 |
| 其中在 Replogle 2,024 词表内 | **4** |
| 至少一个靶在词表内的条件 | **9 / 116** |
| 全部靶基因都在词表内的条件 | **2 / 116**（`PLK4+ctrl`、`PLK4+STIL`） |

其余 107 个条件只能退化为 `non-targeting`（即「不扰动」）预测。

### 3.2 基因空间：2,000 HVG 只交集 410 个

契约是 5,045 个基因（`var_names` 是 Ensembl ID，符号在 `var['gene_name']`，这一点若按 `var_names` 直接取交集会得到 0，是个陷阱）。按符号取交集：

| 指标 | 数值 |
|---|---|
| ckpt 的 2,000 HVG | 2,000 |
| 契约 5,045 基因中的交集 | **410** |
| 只能置 0 的输入基因 | **1,590（79.5%）** |

### 3.3 组合扰动：ckpt 只见过单基因

全部 test 条件都是双基因。本轮用「词表内靶基因 one-hot 的算术平均」表示（`pert_encoder` 是线性层，等价于嵌入平均）。为排除这一任意选择的影响，做了 4 种编码的敏感性检查：

| 编码 | R²(DE) | Pearson | Jaccard@20 |
|---|---:|---:|---:|
| mean（主分析） | 0.1724 ± 0.2557 | 0.5649 | 0.1018 |
| sum | 0.1567 ± 0.2521 | 0.5620 | 0.1056 |
| first（只用第一个靶） | 0.1766 ± 0.2582 | 0.5677 | 0.1056 |
| last（只用最后一个靶） | 0.1674 ± 0.2537 | 0.5624 | 0.1018 |

四种编码差异 < 0.02，**结论不是编码选择造成的**。

> 因此：**「跑一遍满预算权重就能回答审稿人」在工程上不成立**——不是下载失败或加载失败，而是模型的输入/输出/扰动三套词表与 norman 对不上。这一点必须如实写进 response，不能包装成一个 0.2x 的 R²。

---

## 4. 实际推理设置

- ckpt：`arcinstitute/ST-HVG-Replogle` / `zeroshot/k562/checkpoints/final.ckpt`
  - SHA256 `ECF809BF3DBA313A48B13F7C0146526889901037DEF01C7751DC71811973B702`，164,071,711 bytes
  - h128 / 8 层 / `cell_set_len=32` / 120k 步 / batch 64 / `pert_dim=2024` / `output_dim=2000`
- basal：契约 ctrl 子样本 n=2,000（rng 149），按 ckpt 的 2,000 HVG 顺序构造，缺失基因置 0
- 分块：每 32 个细胞一次前向（与 `cell_set_len` 一致），对预测取均值 → 条件均值
- `batch` 索引固定 0（ckpt 有 56 个 batch 槽，norman 无对应 batch）
- 输入空间诊断（同一 control 子样本，`non-targeting` 预测 vs 实测 control 均值）：

| 指标 | 数值 |
|---|---:|
| Pearson（410 个真实基因） | 0.869 |
| Pearson（2,000 基因，含 1,590 个零点） | 0.561 |
| 回归斜率（obs ~ pred） | 0.976 |
| 截距 | 0.069 |
| 均值 pred / obs | 0.638 / 0.692 |

斜率≈1、相关 0.87，说明**推理管线没有喂错输入**；0.56 的低相关是 1,590 个置零基因造成的，而不是模型或代码坏了。

---

## 5. 结果

### 5.1 论文口径（5,045 基因 / 116 条件）

| 模型 | R²(DE) | Pearson | Jaccard@20 |
|---|---:|---:|---:|
| State 2k 步（s149） | 0.2807 | 0.7792 | 0.1468 |
| State 2k 步（3 seed 均值，论文值） | **0.252 ± 0.028** | — | — |
| State 3k 步（s149） | 0.2107 | 0.7842 | 0.2177 |
| GEARS（s149，同 split） | **0.5932** | 0.8535 | 0.2198 |
| GEARS（3 seed 均值） | 0.667 ± 0.091 | — | — |
| **Arc 公开 ckpt** | **不可测**（词表/基因空间不覆盖） | — | — |

### 5.2 可执行子集（410 基因）——只能臂间比，不能与 5.1 比

**9 个「至少一个靶在词表内」的条件：**

| 臂 | R²(DE) | Pearson | Jaccard@20 |
|---|---:|---:|---:|
| Arc ckpt（零样本） | **0.1717 ± 0.2548** | 0.5645 | 0.1018 |
| 我们 State 2k 步 | 0.8736 ± 0.0702 | 0.9421 | 0.2857 |
| GEARS（n=8） | 0.9563 ± 0.0192 | 0.9818 | 0.3760 |
| control-mimic | 0.7839 ± 0.1076 | 0.9069 | 0.0316 |

**全部靶基因都在词表内的 2 个条件（`PLK4+ctrl`、`PLK4+STIL`）：** Arc 0.3894 / 我们 0.9457 / GEARS 0.9418（n=1）/ ctrl-mimic 0.8862。

**全部 116 条件（107 个退化为 non-targeting）：** Arc 0.0263 / 我们 0.7964 / GEARS 0.8959（n=81）/ ctrl-mimic 0.7183。

> **为什么子集 R² 会普遍变高**：410 个基因是「Replogle HVG ∩ 契约 5,045」的交集，动态范围更大、更好拟合（我们 2k 从 0.281 升到 0.796）。这是推测，但与「HVG 取交集」的定义一致。**因此 0.172 绝不能与 0.252 并列**；能比的只有同一子集内的四行。

### 5.3 怎么读这个 0.172

- 它**低于 control-mimic**（0.784）。推测原因：在 79.5% 输入缺失 + 单→双基因外推的条件下，该 ckpt 的预测幅度/方向已失真，净贡献为负；本轮未做消融验证这一归因。
- 但它的 Jaccard@20（0.102）**高于** control-mimic（0.032）：说明它确实捕捉到了一些扰动特异的 DE 方向，不是完全瞎猜。
- 该 ckpt 在**自己**的跨细胞系基准上也不强：Arc 存档的 `k562_agg_results.csv`（1,383 个扰动，CellEval v1）Pearson delta = **0.183**、Jaccard@N = 0.175、DE 方向一致率 0.589。**「满预算权重」≠「强通用模型」**。

---

## 6. 算力账

| 模型 | 步数 | batch | cell_set_len | cell-visits | 隐藏维度 | R²(DE) |
|---|---:|---:|---:|---:|---:|---:|
| Arc Replogle k562 zeroshot | 120,000 | 64 | 32 | **245,760,000** | 128 | 未能在 norman 上有效评测 |
| 我们 State pilot | 2,000 | 4 | 256 | **2,048,000** | 768 | 0.2807（s149） |
| GEARS | 20 epoch | — | — | **≈965,780** | 64 | **0.5932** |

- Arc 的预训练预算是我们 pilot 的 **120×**（cell-visits）。
- **GEARS 只用我们 0.47× 的 cell-visits、1/12 的隐藏维度，却高 +0.31 R²(DE)。**
- 我们自己的步数曲线：2000 → 3000 步，R²(DE) 0.2807 → 0.2107，val loss 0.5513 → 0.543（几乎不动）。

---

## 7. 判定：算力 vs 架构

**判定：不是算力不足；更可能是架构/训练目标与数据适配问题。**

三条互相独立的证据：

1. **同数据、同 split 下，算力更少的模型赢。** GEARS ≈0.97M cell-visits / h64 拿到 0.593，我们给 State 2.05M cell-visits / h768 只有 0.281。如果瓶颈是算力，这个排序不可能出现。
2. **加步数没有单调收益。** 2000→3000 步 R²(DE) 反而下降，val loss 基本不动。用一个 0.31 的缺口去赌「再多 10 倍步数」，现有曲线不支持。
3. **模型并不小。** 我们 h768/8 层，Arc 公开的 Replogle ckpt 只有 h128/8 层；「State 架构太小」在本对比里不成立，问题更可能在**训练目标**（256 细胞集合上的 energy/MSE、残差预测、全基因 MSE）与**组合扰动的表示**上。

**必须同时说清的边界：**

- 本轮**没有**证明「架构是唯一原因」。只证明了「算力不是充分解释」。
- 公开 ckpt **不能**作为「满预算就行」的反证或正证：它不是通用模型，而是三个数据集各自的微调产物，输入/输出/扰动三套词表都锁死。把它硬搬到 norman，测到的是**域迁移失败**，不是架构好坏。
- 真正决定性的实验是：**用该 ckpt 做 warm start，在 norman 上训练到 ≥GEARS 的 cell-visits，再同口径评测**。但该 ckpt 的 `basal_encoder`(2000→128)、`project_out`(128→2000)、`pert_encoder`(2024→128) 全部与 norman（5,045 基因、不同扰动表）维度不符，warm start 只能迁移 8 层 transformer 主干——这已是另一项实验，不在本轮 4.5 h 时盒内。

---

## 8. 产物清单

| 文件 | 内容 |
|---|---|
| `state_pretrained_ckpt_results.json` | 全部机读结果（含 ckpt 哈希、词表统计、三档子集指标、算力账） |
| `state_arc_replogle_norman_s149_pred.npz` | 116 条件 × 2,000 基因的预测均值 + control 诊断向量 |
| `state_arc_replogle_norman_s149_pred.json` | 推理元数据（hparams、覆盖率、诊断） |
| `state_arc_replogle_norman_s149_subset_eval.json` | 四档子集的四臂指标 |
| `state_arc_replogle_norman_s149_per_condition.csv` | 逐条件明细 |
| `state_arc_pert_repr_sensitivity.json` | 4 种扰动编码的敏感性 |
| `data/arc_hf/norman_arc_overlap.json` | 基因/条件覆盖审计 |
| `arc_infer_gpu.log` | 推理日志（含取/放锁记录） |

复跑命令：

```powershell
# 推理（自动取/放 GPU 锁）
& "D:\资料\课题\虚拟细胞\cki\论文②\venv_state\Scripts\python.exe" -u `
  "D:\AI本地部署\cell-eval2-VCC\_state_ladder\code\s99_gpu_run.py" `
  "s98_arc_infer.py" --device cuda --n-ctrl 2000
# 子集评测
& "D:\资料\课题\虚拟细胞\cki\论文②\venv_state\Scripts\python.exe" -u `
  "D:\AI本地部署\cell-eval2-VCC\_state_ladder\code\s100b_eval_arc_subset.py"
```

---

## 9. 三段式交付摘要

### 9.1 做了什么

| 文件 | 改动意图 |
|---|---|
| `code/s90_probe_hf.py` … `s104_fetch_arc_eval.py` | 经 hf-mirror 取 6 个仓库的 README/config/var_dims/benchmark/存档评测，建立 ckpt 清单与训练数据口径 |
| `code/s96b_overlap_symbols.py` | 按基因符号（非 Ensembl ID）算 norman ∩ ckpt 词表，产出覆盖审计 |
| `code/s98_arc_infer.py` | 用 ckpt 自身 hparams 重建模型（strict 加载），在 norman 116 条件上推理，落 pred_mean + 诊断 |
| `code/s99_gpu_run.py` | 原子取/放 GPU 锁（O_CREAT\|O_EXCL、60 s 轮询、死 pid 改名 `.stale_<pid>`、240 min 上限） |
| `code/s100b_eval_arc_subset.py` | 四臂（Arc/2k/GEARS/ctrl-mimic）同子集、同 rng、同 metrics 口径评测 |
| `code/s101_pert_repr_sensitivity.py` | 双基因扰动 4 种编码的敏感性检查 |

关键取舍：**没有**为了凑出「一个像 0.59 或 0.25 的数」而把 ckpt 硬套到 5,045 基因全空间，也没有用我们的 2k 权重冒充预训练权重；改为「全 116 条件照跑（107 个如实标为退化）+ 9 条件可表达子集 + 同子集三臂对照」。

### 9.2 验证了什么

| 检查 | 结果 | 层级 |
|---|---|---|
| ckpt 可加载 | `load_state_dict(strict=True)` 无 missing/unexpected | 运行 |
| 推理管线输入正确 | control 预测 vs 实测 control 均值：Pearson 0.869、斜率 0.976（410 真实基因） | 运行 |
| 扰动编码不敏感 | 4 种编码 R²(DE) 0.157–0.177 | 运行 |
| 词表覆盖 | 68 靶基因→4 在词表；116 条件→9 可表达、2 双靶 | 运行 |
| 基因交集 | 410 / 2,000（置零 1,590） | 运行 |
| 三臂同口径 | Arc 0.172 / 2k 0.874 / GEARS 0.956 / ctrlmimic 0.784（9 条件×410 基因） | 运行 |
| 论文口径基线可复现 | 我们 2k 的 0.2807 与历史 `state_t3s149_metrics_step2000.json` 一致 | 运行 |
| Arc 自身基准 | 存档 `k562_agg_results.csv`：Pearson delta 0.183（1,383 扰动） | 读文件 |

### 9.3 没验证什么

| 项 | 原因 | 建议 |
|---|---|---|
| 5,045 基因 / 116 条件全口径下的 Arc ckpt 指标 | 词表与基因空间不覆盖，强评不可解释 | 不建议补；如审稿人坚持，需先重训 pert/basal/output 三层 |
| warm start（预训练主干 + norman 微调）到 ≥GEARS 预算 | 三层维度不符，只能迁主干；超出 4.5 h 时盒 | 由父 agent 决定是否单开一项（估 6–10 h GPU） |
| ST-SE 系列（X_state 路线） | 需 SE-600M + decoder，成本更高且不改变结论 | 非必要 |
| 其余 5 个 ckpt 族逐一推理 | 药物/细胞因子词表无法表示基因 CRISPRa | 不需要 |
| 「架构是唯一原因」的强主张 | 本轮只证伪「算力不足」，未做架构消融 | 若要写进 response，措辞限定为「算力不是充分解释」 |
