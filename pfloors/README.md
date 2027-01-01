# pfloors — 论文②的三个诊断仪器（reference models）

`pfloors/` 是一个自包含的 Python 包（可安装，`pip install -e .`），把论文里的三件"诊断仪器"做成可复用、可单独
测试的参考实现（口径与 `scripts/` 的产线脚本一致，但不依赖它们）：

| 仪器 | 回答的问题 | 对应正文 |
|---|---|---|
| `permutation_floor` | 零信息预测器借一条**真实** delta 能拿多少分？（模型必须超过的地板） | §2.3 / §2.4 |
| `split_delta_pearson` | 把控制群体拆成 A/B 后，delta-Pearson 还剩多少？（共享控制会虚高） | §2.5 |
| `vocabulary_audit` | 两套扰动词表到底重不重叠？（决定 T2 协议是否可行） | §3.1 / §2.2 |

依赖只有 `numpy` / `scipy`（`cli.py` 额外用 `pandas` 读 CSV）；**不导入 torch / scanpy**，
不需要 GPU、不需要网络。不修改 `scripts/` 下任何既有脚本。版本 1.0.0（`pyproject.toml`，console script：`pfloors`）。

## 安装与导入

从仓库根（或投稿包的 `04_代码与复现/`）安装：

```bash
pip install -e .        # 需要 numpy / scipy / pandas
```

安装后 `import pfloors` 与命令行 `pfloors --help` 均可用。不安装时，把 `pfloors/` 所在目录放到 `sys.path` 上即可（如投稿包的 `04_代码与复现/`）：

```python

```python
from pfloors import permutation_floor, split_delta_pearson, vocabulary_audit
```

## 1. `permutation_floor(deltas, de_idx=None, seed=0, n_draws=1, metric="r2_de")`

**定义.** 给定真实 delta 矩阵 `D`（形状 `(n_cond, n_gene)`，行=条件、列=基因），对条件 `i`
第 `b` 次从 `{1..n_cond} \ {i}` 均匀抽一个供体 `j_b`（有放回），

```
r2_de(i, b) = 1 − Σ_{k∈I_i} (D[i,k] − D[j_b,k])²  /  Σ_{k∈I_i} (D[i,k] − mean_{k∈I_i} D[i,k])²
F_i         = (1/B) Σ_b r2_de(i, b)                 # 逐条件地板
Floor       = mean_i F_i,  sd_i F_i (ddof=1)        # 汇总
```

`metric="pearson_de"` 把上式换成 DE 基因上的 Pearson，`"mse_de"` 换成 DE 基因上的 MSE。
供体永不等于查询自身；`r2_de` 是 **delta 空间**的 R²（分母是真实 delta 的离差），
不是绝对表达 R²。

**输入 / 输出.**

| 项 | 形状 | 说明 |
|---|---|---|
| `deltas` | `(n_cond, n_gene)` | 真实 delta 矩阵 |
| `de_idx` | `None` / `(n_gene,)` / `(n_cond, k)` | 共用尺子 / 逐条件 DE（每行等长，top-k 截齐） |
| 返回 | `dict` | `per_condition (n_cond,)`、`per_condition_sd (n_cond,)`、`summary{mean,sd,median,min,max,n_valid}` |

同一 `seed` 逐位可复现。`n_cond < 2`、`n_draws < 1`、未知 `metric`、`de_idx` 越界或行数不符
均抛 `ValueError`；真 delta 在评测基因上为常数时该条件记 `NaN`，汇总只统计有限值。
`n_draws = 1` 时 `per_condition_sd` 为 `NaN`（单次抽样无离散度）。

> 语义提醒：地板借的是真实生物信号，所以它本身"含信息"；它是模型必须超过的
> oracle 级参照，不是可部署的零信息基线（T1 的供体取自目标细胞系，见 §2.3）。

## 2. `split_delta_pearson(pred_mean, true_mean, ctrl_a, ctrl_b, de_idx=None)`

**定义.**

```
δ_true = true_mean − mean(ctrl_a)      # 真 delta 用控制子集 A 中心化
δ_pred = pred_mean − mean(ctrl_b)      # 预测 delta 用控制子集 B 中心化
r      = Pearson(δ_pred[I], δ_true[I])
```

共享同一控制时（预测也减 `mean(ctrl_a)`），控制的抽样噪声以**同号**进入两侧 delta，
相关性被系统性抬高。当预测以该共享控制为基座（本文所有引擎的构造方式）时，拆分后
预测侧换独立子集，`r` 下降；对任意预测不保证逐条下降。按 §2.5 的口径，控制拆分的
噪声地板本身仍偏高，因此 **above-floor 是真实信号的下界**。

**输入 / 输出.** `pred_mean`、`true_mean` 为 `(n_gene,)`；`ctrl_a`、`ctrl_b` 为
`(n_cells, n_gene)` 或已算好的 `(n_gene,)` 均值；`de_idx` 为 `(k,)` 或 `None`（全部基因）。
返回 `float`；任一 delta 在评测基因上方差为 0 时返回 `NaN`。

与 `scripts/appendix_delta_r2.py::delta_pearson2` 同一定义，形参对应关系为
`delta_pearson2(pred, true, ctrl_pred=ctrl_b, ctrl_true=ctrl_a, de_idx)`。

## 3. `vocabulary_audit(vocab_a, vocab_b, exclude=("ctrl",))`

**定义.** `A = set(vocab_a) \ E`，`B = set(vocab_b) \ E`，`E` 为控制/占位词
（默认 `{"ctrl"}`）。返回

```
|A|, |B|, |A∩B|, |A∪B|,  J = |A∩B| / |A∪B|  (并集为空记 0.0),  disjoint = (|A∩B| == 0)
```

外加 `shared` / `only_a` / `only_b`（排序列表）、`excluded`（实际被剔除的词）、
`n_a_raw` / `n_b_raw`（去重后、剔除前）。仅去首尾空白，**大小写敏感**，不做别名归并。

**输入 / 输出.** 任意字符串可迭代对象（list、set、`np.ndarray`、文件读出的行）；
返回 `dict`，字段均为 JSON 友好类型。

## 最小示例（8 行，可直接复制）

```python
import numpy as np
from pfloors import permutation_floor, split_delta_pearson, vocabulary_audit
rng = np.random.default_rng(0)
deltas = rng.normal(size=(200, 50)) + rng.normal(0, 0.8, 50); de = np.argsort(-np.abs(deltas), axis=1)[:, :20]
print(permutation_floor(deltas, de, seed=0, n_draws=10)["summary"]["mean"])
ca, cb = rng.normal(size=(200, 50)), rng.normal(size=(200, 50))
print(split_delta_pearson(ca.mean(0) + deltas[0], ca.mean(0) + 0.9 * deltas[0], ca, cb, de[0]))
print(vocabulary_audit(["TP53", "ctrl"], ["TP53", "EGFR", "ctrl"])["disjoint"])
```

## 论文对照表

| 论文位置 | 论文里的做法 | 本模块仪器 | 典型调用 |
|---|---|---|---|
| §2.3 Engines and baselines | permutation 基线（"floor mirror"）：借同层另一条件的真实 profile/delta，seed 固定；T1 的供体来自目标细胞系，故为 oracle 级参照 | `permutation_floor` | `permutation_floor(deltas, de_idx, seed=149, n_draws=10)` |
| §2.4 Metrics and statistics | 逐条件 top-20 DE（\|mean diff\|）、单一共享尺子；delta-Pearson 与 R² 口径（`r2_de` 是 delta 空间 R²，非绝对表达 R²） | `permutation_floor(metric=...)` + `split_delta_pearson(de_idx=...)` | `permutation_floor(deltas, de, metric="pearson_de")` |
| §2.5 Control-splitting robustness | 真 delta 用 ctrl_A 中心化、预测用 ctrl_B；共享控制的噪声地板偏高，above-floor 为下界 | `split_delta_pearson` | `split_delta_pearson(pred, true, ctrl_a, ctrl_b, de)` |
| §3.1 Vocabulary disjointness | norman vs adamson：105 vs 86 个扰动基因，交集为空 → T2 改为 fully-unseen-gene | `vocabulary_audit` | `vocabulary_audit(norman_vocab, adamson_vocab)` |
| §2.2 The four-level ladder | T2 的可行性边界由两套词表交集决定（交集为 0 时无共享条件） | `vocabulary_audit` | 同上，读 `n_shared` / `disjoint` |

## 命令行

安装后直接执行（未安装时 `python -m pfloors.cli ...` 等价）：

```bash
python -m pfloors.cli floor --deltas deltas.csv --de-idx de.csv --seed 0 --n-draws 10 --out floor.json
python -m pfloors.cli split --pred pred.csv --true true.csv --ctrl-a a.npz:ctrl_a --ctrl-b b.csv --de-idx de.csv
python -m pfloors.cli audit --vocab-a gears_vocab.npz:vocab --vocab-b conds.txt --exclude ctrl,control
```

- 矩阵支持 `.csv/.txt/.tsv`（自动识别一行表头）与 `.npz` / `.npy`；`.npz` 用 `file.npz:key`
  指定数组（只有一个数组时可省略）。
- DE 索引若是单列/单行 CSV，按 1-D 索引读取；多列且行数等于条件数时按逐条件 DE 读取。
- 结果打印为 JSON；`--out` 另存一份。`NaN` 在 JSON 中写作 `null`（严格 JSON）。
- `python -m pfloors.cli --help` 与各子命令 `--help` 均可用。

## 测试与 smoke

在仓库根（或投稿包 `04_代码与复现/`）执行：

```bash
python -m unittest discover -s pfloors/tests -t . -v
python pfloors/smoke.py
```

`tests/test_pfloors.py` 全部使用纯合成小数据，含两个刻意构造的用例：

1. 两个条件携带**完全相同**的真 delta，唯一供体就是这条真 delta → 地板 = 1.0（指标上界）；
2. oracle 把真 delta 原样加到控制上时，共享控制版 r = 1.0，拆分版 r < 1 —— 方向与
   §2.5 的"地板被高估、above-floor 是下界"一致。

`smoke.py` 用 200 条件 × 50 基因的合成数据跑三件套，打印地板均值、拆分前后 r 与词表审计，
并检查未导入 torch/scanpy。

## 验证状态（2026-12-01）

- `python -m unittest discover -s pfloors/tests -t . -v`（venv Python 3.12.10 / numpy 2.5.4 /
  pandas 2.3.3 / scipy 1.18.1）：**19/19 通过**。
- `python pfloors\smoke.py`：200×50 合成数据，**5/5 检查通过**（含"未导入 torch/scanpy"）。
- `split_delta_pearson` 与产线函数 `scripts/appendix_delta_r2.py::delta_pearson2`
  在 20 组随机输入上逐位一致（最大绝对差 0.0）。
- 未覆盖：真实数据规模下的耗时/内存、GPU 路径（本模块不涉及）、Windows 以外的路径处理。

## 复现论文 §3.8 的 permutation 地板（口径重要）

`permutation_floor` 的算法不区分空间，但**传入什么矩阵决定口径**：

| 传入 | `space` | 含义 | 对应论文数字 |
|---|---|---|---|
| `D_<line>`（逐条件 delta） | `"delta"` | delta 空间地板 | 与 §3.8 不直接可比 |
| `T_<line>`（绝对均值轮廓） | `"absolute"` | 绝对轮廓地板 | §3.8 的 HepG2 0.551 / Jurkat 0.606 / K562 0.713 / RPE1 0.440 |

```python
import numpy as np
from pfloors import permutation_floor

z = np.load("supplementary/four_line/deltas_4lines.npz", allow_pickle=True)
de = z["DE"].item()
for line in ("hepg2", "jurkat", "k562", "rpe1"):
    r = permutation_floor(z[f"T_{line}"], de_idx=np.asarray(de[line], dtype=int),
                          n_draws=10, seed=149, metric="r2_de", space="absolute")
    print(line, round(r["summary"]["mean"], 3))
```

本机实测（n_draws=10, seed=149）：0.559 / 0.606 / 0.710 / 0.436，与论文的
0.551 / 0.606 / 0.713 / 0.440 相差 ≤0.008（差异来自抽样次数与种子不同）。
