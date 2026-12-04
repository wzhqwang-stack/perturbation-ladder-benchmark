# PIE T2 反向（adamson → norman，283 条件）：三段式是否重现

- 引擎：arc-pie 1.0.1（`pie train` / `pie infer`，未用替代实现）；训练只用 **adamson**，评测是 **norman 全部 283 个条件**
- 训练：2,000 步、batch 16、bf16-mixed、seed 149、单卡 RTX 5060 Ti 16 GB（74.9 分钟；best@step 250 / last@step 2000）；训练扰动 54 个（adamson T3-s149 train）+ 验证 6 个
- 知识源：esm2 / string_space / depmap_gene_effect / perturbation_text / context_text + gene_text，沿用正向的并集源 `pie_data/sources_t2`（键集 = norman 230 ∪ adamson 86）
- 评测：论文同一实现（逐条件真值均值 vs 预测均值，DE = top-20 |均值差|，ctrl 子样本 n=2,000，condition ≤500 细胞，rng 149，中心化 R²，Jaccard@20）；基因空间 = norman∩adamson 的 1731 基因

## 0. 一句话结论

**反向的三段式重现。** as-deployed R²(DE) = +0.3870（与 GEARS 可比的 276 条件；全 283 条件为 +0.3884），GEARS 反向（同一 adamson 训练侧）as-deployed = -0.3070，差 +0.6940；同锚（都挂 norman ctrl，只比 delta）PIE +0.3870 vs GEARS +0.4249，差 -0.0379；强制 adamson 锚后 PIE 掉到 -0.5594。按预注册判据（以 as-deployed R²(DE) 为准：>0 且高于三条基线最高者 → 打破；>0 且 ≥ control 直通 → 部分；其余（≤0 或低于 control 直通）→ 未打破），本轮判定：**未打破**。

三个必须分开的读数：

| 读法 | PIE | GEARS | 说明 |
|---|---|---|---|
| A. as-deployed（各自输出约定，n=276） | **+0.3870** | -0.3070 | PIE = norman ctrl + delta；GEARS = 绝对表达（隐含锚是训练侧 adamson ctrl） |
| B. same-anchor（都挂 norman ctrl，只比 delta） | +0.3870 | +0.4249 | 去掉 control 水平差 |
| C. forced-adamson-anchor（PIE 也锚 adamson） | -0.5594 | -0.3070 | PIE 失去目标 ctrl 后的样子 |
| 参照：control 直通（同子样本） | +0.3991 | — | 零信息基线（全 283 条件为 +0.4050） |

读法 A 的差值 +0.6940 全部来自「PIE 拿到目标数据集的 control 均值」这一条；同锚后两者差 -0.0379。

## 1. 评测自证（先证尺子）

### 1.1 反向基线三件套逐位对账

| 方法 | 本次复算 R²(DE) | 存档 metrics.json | abs diff | n |
|---|---|---|---|---|
| linear_transfer | 0.4155389451 | 0.4155389451 | 0.0e+00 | 283 |
| mean_passthrough | 0.4002081707 | 0.4002081707 | 0.0e+00 | 283 |
| random | 0.2992834323 | 0.2992834323 | 0.0e+00 | 283 |

三方法 abs diff 全为 0.0（283 条件、1,731 基因、同一 rng 序列）：gene 空间、ctrl 子样本、细胞上限、DE 规则、中心化 R²、Jaccard 与投稿包实现逐位一致。**尺子没问题。**

### 1.2 283 条件 vs 236 个扰动键

norman 的 283 个条件字符串 collapse 成 236 个唯一扰动键：47 组是 `GENE+ctrl` / `ctrl+GENE` 的顺序变体。PIE 的行以（context, 扰动键）为粒度，因此这 47 组各自两两共享同一条预测；真值与 DE 仍按各自条件的细胞子集单独计算。GEARS 与基线按条件字符串逐个预测/计算，不受此影响。

### 1.3 checkpoint 选择

协议按验证集 AUPRC 选 best：本轮 best 停在 **step 250**（val AUPRC 自第一次验证后再未提升，train loss 0.3 / val loss 2.4–2.9，54 个训练扰动的过拟合）。按要求训练满 2,000 步的 last ckpt 读数为主表：A R²(DE) +0.3836（best，step 250）vs +0.3884（last，step 2,000）。两个 checkpoint 给出同一结论（都低于 control 直通），故 ckpt 选择不影响判定。

## 2. 知识源覆盖率（反向侧：norman 扰动基因）

norman 236 个唯一扰动键对四个扰动级知识源逐个查键（模型实际查表的 `key_to_row`）：

| 源 | 覆盖（键） | 缺失数 |
|---|---|---|
| esm2 | 227/236 | 9 |
| string_space | 228/236 | 8 |
| depmap_gene_effect | 226/236 | 10 |
| perturbation_text | 161/236 | 75 |
| gene_text（输出侧基因轴） | 1731/1731 | 0 |

- **≥1 个源命中 228/236；四源全命中 161/236；四源全缺 8/236**（C19orf26, C3orf72, IER5L, KIAA1804, LYL1+IER5L, RHOXF2BB, RHOXF2BB+SET, RHOXF2BB+ZBTB25）
- 条件层面：276/283 的条件至少有一个扰基因有源；7 个条件四源全缺（C19orf26+ctrl, C3orf72+ctrl, IER5L+ctrl, KIAA1804+ctrl, RHOXF2BB+ctrl, ctrl+C19orf26, ctrl+IER5L），PIE 对这些条件只能给 context-only 预测。
- 注意：`perturbation_text` 只覆盖 161/236，是四个源里最弱的；这也解释了「四源全命中」只有 161 的原因。

## 3. 主结果（论文口径六指标，283 条件；GEARS 为 276 条件）

| 方法 | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(均值轮廓) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE（as-deployed）** | **+0.3884** | +0.8090 | 0.5108 | 0.0645 | 0.9688 | 0.0464 | 283 |
| PIE（forced adamson anchor，诊断） | -0.5319 | +0.6580 | 1.1286 | 0.0966 | 0.9188 | 0.0464 | 283 |
| ctrl-mimic（= norman ctrl 直通，同子样本） | +0.4050 | +0.8178 | — | 0.0000 | — | — | 283 |
| linear_transfer（论文，n=283） | +0.4155 | — | — | — | — | — | 283 |
| mean_passthrough（论文，n=283） | +0.4002 | — | — | — | — | — | 283 |
| random permutation（论文，n=283） | +0.2993 | — | — | — | — | — | 283 |
| GEARS（as-deployed，本机复算） | -0.3070 | +0.6747 | 0.9607 | 0.0877 | 0.9218 | — | 276 |
| GEARS（同锚：delta 挂 norman ctrl） | +0.4249 | +0.8066 | 0.5077 | 0.0699 | 0.9748 | — | 276 |

### 3.1 拆开单基因与双基因条件

| 子集 | n | PIE as-deployed R²(DE) | PIE forced R²(DE) | ctrl-mimic |
|---|---|---|---|---|
| 单基因（GENE+ctrl / ctrl+GENE） | 152 | +0.5175 | -0.6516 | +0.5520 |
| 双基因（GENE+GENE） | 131 | +0.2386 | -0.3930 | +0.2344 |

## 4. 与 GEARS 的直接对比（读法 B 细节）

| 对照 | PIE | GEARS | Δ(PIE−GEARS) |
|---|---|---|---|
| as-deployed（同 276 条件） | +0.3870 | -0.3070 | +0.6940 |
| same-anchor（都挂 norman ctrl） | +0.3870 | +0.4249 | -0.0379 |
| forced-adamson-anchor | -0.5594 | -0.3070 | -0.2524 |

GEARS 反向可行条件 276/283（扰基因需在模型基因表内；不可行 7 个）。同锚 Jaccard：PIE 0.0611 vs GEARS 0.0699；cos(delta)：PIE 0.0949 vs GEARS 0.1404。

## 5. 判定与解释

**未打破**。判定规则（先声明）：以 as-deployed R²(DE) 为准：>0 且高于三条基线最高者 → 打破；>0 且 ≥ control 直通 → 部分；其余（≤0 或低于 control 直通）→ 未打破。

1. **as-deployed 的差距**：PIE +0.3870（n=276）vs GEARS -0.3070，差 +0.6940。这段差距来自 PIE 的输出约定（ctrl + delta），不是扰动效应预测得更准。
2. **同锚**：PIE +0.3870 vs GEARS +0.4249，差 -0.0379。两者打平（|Δ|<0.05 视为打平）。
3. **强制锚**：把 PIE 也锚回训练侧（adamson），R²(DE) 从 +0.3870 掉到 -0.5594，与 GEARS 的绝对口径同量级。
4. **与基线**：control 直通同子样本 +0.4050；论文三基线 linear +0.4155 / mean +0.4002 / random +0.2993。PIE as-deployed +0.3884 低于 control 直通。

## 6. 限制

1. 训练侧只有 adamson 的 54 个扰动（T3-s149 train），远少于正向训练侧的 norman；PIE 的 evidence 供体池因此小一个量级，这既是数据事实也是本读数的边界。
2. norman 283 个条件 collapse 后只有 236 个唯一扰动键，47 组顺序变体共享预测（§1.2）。
3. 单训练种子（149）；PIE 侧没有 seed 方差。
4. GEARS 反向用的是存档的 adamson T3-s149 模型（与 PIE 同一训练扰动集），不是 T2 专用重训；这与正向报告用存档 norman 模型的做法一致。
5. 判定只覆盖「三段式是否在反向重现」，不覆盖知识源在其他设置下的作用。
6. 本次训练被环境中断过两次：3 次显卡驱动重置（nvlddmkm 事件 153）与 1 次 DataLoader worker被系统内存耗尽杀死（同机另有 CellGemma 大模型任务占用 GPU/RAM）。最终数字来自 `resume=true` 从 step 1250 续跑到 2,000 步（分段：48.8 min 到 ~step 1,419 + 26.1 min 续跑）；Lightning 恢复了优化器/调度器状态，但 dataloader 不可恢复（官方 warning），严格讲这不是一次不间断的 2,000 步 run。

## 7. 复现入口

```
python code/s25_build_adamson2norman.py          # norman 236 键标签 + splits_t2rev
pie prep dataset=replogle label_format=table name=norman_t2rev ...  # -> pie_data/norman_t2rev/preprocessed
python code/s26_rev_eval.py --mode baselines-check  # 基线逐位对账
pie train experiment=norman2adamson experiment_name=adamson2norman_pie ...  # 2000 步
pie infer experiment_name=adamson2norman_pie ckpt=last ...   # 主表；ckpt=best_auprc 为诊断
python code/s26_rev_eval.py --mode pie --pred runs/adamson2norman_pie/infer/test_pred_last.parquet --tag t2rev_last
python code/s27_gears_rev.py                    # GEARS 反向预测
python code/s26_rev_eval.py --mode gears --npz data/rev_gears_pred_common.npz
python code/s28_coverage_rev.py --src pie_data/sources_t2 --tag t2rev
python code/s29_make_rev_report.py
```
