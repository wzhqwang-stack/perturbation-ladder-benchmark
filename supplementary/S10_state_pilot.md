# STATE 三 seed 结果（norman T3-simulation s149 划分，2000 步）

- 模型：arc-state 0.11.1 `state tx`，8 层 Llama-bidirectional，hidden 768，cell_set_len 256，batch 4（1,024 细胞/步），lr 1e-4，energy loss，2000 步
- 随机种子：149 那次实际用默认 `training.train_seed=42`（`149` 是划分/评测抽样种子）；150/151 用 hydra override `training.train_seed=150/151`。TOML / 数据 / 超参 / 步数完全相同
- 评测：论文口径（control 子样本 n=2000、condition 细胞 ≤500、rng(149)、top-20 DE 由 |均值差|、Jaccard@20 在 delta 空间），116 个 test 条件

| 指标 | train_seed=42（默认） | 150 | 151 | mean ± sd (ddof=1) | 种子间极差 |
|---|---|---|---|---|---|
| R²(DE) | 0.2807 | 0.2510 | 0.2245 | 0.2521 ± 0.0281 | 0.0562 |
| Pearson(DE) | 0.7792 | 0.7839 | 0.7768 | 0.7800 ± 0.0036 | 0.0071 |
| Jaccard@20 | 0.1468 | 0.1928 | 0.1444 | 0.1613 ± 0.0273 | 0.0484 |
| cosine(mean profile) | 0.9847 | 0.9845 | 0.9834 | 0.9842 ± 0.0007 | 0.0013 |
| R²(DE) ctrl-mimic 基线 | 0.1656 | 0.1656 | 0.1656 | 0.1656 ± 0.0000 | 0.0000 |
| Pearson(DE) ctrl-mimic 基线 | 0.7431 | 0.7431 | 0.7431 | 0.7431 ± 0.0000 | 0.0000 |

## 备注

- R²(DE) 三 seed：0.2807、0.2510、0.2245，mean±sd = 0.2521 ± 0.0281，极差 0.0562（0.2245–0.2807）
- GEARS 同划分单 seed（n≤1000 口径）= 0.5932；GEARS 论文三 seed = 0.667 ± 0.091。
- 逐条件结果见 `state_per_condition_s{seed}.csv`；单 seed 明细见 `state_seed{seed}_metrics.json`。