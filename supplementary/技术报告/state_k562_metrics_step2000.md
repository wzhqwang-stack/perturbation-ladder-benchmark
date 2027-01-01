# STATE replogle_k562_essential T3-simulation s149 论文口径结果（2000 步）

- 引擎：arc-state 0.11.1 / `state tx`（2000 步，48864 预测细胞）
- 划分：T3-simulation s149（test 272 条件 / val 82 条件）

| 指标 | STATE cap500 | ctrl-mimic | GEARS committed | GEARS 同细胞复算 |
|---|---|---|---|---|
| R²(DE) | 0.5844 ± 0.4644 | 0.4733 ± 0.5273 | 0.6590 | 0.6590 |
| Pearson(DE) | 0.8654 ± 0.1450 | 0.8419 ± 0.1600 | 0.8907 | 0.8907 |
| Jaccard@20 | 0.0718 ± 0.0627 | — | 0.1235 | 0.1235 |
| MSE(DE) | 0.2526 ± 0.2446 | — | — | — |
| cosine | 0.9909 ± 0.0058 | — | — | — |

cap=all 版（真值不限 500）：R²(DE) 0.5844 ± 0.4644，Pearson 0.8654 ± 0.1450

## 逐条件胜负

- vs GEARS committed（cap500 口径）：STATE 胜 97 / 负 175，Δmean R² = -0.0746
- vs GEARS committed（capall 口径）：STATE 胜 97 / 负 175，Δmean R² = -0.0746