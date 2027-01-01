# STATE · RPE1 T3-simulation 三训练 seed 报告（固定划分 s149）

> 目的：回应「单 seed 不稳」。所有 seed 共用同一划分（T3-simulation s149）、同一 TOML 数据配置、
> 同一超参（batch 4 / max_steps 2000 / cell_set_len 256 / num_workers 0 / pin_memory false），只变 `training.train_seed`。

## 1. 逐 seed 结果（论文口径，384 条件）

| train seed | 实际 global_step | 条件数 | 预测细胞数 | R²(DE) | Pearson(DE) | Jaccard@20 | 训练墙钟 |
|---|---|---|---|---|---|---|---|
| 149 | 2000 | 384 | 50982 | 0.4254 | 0.8061 | 0.2544 | — |
| 150 | 2000 | 384 | 50982 | 0.4506 | 0.8091 | 0.2554 | 194 min |
| 151 | 2000 | 384 | 50982 | 0.4456 | 0.8163 | 0.2659 | 189 min |

注：s149 为分批训练（1400 步前见 `train_rpe1_s149.log`，19:24:04→20:20:38 续跑 600 步到 2000，约 56 min），未单列整段墙钟；s150/s151 为从零到 2000 步的完整墙钟。

**三 seed 汇总（mean ± sd, ddof=1；括号内为极差）**

| 指标 | STATE 三 seed（固定划分 s149） | GEARS 三 seed（划分 s149/s150/s151） | 差（STATE − GEARS） |
|---|---|---|---|
| R²(DE) | 0.4406 ± 0.0133（0.4254–0.4506） | 0.5300 ± 0.0436（0.4956–0.5791） | -0.0894 |
| Pearson(DE) | 0.8105 ± 0.0052（0.8061–0.8163） | 0.8467 ± 0.0068（0.8408–0.8542） | -0.0362 |
| Jaccard@20 | 0.2585 ± 0.0064（0.2544–0.2659） | 0.2479 ± 0.0023（0.2463–0.2506） | +0.0106 |

逐 seed R²(DE)：s149=0.4254, s150=0.4506, s151=0.4456；sd(ddof=1)=0.0133，极差=0.0252。

## 2. GEARS 三 seed 参照（投稿包 results_runs，384 条件）

| split seed | 来源目录 | 条件数 | R²(DE) | Pearson(DE) | Jaccard@20 |
|---|---|---|---|---|---|
| 149 | `gears_replogle_rpe1_essential_T3-simulation_s149_r20261031-202846-9d6f` | 384 | 0.4956 | 0.8452 | 0.2463 |
| 150 | `gears_replogle_rpe1_essential_T3-simulation_s150_cpu20261102-210611-5811` | 384 | 0.5153 | 0.8408 | 0.2468 |
| 151 | `gears_replogle_rpe1_essential_T3-simulation_s151_cpu20261102-213906-41c9` | 384 | 0.5791 | 0.8542 | 0.2506 |

## 3. 同划分逐条件配对（STATE 各 seed vs GEARS s149 运行，384 条件）

> GEARS 的 s150/s151 跑在 split_T3-simulation_s150/s151（条件集不同），故本章统一对 GEARS s149 配对：
> 划分与 384 个 test 条件完全一致，只差模型与训练 seed。

| train seed | 配对条件数 | STATE R² | GEARS R² | Δ 均值 | Δ 中位 | STATE 更好/更差条件数 |
|---|---|---|---|---|---|---|
| 149 | 384 | 0.4254 | 0.4956 | -0.0702 | -0.0392 | 141/243 |
| 150 | 384 | 0.4506 | 0.4956 | -0.0450 | -0.0233 | 152/232 |
| 151 | 384 | 0.4456 | 0.4956 | -0.0500 | -0.0282 | 150/234 |

## 4. ctrl-mimic 地板（不随训练 seed 变，同一划分）

- R²(DE) = -0.1305；Pearson(DE) = 0.6556

## 5. 关于 GEARS 三 seed 的口径说明

- GEARS 的 s149/s150/s151 三次运行为 **不同划分**（split_T3-simulation_s149/s150/s151，每份 384 个 test 条件但条件集不同）；
- STATE 本批三 seed 固定划分 s149，只变训练 seed；两组“三 seed 方差”含义不同：GEARS 的 sd 含划分方差，STATE 的 sd 只含训练随机性（更严格）。

## 6. 产物

> 文件名里的 `t3s149` 指**划分 seed**（三个 seed 共用 s149 划分）；训练 seed 由 `_train150` / `_train151` 后缀区分，s149 无后缀。

- s149: `state_rpe1_t3s149_metrics_step2000.json` / `state_rpe1_per_condition_step2000.csv` / `state_rpe1_t3s149_pred.npz`（预测，2 GB）
- s150: `state_rpe1_t3s149_metrics_step2000_train150.json` / `state_rpe1_per_condition_step2000_train150.csv` / `state_rpe1_t3s150_pred.npz`（预测，2 GB）
- s151: `state_rpe1_t3s149_metrics_step2000_train151.json` / `state_rpe1_per_condition_step2000_train151.csv` / `state_rpe1_t3s151_pred.npz`（预测，2 GB）
- 本报告：`STATE_rpe1_three_seeds_report.md`；机读版：`state_rpe1_three_seeds.json`
