# PIE 训练种子稳健性：三 seed × 两空间 R²(DE)

固定项：evidence/sampling seed = 149、max_steps = 2000、batch 16、bf16、同一 preprocessed 数据与知识源、同一 test split（116 条件）、同一评测实现（`code/s08_pie_eval.py` + `code/s11_delta_r2.py`）。唯一变量是顶层训练 seed。

## 三 seed 结果（cap500，116 条件逐条件平均）

| train seed | R²(DE) 绝对 | delta 空间 R²(DE) | Pearson(DE) | Jaccard@20 | best step | 训练墙钟(min) |
|---|---|---|---|---|---|---|
| 149 | 0.6706 | 0.2630 | 0.8744 | 0.2282 | 1250 | 93.1 |
| 150 | 0.6387 | 0.1408 | 0.8645 | 0.2089 | 1250 | 45.4 |
| 151 | 0.6795 | 0.1926 | 0.8764 | 0.2516 | 1500 | 42.9 |
| **mean±sd (ddof=1)** | **0.6629 ± 0.0214** | **0.1988 ± 0.0613** | 0.8717 ± 0.0064 | 0.2296 ± 0.0214 | — | — |

## 两个判定

- delta 空间 R²(DE) 3 种子是否全部 < GEARS 0.3117：**是**（0.2630, 0.1408, 0.1926）
- 绝对 R²(DE) 3 种子是否全部 > GEARS 0.5911：**是**（0.6706, 0.6387, 0.6795）

## last.ckpt（step 2000）敏感性

| train seed | R²(DE) 绝对 | delta 空间 R²(DE) | Pearson(DE) | Jaccard@20 |
|---|---|---|---|---|
| 149 | 0.6521 | 0.1885 | 0.8661 | 0.2470 |
| 150 | 0.6537 | 0.1727 | 0.8704 | 0.2596 |
| 151 | 0.6569 | 0.2549 | 0.8680 | 0.2579 |

last.ckpt 下 delta 全部 < 0.3117：**是**；绝对全部 > 0.5911：**是**。

## 评测自证（GEARS 复算）

- cap1000 = 0.593154（目标 0.5932）、cap500 = 0.591099（目标 0.5911）；与已提交 per_condition_gears.csv 逐条件 max|ΔR²| = 0.0e+00（n=116）

## 口径说明

- delta 空间 R² 去掉 control 基线送分：`true_delta = true_mean − ctrl_sub_mean`、`pred_delta = pred_mean − ctrl_sub_mean`，同 DE 基因集、同 ctrl 子样本（rng149 抽 2000）。
- PIE 的 pred_mean = ctrl_mean(全 7,353 ctrl) + delta_p_pred；GEARS 的 pred_mean 取 preds.pkl 的 mean。

## 训练执行与种子语义（必读）

- **train seed 149（第一轮）**：`runs/norman_pie_s149/config.yaml` 里写的 `seed: 42` 是 OOM 续跑那次覆盖的；原始训练日志 `logs/train_s149.log` 首行 `Seed set to 149`（resume=False），且 `best_auprc.ckpt` 内嵌配置为 `seed: 149`。step 1250 的最优权重产生于 seed-149 阶段（step 1750→2000 的尾巴由 seed 42 的续跑补齐，晚于最优 checkpoint）。
- **train seed 150**：首次（`num_workers=2`）在 step 250 后因 dataloader worker 主机内存耗尽崩溃（`logs/train_s150_attempt1_crash.log`，OpenBLAS allocation failed）；用 `resume=true` 从 `last.ckpt` 续到 step 2000，续跑段 `data.num_workers` 降为 0（仅资源参数；采样顺序由 BlendedDistributedSampler 的 (seed, epoch) 决定，与 worker 数无关）。
- **train seed 151**：一次跑完，`data.num_workers=0`。
- 三个 run 的 best ckpt 内嵌配置均验证为 `evidence.seed: 149`、`max_steps: 2000`、`val_every_n_steps: 250`、`batch_size: 16`。
- 训练墙钟：149 = 81.7 min(首轮，崩溃) + 0.1 + 11.3(续跑)；150 = 7.9 + 37.5(续跑)；151 = 42.9。
- 硬件：RTX 5060 Ti 16 GB，串行执行；期间同机另一批次任务占用 GPU 约 2 小时（20:34–22:30），导致排队等待，未并行。
