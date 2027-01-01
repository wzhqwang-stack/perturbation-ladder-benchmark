# Table S11. PIE training-seed robustness: three seeds × two spaces, R²(DE)

> **Script path note**: `code/...` in this table refers to the research-period standalone workspaces `_pie_ladder/code/` or `_state_ladder/code/` (see `PILOT_SCRIPTS_NOTE.md`), not the repository-root `scripts/`; the frozen artifacts are archived and can be re-checked without re-running.

Fixed settings: evidence/sampling seed = 149, max_steps = 2000, batch 16, bf16, the same preprocessed data and knowledge sources, the same test split (116 conditions), the same evaluation implementation (`code/s08_pie_eval.py` + `code/s11_delta_r2.py`). The only variable is the top-level training seed.

## Results for the three seeds (cap500, per-condition average over the 116 conditions)

| train seed | absolute R²(DE) | delta-space R²(DE) | Pearson(DE) | Jaccard@20 | best step | training wall-clock (min) |
|---|---|---|---|---|---|---|
| 149 | 0.6706 | 0.2630 | 0.8744 | 0.2282 | 1250 | 93.1 |
| 150 | 0.6387 | 0.1408 | 0.8645 | 0.2089 | 1250 | 45.4 |
| 151 | 0.6795 | 0.1926 | 0.8764 | 0.2516 | 1500 | 42.9 |
| **mean±s.d. (ddof=1)** | **0.6629 ± 0.0214** | **0.1988 ± 0.0613** | 0.8717 ± 0.0064 | 0.2296 ± 0.0214 | – | – |

## Breakdown by condition type (cap500, paired within the same 116 conditions; cited in main text §3.9)

| Condition type | n | PIE R²(DE) | GEARS R²(DE) | Δ(PIE−GEARS) |
|---|---|---|---|---|
| Single-gene | 35 | 0.7480 | 0.5617 | +0.1864 |
| Two-gene combo | 81 | 0.6371 | 0.6038 | +0.0333 |

- Per-condition PIE wins **48/116**; per-condition R² correlation 0.559.
- Protocol verification: the 35/81 weighted means are PIE 0.6706 / GEARS 0.5911, matching the cap500 main values of this table digit-for-digit (source: `vs_gears.single/combo/all` in `_pie_ladder/pie_results.json`; an earlier execution record mislabeled it cap1000, and the weighted verification is authoritative).

## The two verdicts

- Whether delta-space R²(DE) is < GEARS's 0.3117 for all 3 seeds: **Yes** (0.2630, 0.1408, 0.1926)
- Whether absolute R²(DE) is > GEARS's 0.5911 for all 3 seeds: **Yes** (0.6706, 0.6387, 0.6795)

## Sensitivity to last.ckpt (step 2000)

| train seed | absolute R²(DE) | delta-space R²(DE) | Pearson(DE) | Jaccard@20 |
|---|---|---|---|---|
| 149 | 0.6521 | 0.1885 | 0.8661 | 0.2470 |
| 150 | 0.6537 | 0.1727 | 0.8704 | 0.2596 |
| 151 | 0.6569 | 0.2549 | 0.8680 | 0.2579 |

Under last.ckpt, delta is < 0.3117 for all: **Yes**; absolute is > 0.5911 for all: **Yes**.

## Evaluation self-check (GEARS recomputation)

- cap1000 = 0.593154 (target 0.5932), cap500 = 0.591099 (target 0.5911); against the submitted per_condition_gears.csv, per-condition max|ΔR²| = 0.0e+00 (n=116)

## Protocol notes

- The delta-space R² removes the control-baseline giveaway: `true_delta = true_mean − ctrl_sub_mean`, `pred_delta = pred_mean − ctrl_sub_mean`, same DE gene set, same ctrl subsample (2000 drawn by rng149).
- PIE's pred_mean = ctrl_mean (all 7,353 ctrl cells) + delta_p_pred; GEARS's pred_mean is the mean taken from preds.pkl.

## Training execution and seed semantics (required reading)

- **train seed 149 (first round)**: the `seed: 42` written in `runs/norman_pie_s149/config.yaml` is the overwrite from the OOM-resume run; the first line of the original training log `logs/train_s149.log` reads `Seed set to 149` (resume=False), and the embedded config of `best_auprc.ckpt` is `seed: 149`. The best weights at step 1250 were produced during the seed-149 phase (the tail from step 1750→2000 was completed by the seed 42 resume, later than the best checkpoint).
- **train seed 150**: the first attempt (`num_workers=2`) crashed after step 250 because the dataloader workers exhausted host memory (`logs/train_s150_attempt1_crash.log`, OpenBLAS allocation failed); the run was resumed from `last.ckpt` with `resume=true` to step 2000, with `data.num_workers` lowered to 0 for the resumed segment (a resource-only parameter; sampling order is determined by the (seed, epoch) of BlendedDistributedSampler and is independent of the worker count).
- **train seed 151**: finished in one run, with `data.num_workers=0`.
- The embedded configs of the best ckpt of all three runs were verified as `evidence.seed: 149`, `max_steps: 2000`, `val_every_n_steps: 250`, `batch_size: 16`.
- Training wall-clock: 149 = 81.7 min (first round, crashed) + 0.1 + 11.3 (resume); 150 = 7.9 + 37.5 (resume); 151 = 42.9.
- Hardware: RTX 5060 Ti 16 GB, executed serially; during this period another batch job on the same machine occupied the GPU for about 2 hours (20:34–22:30), causing queuing waits; the runs were not parallelized.

## S11.5 T1 cross-cell-line (Replogle K562→RPE1, seed 149, single-seed)

**Evaluation self-check**: recomputing the six submitted GEARS T1 runs with the same implementation (K→R: s149 with 330 conditions, s150/s151 with 843 each; R→K: 843 each) gives per-condition **max|ΔR²| = 0.0e+00**; the three-seed means are K→R −0.1816±0.0333 and R→K −0.0611±0.0410, matching the paper's −0.182/−0.061. The recomputation had to align three things: GEARS predictions live on the **source-line** gene axis, the rng uses **that run's seed**, and the true means are accumulated in float32.

| Method | K562→RPE1 | RPE1→K562 |
|---|---|---|
| permutation (oracle-level) | 0.481±0.006 | 0.637±0.010 |
| **PIE (seed 149, last)** | **+0.197** (s.d. across conditions 0.664) | not trained |
| CPA | 0.033±0.279 | 0.226±0.050 |
| scGen | −0.006±0.084 | 0.005±0.048 |
| GEARS | −0.182±0.033 | −0.061±0.041 |
| control passthrough | −0.180±0.034 (measured this round −0.175) | 0.607±0.001 |

- Protocol: 848 shared conditions, 2,832 shared genes, per-condition true mean vs predicted mean, top-20 DE selected by |mean difference|, control subsample n=2,000 (rng 149), ≤500 cells per condition, centered R².
- PIE details (last): R²(DE) +0.1971, median +0.364, Pearson 0.8060, MSE 0.628, Jaccard@20 0.0892, delta-space R² −2.2107, cos(delta) 0.3674, delta magnitude ratio 0.59, beats ctrl passthrough in 93.0% of conditions; best ckpt gives +0.1987 (94.9%).
- PIE has only the single seed 149; the ± in its row is the dispersion across the 848 conditions and cannot be directly compared with the other rows (between-seed s.d.); what can be compared is the point estimate.
- **Verdict (following the three-way reading of T2)**: as-deployed +0.197 > 0 (crosses the zero line) but below the permutation reference (0.481) → **the T1 floor is not broken**.
- The reverse direction (RPE1→K562) was not trained: the GPU was occupied by an external job (CellGemma `s43_full_gen.py`, which does not respect the lock protocol), and the remaining time was not enough to train another round of 2000 steps.

## S11.6 T1 reverse (RPE1→K562, seed 149, full 2,000 steps)

| Space | Metric | PIE (last) | Reference |
|---|---|---|---|
| **Absolute** | R²(DE) | **0.6918** | permutation 0.637±0.010; ctrl passthrough 0.607±0.001 (measured this round 0.6064); CPA 0.226±0.050; GEARS −0.061±0.041 |
| Absolute | Pearson(DE) | 0.8924 | – |
| Absolute | Jaccard@20 | 0.0620 | ctrl passthrough 0.0005 |
| Absolute | cosine (profile) | 0.9580 | – |
| **Delta** | R²(DE) | **−0.8705** | – |
| Delta | cos(Δ) | 0.2960 | – |
| Delta | magnitude ratio ‖Δpred‖/‖Δtrue‖ | 2.4275 | – |

- All 848 shared conditions are evaluable (missing 0), 2,832 shared genes, same evaluation frame as the forward direction.
- **How to read this**: in absolute space PIE is the only engine that clears the T1 permutation reference (0.692 > 0.637); but the same predictions score −0.871 in delta space and only 0.062 in Jaccard@20, meaning that what it reproduces is the target cell line's **common baseline profile** (the control alone reaches 0.606), not perturbation-specific directions. We therefore do not claim from this that T1 is solved; this is the same phenomenon quantified for T3 in §3.9: change the space and the ranking changes.
- Per-condition comparison against passthrough: **55.8% of conditions** improve in R² (the rest worsen), i.e. the advantage is concentrated in the mid-to-right tail rather than holding universally.
- Forward comparison: K→R absolute 0.1971, delta −2.2107, Jaccard 0.0892 (see S11.5).
- **Not verified**: single-seed (149), no seed variance; the two margins +0.055/+0.085 require adding s150/s151 before stability can be discussed; the alpha calibration was done only on the oracle diagnostic, not selected on a source-line holdout.

## S11.7 A second training seed for both directions (seed 150)

| Direction | s149 | s150 | two-seed mean | Reference | Conclusion |
|---|---|---|---|---|---|
| K→R (absolute R²(DE)) | 0.1971 | **0.1665** | **0.1818** (s.d. 0.0217) | permutation 0.481 | both seeds far below the reference → floor not broken |
| R→K (absolute R²(DE)) | 0.6918 | **0.7045** | **0.6982** (s.d. 0.0090) | permutation 0.637; ctrl passthrough 0.607 | **both seeds above the reference** (minimum margin +0.0548) |

- The training hyperparameters are identical item-for-item with s149 (2,000 steps, batch 4×grad-accum 4 = effective 16, bf16, same evaluation frame); **this is not the same thing as the batch 16 recorded in the T3 sections of the paper**: using batch 16 directly in T1 triggers WDDM paging (32 s/step), so T1 always uses 4×4, with the same effective batch. The scripts were saved as copies rather than editing the originals, and the seed was verified with an independent script (27 assertions, all PASS, including the in-ckpt seed/step/weight direction).
- The **R→K** "only engine above the reference" conclusion is now supported by two seeds; but **with only 2 seeds the s.d. has 1 degree of freedom and no confidence interval can be given**; s151 was not run.
- The two **K→R** seeds differ by 0.031 with the same direction (both far below 0.481), showing that "PIE crosses the zero line in the forward direction but cannot break the floor" is not a seed accident.
- Not verified: the alpha magnitude calibration was not rerun with s150; the val of the best ckpt is still the source-line holdout.
