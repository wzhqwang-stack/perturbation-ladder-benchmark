# Table S10. STATE three-seed results (norman T3-simulation s149 split, 2000 steps)

## S10.1 norman main table

- Model: arc-state 0.11.1 `state tx`, 8-layer Llama-bidirectional, hidden 768, cell_set_len 256, batch 4 (1,024 cells per step), lr 1e-4, energy loss, 2000 steps
- Seeds: the seed-149 run actually used the default `training.train_seed=42` (`149` is the split/evaluation sampling seed); 150/151 used the hydra override `training.train_seed=150/151`. TOML / data / hyperparameters / step count are exactly the same
- Evaluation: the paper's protocol (control subsample n=2000, condition cells ≤500, rng(149), top-20 DE by |mean difference|, Jaccard@20 in delta space), 116 test conditions

| Metric | train_seed=42 (default) | 150 | 151 | mean ± sd (ddof=1) | Range across seeds |
|---|---|---|---|---|---|
| R²(DE) | 0.2807 | 0.2510 | 0.2245 | 0.2521 ± 0.0281 | 0.0562 |
| Pearson(DE) | 0.7792 | 0.7839 | 0.7768 | 0.7800 ± 0.0036 | 0.0071 |
| Jaccard@20 | 0.1468 | 0.1928 | 0.1444 | 0.1613 ± 0.0273 | 0.0484 |
| cosine(mean profile) | 0.9847 | 0.9845 | 0.9834 | 0.9842 ± 0.0007 | 0.0013 |
| R²(DE) ctrl-mimic baseline | 0.1656 | 0.1656 | 0.1656 | 0.1656 ± 0.0000 | 0.0000 |
| Pearson(DE) ctrl-mimic baseline | 0.7431 | 0.7431 | 0.7431 | 0.7431 ± 0.0000 | 0.0000 |

## Notes

- R²(DE) across the three seeds: 0.2807, 0.2510, 0.2245; mean±sd = 0.2521 ± 0.0281, range 0.0562 (0.2245–0.2807)
- GEARS on the same split, single-seed: paper ruler cap500 = **0.5911** (the value used in main text §3.2); secondary protocol n≤1000 = 0.5932; the GEARS paper's three seeds = 0.667 ± 0.091.
- Per-condition results in `state_per_condition_s{seed}.csv`; single-seed details in `state_seed{seed}_metrics.json`.
- **Magnitude diagnostics (cited in main text §3.2)**: ‖Δpred‖/‖Δtrue‖ STATE = **0.544**, GEARS = **1.051**; all-gene delta cosine STATE 0.402, GEARS 0.515 (s149, 116 conditions; source `数据与结果/state_delta_diagnostics.json`).

## S10.2 Third dataset: replogle-RPE1 (single seed s149, 2,000 steps; three seeds in S10.2b)

RPE1 is GEARS' weakest of the four (three seeds 0.530±0.044), and therefore the best place to see whether STATE's relative position flips.

| Metric (384 test conditions, condition cells ≤500) | STATE (2,000 steps) | GEARS (same split, same seed, same implementation) |
|---|---|---|
| R²(DE) | **0.4254** | **0.4964** |
| Pearson(DE) | 0.8061 | 0.8456 |
| Jaccard@20 | **0.2544** | 0.2462 |
| cosine (mean profile) | 0.9822 | n/a |
| ctrl-mimic floor | **−0.1305** | same |

- Per condition: GEARS better on 243/384 conditions, STATE better on 141; median difference −0.0392; correlation of per-condition R² 0.957.
- Relative to the floor: STATE +0.556, GEARS +0.627. (This table is single seed s149; the main-text §3.2 values, R² 0.441±0.013 and three-seed mean Pearson/Jaccard 0.810/0.259, are in S10.2b; for the same-split single-seed comparison use this table's 0.806/0.254 vs 0.846/0.246.)
- **Training history (both incidents recorded)**: the first run was terminated by the 9,000 s watchdog at logged step 1,499; the last checkpoint written was step 1,400, evaluating to R² 0.3634; after resuming to 2,000 steps the value is **0.4254** (+0.062). The resumed run initially failed silently: the root cause was the torch ≥2.6 default `weights_only=True`, which stopped Lightning from deserializing a checkpoint containing `numpy._core.multiarray.scalar`; fixed with `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` (not a GPU-memory issue).
- Per-condition tables: `state_rpe1_per_condition_step2000.csv`, `state_vs_gears_rpe1_per_condition_step2000.csv`; summary: `state_rpe1_results.json` (includes `step_history`).

## S10.3 Second dataset: adamson (single seed s149, 2,000 steps; three seeds in S10.3b)

The adamson T3-simulation evaluation set has only **21 test conditions** on this contract; with so few conditions, each one carries heavy weight, which limits how strong a conclusion this panel can support.

| Metric (21 test conditions, condition cells ≤500) | STATE | GEARS |
|---|---|---|
| R²(DE) | **0.6768 ± 0.4783** | **0.6915** (committed); recomputed under the same protocol **0.6874** |
| Pearson(DE) | 0.9067 | 0.9060 |
| Jaccard@20 | 0.3012 | 0.3486 |
| cosine (mean profile) | 0.9928 | n/a |
| ctrl-mimic floor | **0.3143 ± 0.6209** | same |

- Per condition: vs committed **10 wins and 11 losses** (median difference −0.0010, per-condition R² correlation 0.982), Wilcoxon p = 1.00, paired t p = 0.47, **not significant**. (This row is the single-seed vs committed protocol; the three-seed recheck protocol is in S10.3b: 8 wins and 13 losses, paired t p = 0.70, which main text §3.2 cites.)
- Protocol difference: the 0.004 between 0.6915 and the same-protocol recomputation 0.6874 comes from the GEARS committed table's own protocol; once aligned, Δ = −0.0105.
- The contract measures 68,603 × 5,060 (gene dimension 5,060, not 5,000), with `cell_type` original value `K562(?)`; GEARS committed is also computed on this same 5,060-dimension panel, so the comparison is self-consistent.
- Peak training memory pushed the whole GPU to 15.4 GB (a CellGemma job holding another 11.5 GB); no OOM; step throughput was squeezed, but the numeric protocol was unaffected.
- Per-condition tables: `state_adamson_per_condition_step2000_cap500.csv`, `state_vs_gears_adamson_per_condition_step2000.csv`; summary: `state_adamson_results.json`.

## S10.4 What the three panels jointly show

| Dataset | GEARS three seeds | STATE | Difference | Evaluation conditions |
|---|---|---|---|---|
| norman | 0.667±0.091 (same-split single-seed cap500 0.591) | 0.252±0.028 (three seeds) | −0.34 | hundreds |
| replogle-RPE1 | 0.530±0.044 (same split, same seed 0.496) | 0.441±0.013 (three seeds) | -0.055 | 384 |
| adamson | 0.718±0.037 | 0.704±0.027 (three seeds, 2,000 steps each) | -0.015 (n.s.) | **21** |

On the two datasets where GEARS is weakest (RPE1, adamson), STATE compresses the gap to −0.055 and −0.015; on norman the gap is largest. (−0.133 was the old value from the step1400 run cut off by the watchdog, superseded by −0.055 after the resumed run; see the S10.2 training history.) This ordering is consistent with the interpretation that STATE severely underestimates magnitudes and combinatorial conditions are harder, but it remains limited in three respects: all four datasets are now three-seed, adamson's 21 conditions cannot support a significance claim, and none of the three comparisons is compute-matched.

### S10.3b adamson three seeds

| train seed | R²(DE) | Pearson | Jaccard@20 | Conditions |
|---|---|---|---|---|
| 149 | 0.6768 | 0.9067 | 0.3012 | 21 |
| 150 | 0.7309 | 0.9117 | 0.1865 | 21 |
| 151 | 0.7033 | 0.9073 | 0.2609 | 21 |
| **mean ± sd** | **0.7037 ± 0.0270** | n/a | n/a | n/a |

- The difference to the GEARS three seeds (0.6915/0.7606/0.7025, 0.7182±0.0369) is **-0.0145**, and the two intervals overlap substantially.
- Every seed ran the full 2,000 steps; the jitter (0.0540) is of the same order as GEARS' own jitter (0.0691), so the earlier single-seed −0.0147 falls within the noise and cannot serve as evidence that "STATE is slightly worse".
- **Paired test (vs the per-condition R² of GEARS s149)**: mean difference +0.0122, median difference −0.0073, **8 wins and 13 losses**, bootstrap 95% CI **[−0.031, +0.081]**, paired t p = 0.70 (independently recomputable from the three per-condition tables shipped in the package, `state_adamson_per_condition_step2000_cap500.csv` and `state_vs_gears_adamson_per_condition_step2000*.csv`; the 2026-12-22 review recomputed and matched) → the comparison is inconclusive (the earlier single-seed −0.0147 should be treated as noise).
- All three seeds' checkpoints have global_step **2000** (the 1999 in metrics.csv is the logged step, not the training step; this is a pitfall we hit before).
- There are still only **21 evaluable conditions**, and the uncertainty from having so few stands on its own; this panel therefore serves only as corroborating evidence of "no disadvantage".

## S10.5 Fourth dataset: replogle-K562 (single seed s149, 2,000 steps; three seeds in S10.5b)

| Metric (272 test conditions, cap500) | STATE | ctrl-mimic | GEARS (same split, same seed) |
|---|---|---|---|
| R²(DE) | **0.5844 ± 0.4644** | 0.4733 ± 0.5273 | **0.6590** |
| Pearson(DE) | 0.8654 | 0.8419 | 0.8907 |
| Jaccard@20 | 0.0718 | n/a | 0.1235 |
| MSE(DE) | 0.2526 | n/a | n/a |
| cosine (mean profile) | 0.9909 | n/a | n/a |

- Per condition: STATE wins 97 / loses 175, Δmean R² = −0.0746. For GEARS, the committed value and the same-cell recomputation are both 0.6590 (protocols agree).
- **Delta-space diagnostics**: predicted magnitude / true magnitude = **0.255** (median 0.257, p10–p90 0.091–0.412), mean cos(Δ) **0.031**, i.e. almost no directional agreement, consistent with the "systematic magnitude underestimation" conclusion on norman.
- **Significance**: per-condition paired t = −6.35 (p = 9.3e-10), median difference −0.024; this gap is real, not the 21-condition kind of noise. The GEARS three-seed mean is 0.6829±0.0274, with STATE 0.0985 lower.
- **Floor**: STATE clears the ctrl-mimic floor by only **+0.111** (GEARS by +0.186), the weakest STATE-vs-floor margin among the four panels.
- **Conjectured cause (unverified)**: K562 has 1,092 perturbations, so at 2,000 steps each perturbation receives only about **7 exposures** (adamson about 92); STATE is therefore more likely **undertrained** than architecturally mismatched on this dataset. Confirming this would require ≥1 order of magnitude more training steps, which was not done in this round.
- Training ran the full 2,000 steps (23.2 min); 48,864 cells predicted; single seed.
- Outputs: `state_k562_results.json`, `state_k562_metrics_step2000.md`, `state_k562_analysis.json` (controls stratified by cell count), `state_k562_delta.json` (per-condition magnitude ratios and cosines).

### S10.2b RPE1 three seeds

| train seed | R²(DE) | Pearson | Conditions |
|---|---|---|---|
| 149 | 0.4254 | 0.8061 | 384 |
| 150 | 0.4506 | 0.8091 | 384 |
| 151 | 0.4456 | 0.8163 | 384 |
| **mean ± sd** | **0.4406 ± 0.0133** | 0.8105 | 384 |

- The split is **fixed at s149** across the three seeds (only the training seed varies), so the sd of 0.0133 here is **pure training stochasticity**.
- The GEARS three seeds (0.530±0.044) run on `split_T3-simulation_s149/s150/s151` respectively, and **the condition sets of s150/s151 overlap s149's by only 117**, so GEARS' 0.044 contains **split variance** and cannot be compared directly with STATE's 0.0133 as if the two were the same kind of "seed variance". The comparable same-split same-seed number is GEARS s149's **0.496** (committed 0.4956 vs the cap500 same-cell recomputation 0.4964, a gap of 0.0008; both round to 0.496), and the STATE three-seed mean differs from it by **-0.0550**.
- Training time: s150 194 min, s151 189 min (a CellGemma job holding 11–13 GB of GPU memory throughout).

### S10.5b K562 three seeds

| train seed | R²(DE) | Actual steps |
|---|---|---|
| 149 | 0.5844 | 2000 |
| 150 | 0.5573 | 2000 |
| 151 | 0.5722 | 2000 |
| **mean ± sd** | **0.5713 ± 0.0135** | n/a |

- Split fixed at s149, only the training seed varies; the sd is pure training stochasticity.
- Against same-split GEARS **0.6590** the difference is **-0.0877**; against the GEARS three-seed mean 0.6829±0.0274 it is -0.1116.
- All three checkpoints are at `global_step=2000` with epoch 10; an independent recomputation from the per-condition CSVs matches the metrics JSON.
- Floor 0.4733 → the STATE three-seed mean clears it by +0.098, still the weakest relative to the floor among the four panels.

## S10.6 Can Arc's released checkpoints answer "compute or architecture"

**Conclusion: no.** The released weights are transfer models **fine-tuned per dataset with closed vocabularies**, not a general-purpose foundation model.

| Check | Result |
|---|---|
| Repository composition | 6 HF repositories = 36 canonical models (dataset × input representation × fewshot/zeroshot), not 6 general-purpose models |
| Perturbation vocabulary | `ST-HVG-Replogle`: 2,024 gene symbols; Tahoe is 1,138 drug × dose pairs; Parse is 91 cytokines |
| Output space | 2,000 HVGs (`X_hvg`) or a 2,058-dimensional latent (`X_state`) |
| Is norman in the training set | **No** (the 171-row benchmark contains only Parse/Replogle/Tahoe) |
| Residual risk | the Replogle training cell lines include **K562** (norman is K562), and Replogle is CRISPRi while norman is CRISPRa, so same-gene effects may reverse direction |

**The only mechanically executable subset (410 genes × 9 conditions)**: Arc pretrained 0.172 vs our 2k-step **0.874** vs GEARS 0.956 vs ctrl-mimic 0.784. The pretrained model falls below the floor on this mismatched subset, so **this number must not be read as a full-budget score**: it neither supports the "insufficient compute" explanation nor substitutes for a proper experiment.

The paper therefore keeps its original restrained phrasing: the pilot delimits neither the architecture nor the ladder. A genuine verdict has only two routes: (a) retrain with the original recipe (compute required), (b) obtain Arc weights trained on norman-like data (none exist). Outputs: `STATE_pretrained_ckpt_report.md`, `pretrained_ckpt_audit.json`.

## S10.7 Budget-extension curve: 2,000 → 20,000 steps (tenfold compute)

Single seed (42), single split (s149), same evaluation frame, 116 test conditions. Training resumed from the 3,000-step checkpoint to 20,000 steps (17,000 additional steps, wall-clock 8.41 h, 1.78 s/step), with a snapshot and an evaluation every 2,000 steps.

| global_step | R²(DE) | Pearson | Jaccard@20 |
|---|---|---|---|
| 2,000 | 0.2807 | 0.7792 | 0.1468 |
| 3,000 | 0.2107 | 0.7842 | 0.2177 |
| 4,000 | 0.2121 | 0.7749 | 0.1722 |
| 6,000 | 0.1703 | 0.7545 | 0.0869 |
| 8,000 | 0.3050 | 0.7892 | 0.1483 |
| 10,000 | 0.1991 | 0.7740 | 0.1310 |
| 12,000 | 0.2724 | 0.7871 | 0.1306 |
| 14,000 | 0.2713 | 0.7811 | 0.1032 |
| 16,000 | 0.2532 | 0.7878 | 0.1918 |
| 18,000 | 0.1999 | 0.7723 | 0.1262 |
| 20,000 | 0.0574 | 0.7532 | 0.1408 |

- ctrl-mimic floor **0.1656**; GEARS same split **0.5911**.
- **Statistics**: the paired 4k→20k endpoint difference is **−0.155** (t = −5.14, 95% CI [−0.215, −0.098]); no upward trend after 4k (OLS −0.0047 per 1k steps, t = −0.98; Spearman ρ = −0.20, p = 0.61); the 8k peak of 0.305 does not differ significantly from the 2,000-step 0.281 (t = +0.99); the 16k→20k collapse is −0.196 (t = −6.63); the endpoint 0.057 **falls below the floor**.
- **Verdict (at single-seed time)**: on this seed the curve keeps declining; **after the three-seed recheck this was revised to "no seed rises significantly"**, and the collapse reproduces only at seed 42 (details in S10.8).
- **Attribution**: the late-stage collapse is consistent with the never-decaying lr 1e-4 and the excessive run length; **we do not read it as "more budget is harmful"**. The defensible claim is the weaker one: even taking the optimum of the whole sweep (8k, 0.305), the gap to GEARS is still 0.286, and no point significantly exceeds the 2,000-step value.
- **val_loss cannot serve as a selection criterion (quantified)**: over the 11 points, the Pearson r between val_loss and R²(DE) is **−0.42** (p = 0.19) and Spearman ρ = −0.21 (p = 0.54); the quadratic-fit vertex falls between ~3.5k and 7.4k steps and is not significant. **Selecting by val_loss would pick step 3000 (R² 0.2107), selecting by R² picks step 8000 (R² 0.3050); the former forfeits 0.094 of R²**. The 12k point, with val_loss 0.82 yet R² 0.272, shows the same phenomenon. Outputs: `val_loss_vs_r2_analysis.md` / `.json`.
- **Unverified**: single seed, single split; the lr-schedule control and the 20k recheck of seeds 150/151 **have been completed by S10.8** (one 20k cosine-annealing run + the three-seed 27-point grid): the collapse belongs to that run's instability rather than to the budget itself, and no seed rises significantly.

### S10.7b Evaluation noise: σ_eval is not constant

Repeated inference on the same checkpoint (controls resampled each time) does not give identical evaluation results:

| ckpt | Repeats | Per-repeat R²(DE) | mean ± sd | Range |
|---|---|---|---|---|
| step 8,000 (peak) | 3 | 0.3072 / 0.3053 / 0.3068 | **0.3065 ± 0.0010** | 0.0019 |
| step 20,000 (endpoint) | 5 | 0.0809 / 0.0840 / 0.0681 / 0.0725 / 0.1048 | **0.0821 ± 0.0142** | 0.0367 |

- **σ_eval varies with model state**: 0.0010 at the peak vs 0.0142 at the collapsed endpoint, **a 14-fold difference** (CV 0.3% vs 17.3%). The pooled estimate is σ_eval = **0.0116** (df = 6, 95% CI 0.0075–0.0256).
- **The 0.0574 for step 20,000 in the curve table is a single draw** and does not reproduce; the mean of the five repeats is **0.0821**. The main text cites the mean.
- **The 4k→20k −0.1547 is 13.3× σ_eval** (10.9× with the local 20k σ), so the "no rise with budget" verdict does not depend on evaluation noise.
- Methodological implication: single-point comparisons near the collapsed endpoint require repeated inference; near the peak a single point is quite stable (σ 0.001).

## S10.8 Three-seed recheck and lr control: revising the S10.7 verdict

The previous subsection is the single-seed (42) curve. After seeds 150/151 were additionally run to 20,000 steps, and seed 42 was retrained with cosine annealing, the conclusion needs to be narrowed.

### Three seeds × 9 step counts (27 points)

| step | seed 42 | seed 150 | seed 151 | mean ± sd |
|---|---|---|---|---|
| 4,000 | 0.2121 | 0.1219 | 0.0020 | 0.112 ± 0.105 |
| 6,000 | 0.1703 | 0.2015 | 0.2562 | 0.209 ± 0.043 |
| 8,000 | **0.3050** | **0.3169** | 0.1568 | 0.260 ± 0.089 |
| 10,000 | 0.1991 | 0.2490 | 0.2838 | 0.244 ± 0.043 |
| 12,000 | 0.2724 | 0.2939 | 0.1925 | 0.253 ± 0.053 |
| 14,000 | 0.2713 | 0.2508 | 0.2816 | **0.268 ± 0.016** |
| 16,000 | 0.2532 | 0.2670 | 0.2547 | 0.258 ± 0.008 |
| 18,000 | 0.1999 | 0.2440 | 0.2539 | 0.233 ± 0.029 |
| 20,000 | 0.0574 | **0.3219** | 0.2116 | 0.197 ± 0.133 |

- **OLS slope per seed (per 1,000 steps)**: 42 −0.005 (t = −0.98, p = 0.36); 150 +0.007 (t = +2.05, p = 0.080); 151 +0.009 (t = +1.64, p = 0.145). **None is significantly positive** (α = 0.05).
- **The best of the 27 points is 0.3219** (seed 150 @ 20k; runner-up 0.3169 = seed 150 @ 8k), **0.269** below the same-split GEARS 0.5911. (Correction from the 2026-12-22 recheck: an earlier pass mistakenly took the 8k point as best; all 27 points use the same np-seed=149 protocol and are directly comparable.)
- **The seed-42 collapse at 20k is a one-off**: seed 150 = 0.322 and seed 151 = 0.212, neither reproducing a collapse on the 0.05 scale.

### Cosine-annealing control (seed 42, 20,000 steps from scratch)

| step | Cosine R²(DE) | Constant lr (seed 42) | Difference | lr at that step |
|---|---|---|---|---|
| 4,000 | 0.2823 | 0.2121 | +0.070 | 9.0e-5 |
| 6,000 | 0.3070 | 0.1703 | +0.137 | 7.9e-5 |
| 8,000 | 0.2320 | 0.3050 | −0.073 | 6.5e-5 |
| 20,000 | **0.2374** | 0.0574 (single draw) / 0.0977 (fixed protocol) | +0.140 | decayed to ~0 |

- **Cosine annealing does not rescue 20k to 0.5+**; it only returns to 0.237, still inside the 0.17–0.31 band where the constant-lr run sat before its collapse → **lr does not explain the "no rise", only that extreme low point**.
- The lr does decay (9.0e-5 → 7.9e-5 → 6.5e-5 → ~0); the schedule was verified in effect.

### Defensible conclusions after the rewrite

1. **The 10× budget brings no significant gain**: no seed has a significantly positive slope; the best of the 27 points is 0.322, still 0.269 short of GEARS.
2. **"More budget is harmful" does not hold**: only seed 42 collapsed once under constant lr, the other two seeds did not, and cosine annealing lifts it only to 0.237. The manuscript therefore no longer says declining but says never approaches GEARS.
3. **Unverified**: budgets beyond 30k, warmup, and other lr values; "cosine merely delays the collapse" also cannot be excluded.
