# Table S7. Four-line leave-one-line-out results (638 shared conditions per fold)

Companion to Section 3.8; design, sampling and protocol alignment in Table S6. All values are reproducible from the frozen delta cache (`s25_gate_loo4.py`, 60/60 checks, maximum deviation 0.0000); the earlier duplicate archive `loo4_results.json` differs from both in 9 of 60 cells beyond the 0.002 tolerance (max ≤ 0.007; Table S6.5).

## S7A. R² on top-20 DE genes, full 6,546-gene panel

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| identity_mean3 (multi-source) | 0.820 | 0.858 | 0.900 | 0.577 |
| identity_best (single source: RPE1/RPE1/Jurkat/HepG2) | 0.761 | 0.818 | 0.880 | 0.638 |
| random permutation | 0.551 | 0.606 | 0.713 | 0.440 |
| mean source delta | 0.627 | 0.645 | 0.747 | 0.361 |
| srcw_md_K10 (4-parameter calibration) | 0.821 | 0.824 | 0.857 | 0.823 |
| scGen (3-source retrain) | 0.253 | 0.488 | 0.513 | 0.284 |

## S7B. Delta-Pearson on top-20 DE genes, full panel

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| identity_mean3 (multi-source) | 0.694 | 0.704 | 0.703 | 0.659 |
| identity_best (single source: RPE1/RPE1/Jurkat/HepG2) | 0.658 | 0.615 | 0.672 | 0.633 |
| random permutation | 0.242 | 0.183 | 0.130 | 0.354 |
| mean source delta | 0.409 | 0.272 | 0.238 | 0.479 |
| srcw_md_K10 (4-parameter calibration) | 0.693 | 0.718 | 0.698 | 0.763 |
| scGen (3-source retrain) | 0.176 | 0.183 | 0.136 | 0.145 |

## S7C. Few-shot calibration sweep (srcw_md, R²(DE)) and fitted source weights at K = 10

| K | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| K = 10 | 0.821 | 0.824 | 0.857 | 0.823 |
| K = 25 | 0.820 | 0.840 | 0.867 | 0.821 |
| K = 50 | 0.816 | 0.833 | 0.867 | 0.804 |
| K = 100 | 0.820 | 0.833 | 0.868 | 0.813 |

**Decomposition at K = 10 (R²(DE))** — the mean term, not the re-weighting, carries the RPE1 gain:

| Variant | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| `srcw_K10` (three source weights only, no mean term) | 0.780 | 0.793 | 0.845 | **0.610** |
| `srcw_md_K10` (weights + target-mean term) | 0.821 | 0.824 | 0.857 | **0.823** |
| best single source | 0.761 | 0.818 | 0.880 | **0.638** |

On the RPE1 fold, re-weighting alone (0.610) does **not** reach the best single source (0.638); the rise to 0.823 comes from the target-mean term. The ten fitting conditions **are** excluded from the 638-condition evaluation set (see Table S9 for the explicit recomputation: excluding them reproduces the archived values to within 5e-05, and re-including them raises any fold by at most 0.0012), so `srcw_md_K10` is a held-out estimate averaged over five draws (s.d. 0.015–0.028). Source: `supplementary/four_line/srcweight_results.json`, `holdout_results.json`.

| Fold (target) | w₁ | w₂ | w₃ | sources (in order) |
|---|---|---|---|---|
| HepG2 | 0.15 | 0.16 | 0.31 | Jurkat, K562, RPE1 |
| Jurkat | 0.16 | 0.36 | 0.13 | HepG2, K562, RPE1 |
| K562 | 0.12 | 0.24 | 0.04 | HepG2, Jurkat, RPE1 |
| RPE1 | 0.60 | 0.23 | 0.13 | HepG2, Jurkat, K562 |

Weights are least-squares coefficients on the three source deltas fitted on K = 10 target conditions (five draws, seeds 300–304; `mean_delta` term = mean target delta of the fit conditions). The calibration is a four-parameter probe, not a new engine.

## S7D. Panel bridge: top-5,000 variance genes vs the full panel (R²(DE) / delta-Pearson(DE), HVG / full)

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| identity_mean3 | 0.814 / 0.820 | 0.858 / 0.858 | 0.893 / 0.900 | 0.574 / 0.577 |
| random permutation | 0.554 / 0.551 | 0.619 / 0.606 | 0.704 / 0.713 | 0.459 / 0.440 |
| mean source delta | 0.634 / 0.627 | 0.658 / 0.645 | 0.741 / 0.747 | 0.383 / 0.361 |
| srcw_md_K10 | 0.820 / 0.821 | 0.828 / 0.824 | 0.852 / 0.857 | 0.826 / 0.823 |

| Method (delta-Pearson) | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| identity_mean3 | 0.692 / 0.694 | 0.702 / 0.704 | 0.702 / 0.703 | 0.657 / 0.659 |
| random permutation | 0.245 / 0.242 | 0.185 / 0.183 | 0.134 / 0.130 | 0.363 / 0.354 |
| mean source delta | 0.421 / 0.409 | 0.283 / 0.272 | 0.242 / 0.238 | 0.500 / 0.479 |
| srcw_md_K10 | 0.693 / 0.693 | 0.717 / 0.718 | 0.700 / 0.698 | 0.762 / 0.763 |

HVG definition: top-5,000 genes by variance in the 2,000-cell control subsample of each target line; DE genes were re-selected within the restricted panel (same |mean difference| rule and sampling). This is the closest available analogue of the per-dataset ≈5,000-gene contracts of the main text; it is an internal robustness bridge, not a replication of the T1/T2 panels.
