# Table S9. Four-line leave-one-line-out: a true held-out recheck of the K = 10 four-parameter calibration

This file was generated in a single run of `scripts/s30_holdout_fold.py` (reading only `supplementary/four_line/deltas_4lines.npz`),
and every number in the tables was computed by that script, with no manual transcription. Companions: Table S6 (panel and protocol), Table S7 (four-line main table), S7C (K-sweep, seeds 300–304).

## S9.1 Conclusion

**True held-out values over the four folds = HepG2 0.821±0.017 / Jurkat 0.824±0.027 / K562 0.857±0.028 / RPE1 0.823±0.015, differing from the archived 0.8206 / 0.8236 / 0.8574 / 0.8225 by ≤ 5e-05 per fold.**

That is: **the archived 0.823 was computed with the 10 fitting conditions excluded in the first place**; relabeling it a "target-information upper bound" has no basis.
The variant that genuinely puts the fitting conditions back into evaluation is only 0.0005–0.0012 above held-out
(10/638 = 1.6% of conditions, whose in-sample R² is about 0.854–0.902,
weighted at 1.6% this comes to about +0.001, consistent with what is measured). What §3.8 needs to change is the footnote sentence, not the numbers.

RPE1 fold: true held-out 0.823, **0.184 above** the best single source 0.638 (up, not down).

## S9.2 Protocol (as in S6.3 / S7C, with one change)

| Dimension | This recheck |
|---|---|
| Truth / delta | `T_<line>` = the true condition mean profile, `D_<line>` = that condition's delta (`T = C + D`, measured max abs deviation ≤ 2.4e-7) |
| DE | the `DE` dictionary from the frozen cache (per condition, top-20 by absolute mean difference; rechecked against the `metrics.de_top_genes` rule with 2550/2552 exactly identical, the 2 K562 exceptions being float32 ties at rank 20 (differences ~1e-7); this recheck always uses the cached DE) |
| Metric | `metrics.r2_deg(pred, T[i], DE[i])`, `pred = C + predicted delta` (same function as the main text; protocol unchanged) |
| Fitting | 10 random target conditions × 6,546 genes → 65,460 equations; least squares solves 4 parameters: three source weights + a target mean term `md` (`md` = the mean of `D_tgt` over the 10 fitting conditions), same parameterization as `srcw_md_K10` |
| Evaluation | **only idx[10:], i.e. the 628 non-fitting conditions** (each draw has its own 628; fitting and evaluated conditions are mutually exclusive) |
| Replicates | 5 draws, seeds 300–304, `rng = default_rng(300+rep)`, `idx = rng.permutation(638)` |
| Baselines | identity_mean3 / best single source / permutation(seed 7) / mean_delta_src, all recomputed on **the same 628-condition subset** |

One difference needs stating: the baselines are evaluated on the same subset, so their third decimal may deviate slightly from the full-panel 638-condition values of Table S7A
(e.g. Jurkat identity_mean3 is 0.857 in this table vs 0.858 on the full panel). This is a necessary consequence of same-subset comparison, not a protocol change.

## S9.3 Four-fold table (R²(DE))

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
| Old §3.8 numbers (archived `srcweight_results.json`, labeled an "upper bound") | 0.821 | 0.824 | 0.857 | 0.823 |
| The 10 fitting conditions put back into evaluation (all-638; the true target-information upper bound) | 0.821 | 0.825 | 0.858 | 0.823 |
| Δ (all-638 minus held-out, 4 decimals) | +0.0008 | +0.0012 | +0.0007 | +0.0005 |
| Target mean term replaced by the full-638 target mean (alternative leakage variant) | 0.819 | 0.823 | 0.858 | 0.825 |
| srcw_K10 (no mean term, 3 parameters, same 628-condition subset) | 0.780 | 0.793 | 0.845 | 0.610 |
| **True held-out (4 parameters, 628 conditions, 5 draws, seeds 300–304)** | 0.821 ± 0.017 | 0.824 ± 0.027 | 0.857 ± 0.028 | 0.823 ± 0.015 |
| identity_mean3 (three-source mean, same subset) | 0.820 | 0.857 | 0.900 | 0.578 |
| Best single source (same subset) | 0.760 (RPE1) | 0.818 (RPE1) | 0.879 (Jurkat) | 0.638 (HepG2) |
| permutation (seed 7, same subset) | 0.551 | 0.605 | 0.713 | 0.443 |
| mean_delta_src (same subset) | 0.627 | 0.644 | 0.746 | 0.364 |

"Best single source" takes the largest of the archived `identity_<line>` full-panel values in `multiline_models.json`; same-subset means are shown in the table above.
Four-decimal differences between the old archive and the true held-out: HepG2 +0.00005 / Jurkat -0.00001 / K562 +0.00003 / RPE1 +0.00005, i.e. the three-decimal values are completely unchanged.
The ± of the true held-out is the sd across the 5 draws (ddof=1); the within-draw sd over each draw's 628 conditions is about 0.17–0.30 (see JSON `sd_pooled`),
so a sampling fluctuation of ± 0.015–0.028 is normal.

## S9.4 RPE1 fold, draw by draw

| seed | w HepG2 | w Jurkat | w K562 | w mean-delta | R² fit-10 (in-sample) | R² held-out 628 |
|---|---|---|---|---|---|---|
| 300 | 0.659 | 0.240 | 0.082 | +0.806 | 0.891 | 0.830 |
| 301 | 0.539 | 0.196 | 0.141 | +0.830 | 0.858 | 0.803 |
| 302 | 0.756 | 0.180 | 0.171 | +0.794 | 0.808 | 0.839 |
| 303 | 0.578 | 0.229 | 0.189 | +0.842 | 0.843 | 0.830 |
| 304 | 0.480 | 0.309 | 0.071 | +0.767 | 0.870 | 0.811 |

Across the 5 draws the held-out mean is 0.823 with sd 0.015,
range 0.803–0.839;
per-condition win rates: 76.3% against the best single source,
70.8% against identity_mean3.
The per-draw weights for all four folds are in `holdout_results.json` under `folds.<line>.reps`.

## S9.5 Audit: why the claim that "0.823 did not exclude the fitting conditions" fails

1. **Code**: `scripts/s25_gate_loo4.py:67` reads `fit, test = idx[:K], idx[K:]`, and `:74` iterates only over `test`;
   `scripts/s26_ruler_bridge.py:214` reads `test = idx[10:]`. Both exclude the 10 fitting conditions from evaluation.
2. **Reproduction of the archive**: `s25` recomputes `srcweight_results.json` under that split with 60/60 checks passing and `max_delta = 0.0`
   (`scripts/gate_report.json`, 2026-11-30). If the archived values included the fitting conditions, this reproduction could not hold.
3. **Independent recomputation by this script** (which does not call s25): the 5-draw held-out means differ from the archive per fold by
   HepG2 +0.000050, Jurkat -0.000012, K562 +0.000028, RPE1 +0.000045, all ≤ 5e-05.
4. **Quantified leakage**: with the 10 fitting conditions put back into the evaluation set, the four folds change by
   HepG2 +0.0008, Jurkat +0.0012, K562 +0.0007, RPE1 +0.0005,
   i.e. the true "target-information upper bound" is only about 0.001 above held-out, below the three-decimal reporting precision.
5. **The other possible leakage also fails**: if the target mean term instead used the `D_tgt` mean over all 638 conditions (coefficients still fitted on the 10 conditions only), the four folds would be
   HepG2 0.819, Jurkat 0.823, K562 0.858, RPE1 0.825, differing from held-out by
   -0.002–+0.003 (no systematic inflation),
   and not matching the archive per fold (e.g. HepG2 0.819 vs 0.8206) → the archive is neither this protocol, nor is there any leakage channel that could lift 0.823 to the 0.83 scale.

**Conclusion**: the 0.823 in §3.8 is a held-out estimate; the sentence "upper bound rather than a held-out estimate" is inconsistent with the code and the archive and should be revised
(suggested wording in S9.7). If a reviewer asks whether the 10 conditions participated in evaluation, the reproducible answer is "no", with this table as evidence.

(Speculation, not a conclusion: the note most likely arose because Table S6.3 said only that four parameters were fitted by least squares on the 10 target conditions, without stating that evaluation uses only the remaining 628,
and was therefore read as no exclusion. We suggest also adding a sentence to the `srcw_md_K10` row of S6.3, "the ten fitting conditions are excluded from evaluation", to remove the ambiguity at its source.)

## S9.6 English conclusion ready for the manuscript (73 words, ≤ 80)

> Restricting evaluation to the 628 conditions not used for fitting leaves the four-parameter calibration unchanged: RPE1 0.823 ± 0.015, HepG2 0.821 ± 0.017, Jurkat 0.824 ± 0.027, K562 0.857 ± 0.028, all within 0.0001 of the archived values, which already excluded the ten fitting conditions; re-including them raises any fold by at most 0.0012. The RPE1 estimate therefore remains 0.184 above its best single source (0.638) and 0.245 above the three-source mean (0.577).

## S9.7 Suggested replacement sentence for §3.8

Original:
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting, and because the ten fitting conditions are drawn from the same target panel and are not excluded from evaluation (Table S6.3), 0.823 is an upper bound on target-informed calibration rather than a held-out estimate.

Suggested:
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting. The ten fitting conditions are excluded from evaluation in every draw (Table S9), so 0.823 ± 0.015 (five draws) is a held-out estimate of target-informed calibration; re-including them changes it by at most 0.001.

If the same paragraph gives four decimals: archive 0.8225 / this recheck's 5-draw mean 0.8225, both 0.823 at three decimals; do not change 0.823 to 0.822.

## S9.8 Reproduction

```bash
python scripts/s30_holdout_fold.py     # reads the frozen cache only, ~30 s
```

Built-in self-checks (32/32 pass): `T = C + D`; `DE` matches the top-20 by |mean difference|;
the full-panel identity_mean3 / random / mean_delta_src / identity_<line> values differ from `multiline_models.json` by ≤ 5e-05;
the 5-draw held-out differs from `srcweight_results.json` by ≤ 5e-05.

## S9.9 Fitted conditions are identifiable

`deltas_4lines.npz` carries row indices but no condition names in its D/T/C arrays, so which 10 perturbations entered the fitting set could previously only be reported as `fit_idx`. This section reconstructs the row order of the 638 shared conditions and maps the five draws to condition names; `scripts/s32_fit_conditions.py` generates `fit_conditions.json` in a single run (the 638 condition names + the 10 names for every fold × draw + the RPE1 per-draw four parameters + every self-check of this section).

**Ordering rule.** The row order is `sorted(set.intersection(*vocab))`, where `vocab[line]` is the set of `obs['condition']` values of that line with the literal `"ctrl"` removed (`scripts/s26_ruler_bridge.py:64`; the panel script that built the cache, `multiline_models.py`, is not distributed with the package, so the rule is pinned by the independent recomputation in `s26`). Rebuilding from the obs of the four h5ad files under this rule yields **638** conditions, matching the npz row count; all 638 are single-perturbation labels (of the form `GENE+ctrl`), with no combinatorial perturbations. The `conditions` array of `fit_conditions.json` is exactly these 638 names, and its indices are the npz row numbers.

**Row identity (not merely a consistent rule, but verified row by row).** For each line, 5 conditions with "cell count ≤ 500" are sampled (there the panel mean uses every cell of the condition, so it is a deterministic quantity), the mean is recomputed directly from the raw `X` and compared with `T_<line>[row]`: the maximum absolute deviation is ≤ 2.7e-6 for 20/20 rows; the same mean against the shifted row `T_<line>[row+1]` deviates by 0.376–3.61, rejected 20/20. If the row order were not this order, this spot-check could not pass. Corroborating evidence: recomputing the full 6,546-gene panel at cell level, `s26` computes condition means in the same order and reproduces the archived values for 60/60 metrics with `max_delta = 0.0` (`bridge_results.json`, PASS).

**Sampling reproduction.** With `rng = default_rng(300+rep)`, `idx = rng.permutation(638)`, `fit = idx[:10]`, the `fit_idx` values of all four folds match `holdout_results.json` exactly, 20/20; the four parameters match 20/20 (deviations of both the three source weights and the mean term < 1e-6); the 628-condition held-out R²(DE) matches 20/20 (max deviation 4.5e-9, float32 accumulation order). Because every draw's rng uses the same seed and n is 638 in each fold, the 10 conditions of a given draw are identical across the four folds (the table below therefore lists each seed once).

**Table S9.9a. The 10 fitting conditions of the five draws** (full condition names, in `fit_idx` order)

| seed | npz row indices `fit_idx` | Condition names |
|---|---|---|
| 300 | 491, 524, 381, 430, 121, 447, 552, 266, 331, 340 | SBNO1+ctrl, SRP72+ctrl, PDCD11+ctrl, PSAT1+ctrl, DNAJC19+ctrl, RBM10+ctrl, THOC3+ctrl, MED19+ctrl, NDUFAB1+ctrl, NELFE+ctrl |
| 301 | 384, 488, 440, 133, 540, 232, 511, 560, 15, 50 | PDCD6IP+ctrl, RTCB+ctrl, RABGGTA+ctrl, E2F6+ctrl, TAMM41+ctrl, IPO9+ctrl, SNRNP27+ctrl, TIMM9+ctrl, ANKS6+ctrl, CEBPZ+ctrl |
| 302 | 109, 46, 57, 493, 254, 568, 185, 632, 507, 63 | DDX55+ctrl, CD3EAP+ctrl, CHCHD4+ctrl, SDAD1+ctrl, MARS+ctrl, TOMM22+ctrl, GLRX5+ctrl, ZBTB17+ctrl, SMC5+ctrl, CIAPIN1+ctrl |
| 303 | 146, 148, 102, 402, 208, 394, 83, 603, 636, 45 | EIF6+ctrl, ELL+ctrl, DDOST+ctrl, PNN+ctrl, H2AFZ+ctrl, PGS1+ctrl, CPSF1+ctrl, URI1+ctrl, ZNHIT2+ctrl, CD2BP2+ctrl |
| 304 | 459, 157, 268, 39, 479, 477, 181, 7, 355, 251 | RNF14+ctrl, ERAL1+ctrl, METTL1+ctrl, CCAR1+ctrl, RPS26+ctrl, RPS2+ctrl, GINS1+ctrl, ACTR8+ctrl, NOM1+ctrl, LSM6+ctrl |

**Table S9.9b. Per-draw four parameters of the RPE1 fold** (same values as S9.4, with the row-index provenance added here)

| seed | w HepG2 | w Jurkat | w K562 | w mean-delta | R²(DE) held-out 628 |
|---|---|---|---|---|---|
| 300 | 0.659 | 0.240 | 0.082 | +0.806 | 0.830 |
| 301 | 0.539 | 0.196 | 0.141 | +0.830 | 0.803 |
| 302 | 0.756 | 0.180 | 0.171 | +0.794 | 0.839 |
| 303 | 0.578 | 0.229 | 0.189 | +0.842 | 0.830 |
| 304 | 0.480 | 0.309 | 0.071 | +0.767 | 0.811 |

**An implementation note.** The four coefficients actually applied are "the three source weights from the three-parameter least-squares solve + the 4th coefficient of the four-term least-squares solve" (`s25_gate_loo4.py:67–75`; `s26_ruler_bridge.py:214,217`; `pred_delta(w3, ..., wmd=w4[3])` in `s30_holdout_fold.py:149,156,160`); S9.4 and the table above list exactly these four numbers, and recomputing with them yields the same R². If the first three coefficients of the joint four-term least-squares solution were taken as the source weights instead, R²(DE) would drop (RPE1 per draw 0.776 / 0.740 / 0.795 / 0.770 / 0.769 vs 0.830 / 0.803 / 0.839 / 0.830 / 0.811). Both solutions are stored in `fit_conditions.json` (`weights_3param_srcw_K10`, `weights_4param_srcw_md_K10`, `r2_heldout_628_if_joint4_solution`); for reproduction use the three source weights + `w_mean_delta`. If S6.3's "fitted by least squares" is to be stricter, it can read "source weights and mean-delta coefficient from two least-squares solves".

**English ready for the manuscript (47 words, ≤ 60):**

> The ten conditions used to fit the four-parameter calibration are listed by name for every fold and draw (Section S9.9; fit_conditions.json), so each fitted set can be traced from the frozen delta matrices back to the source panels and re-fitted without access to the original row indices.

**Reproduction.**

```bash
python scripts/s32_fit_conditions.py    # reads the obs of the four h5ad files + the X rows of 20 conditions, ~1–2 min
```

Self-checks (built into the script, all hard assertions): reconstructed condition count = 638; 20/20 row identities aligned and 20/20 shifted controls rejected; `fit_idx`, the four parameters and the held-out R² each match `holdout_results.json` 20/20.
