# Table S8. External cross-reference: released State-model evaluations on the same four lines

Companion to Section 3.8. **This table is a provenance-documented external reference, not a head-to-head comparison**; its numbers are not merged with Table S7 or with any main-text value.

## S8.1 What the mirrored files are

| File | Content |
|---|---|
| `context_metrics.csv` | per dataset × regime × context × metric: `X_hvg`, `X_state`, `delta` (= state − hvg), `n_pairs` |
| `dataset_metrics.csv` | the same metrics aggregated per dataset (Parse, Replogle, Tahoe) |
| `matched_context_metrics.csv` | matched-context variant of the aggregate table |
| `model_index.json` | index of the released evaluations: 36 canonical checkpoints, repository and revision per run (snapshot dated 2026-11-12) |

The two numeric columns are **input representations of the same model family**, as recorded in `model_index.json` (the 36 indexed checkpoints carry `representation: X_state` or `X_hvg`, 18 each): `X_hvg` = HVG-expression input, `X_state` = State-embedding input. They are not "baseline versus model" columns, and we do not read them that way.

## S8.2 Replogle, zero-shot (no held-out-context data)

| Held-out context | n pairs | delta-Pearson (HVG / State) | delta-Pearson on DE genes (HVG / State) | DE direction match (HVG / State) |
|---|---|---|---|---|
| HepG2 | 1,340 | 0.169 / **0.394** | 0.224 / **0.491** | 0.567 / **0.693** |
| Jurkat | 1,537 | 0.180 / **0.315** | 0.254 / **0.431** | 0.591 / **0.657** |
| K562 | 1,383 | 0.183 / **0.314** | 0.266 / **0.425** | 0.589 / **0.655** |
| RPE1 | 1,499 | 0.166 / **0.381** | 0.205 / **0.460** | 0.571 / **0.669** |

## S8.3 Replogle, few-shot (target-context fine-tuning)

| Held-out context | n pairs | delta-Pearson (HVG / State) | DE direction match (HVG / State) |
|---|---|---|---|
| HepG2 | 945 | **0.420** / 0.378 | **0.764** / 0.731 |
| Jurkat | 1,084 | **0.381** / 0.296 | **0.762** / 0.701 |
| K562 | 968 | **0.364** / 0.321 | **0.747** / 0.719 |
| RPE1 | 1,061 | **0.489** / 0.468 | **0.761** / 0.752 |

(`delta-Pearson on DE genes` is reported by the release only in the zero-shot regime, and `de_direction_match` is the only direction metric present in both regimes; we therefore tabulate exactly these.)

## S8.4 Why this is not a head-to-head comparison

1. **Gene space**: the release evaluates on per-dataset HVG panels; our four-line panel is the 6,546-gene shared orthologue set.
2. **DE definition**: the release's DE-gene metrics use its own differential-expression rule; ours use top-20 by |mean difference| with a shared 2,000-cell control ruler (Section 2.4).
3. **Condition sets**: the release evaluates 945–1,537 pairs per context (n shown); our folds evaluate the 638 conditions shared by all four lines.
4. **Target-context information**: the few-shot regime uses held-out-context data for fine-tuning; our `identity_mean3` uses none. The zero-shot regime is the closer analogue but still differs in the three points above.
5. **Metric implementation**: both sides compute control-centered delta correlations, but independently implemented; no shared code path.

## S8.5 What it does and does not support

Across both regimes and both representations, the released delta-Pearson values span 0.17–0.49 and the DE-gene variant spans 0.20–0.49. The multi-source identity baseline of Table S7 reaches a DE delta-Pearson of 0.659–0.704 on the same four lines without any target-line data. Because of S8.4, we report this as **directionally consistent** external evidence that cross-line transfer on these four lines remains in the 0.2–0.5 delta-correlation band even for a large pretrained model, and not as a claim that our baseline outperforms State. The reverse reading would require re-running State within our panel and metric, which we did not do.
