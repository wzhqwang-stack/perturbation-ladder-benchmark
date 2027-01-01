# Table S1. Transfer-layer result summary (T1 cross-cell-line / T2 cross-study / T4 cross-system CKI)

- Generated: 2026-11-02T22:16:23
- Protocol: metrics are computed per condition and then averaged (mean-of-conds), then averaged across seeds (mean±s.d.); n = the number of conditions per seed (mean across seeds, rounded).
- Canonical runs: for a given (model, level, direction, seed), the latest metrics is used; transfer-layer runs are separated from the T3 grid by meta.level.
- T1 protocol: train on all source-line conditions → apply source mechanisms to target-line ctrl; the context cell type = source line (no target context, explicitly labeled).
- T2 protocol: zero-shared-condition cross-study transfer with all perturbations unseen (norman∩adamson perturbation gene universe = ∅); scGen/CPA mechanically N/A.
- T4 protocol: cross-system sc→bulk demonstration; GEARS/scGen/CPA mechanically N/A; signature retrieval in run directory t4_signature_retrieval.csv.
- random = permutation baseline on target ground truth; mean = target ctrl passthrough; linear_transfer = linear transfer of the source-line global mean delta.

## T1

| Direction | Method | R²_deg (mean±s.d.) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| replogle_k562_essential → replogle_rpe1_essential | cpa | 0.0333±0.279 | 0.5927±0.113 | 0.0306±0.006 | 0.7616±0.179 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | gears | -0.1816±0.033 | 0.6027±0.011 | 0.0242±0.001 | 0.9192±0.024 | 3 | 672 |
| replogle_k562_essential → replogle_rpe1_essential | linear_transfer | -0.0233±0.092 | 0.5322±0.055 | 0.0254±0.000 | 0.8369±0.058 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | mean_passthrough | -0.1798±0.034 | 0.7320±0.002 | 0.0000 | 0.9232±0.010 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | random | 0.4806±0.006 | 0.8574±0.001 | 0.2546±0.004 | 0.4059±0.002 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | scgen | -0.0061±0.084 | 0.5506±0.044 | 0.0274±0.001 | 0.8088±0.051 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | cpa | 0.2258±0.050 | 0.7229±0.014 | 0.0442±0.004 | 0.4943±0.019 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | gears | -0.0611±0.041 | 0.7064±0.009 | 0.0428±0.003 | 0.6146±0.018 | 3 | 843 |
| replogle_rpe1_essential → replogle_k562_essential | linear_transfer | -0.0553±0.043 | 0.7692±0.004 | 0.0498±0.002 | 0.6122±0.029 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | mean_passthrough | 0.6071±0.001 | 0.8769±0.001 | 0.0000 | 0.2537±0.001 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | random | 0.6372±0.010 | 0.8805±0.003 | 0.0662±0.003 | 0.2330±0.004 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | scgen | 0.0052±0.048 | 0.7750±0.002 | 0.0534±0.003 | 0.5852±0.033 | 3 | 848 |

## T2

| Direction | Method | R²_deg (mean±s.d.) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| adamson → norman | gears | -0.2379±0.095 | 0.6772±0.004 | 0.0823±0.006 | 0.9002±0.066 | 3 | 276 |
| adamson → norman | linear_transfer | 0.4040±0.011 | 0.7947±0.003 | 0.0747±0.001 | 0.5117±0.003 | 3 | 283 |
| adamson → norman | mean_passthrough | 0.3893±0.010 | 0.8110±0.002 | 0.0000 | 0.5153±0.001 | 3 | 283 |
| adamson → norman | random | 0.3187±0.020 | 0.8072±0.009 | 0.1512±0.006 | 0.5205±0.015 | 3 | 283 |
| norman → adamson | gears | -0.7794±0.374 | 0.6005±0.015 | 0.1131±0.007 | 1.2861±0.083 | 3 | 56 |
| norman → adamson | linear_transfer | 0.3989±0.013 | 0.8478±0.006 | 0.0963±0.002 | 0.4073±0.006 | 3 | 86 |
| norman → adamson | mean_passthrough | 0.4132±0.017 | 0.8429±0.006 | 0.0000 | 0.3989±0.002 | 3 | 86 |
| norman → adamson | random | 0.6307±0.027 | 0.8908±0.007 | 0.2628±0.003 | 0.2638±0.005 | 3 | 86 |

## T4

Three seeds (149/150/151), mean±s.d.; source `results_runs/s29_t4_seeds_20261201-065202/t4_seeds_metrics.csv` (backfilled 2026-12-22; the original table was seed-149 single-seed, predating the s29 three-seed run). mean_passthrough is invariant across seeds (s.d. = 0).

| Direction | Method | R²_deg (mean±s.d.) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| K562-CRISPR → GSE124715 | linear_transfer | -0.3236±0.0007 | 0.4730±0.0011 | 0.0141±0.0038 | 0.7368±0.0004 | 3 | 8 |
| K562-CRISPR → GSE124715 | mean_passthrough | -0.4090±0.0000 | 0.4571±0.0000 | 0.0000 | 0.7932±0.0000 | 3 | 8 |
| K562-CRISPR → GSE125933 | linear_transfer | -0.2057±0.0055 | 0.5377±0.0014 | 0.0043±0.0000 | 0.6152±0.0023 | 3 | 6 |
| K562-CRISPR → GSE125933 | mean_passthrough | -0.2430±0.0000 | 0.5311±0.0000 | 0.0000 | 0.6417±0.0000 | 3 | 6 |

Original seed-149 single-seed values (archived for comparison): 124715 linear -0.3230 / mean -0.4090; 125933 linear -0.2001 / mean -0.2430.

## T3-dose (Tahoe-CRC dose dimension, seed 149)

Single-seed demonstration (not three-seed statistics), because this level is a contract-level feasibility check rather than an engine comparison. The baseline condition set of 1,082 is a **strict subset** of the CPA condition set of 1,135 (intersection 1,082; CPA-only 53; baseline-only 0), so both the full and the matched-subset rows are listed; the main text (§3.5) cites the matched-subset values (like-for-like).

| Protocol | Method | R²_deg | Jaccard@20 | n | Note |
|---|---|---|---|---|---|
| Extrapolation | CPA (log-space stream) | −4.285 | 0.076 | 1,135 | full set |
| Extrapolation | CPA (log-space stream) | **−4.225** | 0.075 | 1,082 | **matched subset** |
| Interpolation | CPA (log-space stream) | −4.301 | 0.086 | 395 | – |
| Extrapolation | CPA (raw counts) | −0.277 | 0.350 | 1,135 | full set |
| Extrapolation | CPA (raw counts) | **−0.276** | 0.351 | 1,082 | **matched subset** |
| Extrapolation | linear_transfer | 0.838 | 0.075 | 1,082 | – |
| Extrapolation | mean_passthrough | 0.809 | 0.000 | 1,082 | – |
| Extrapolation | random (permutation) | 0.754 | 0.039 | 1,082 | – |

Source: results_runs/cpa_tahoe_crc_T3-dose_s149_cpu20261031-162126-1ef8/metrics.json, cpa_tahoe_crc_T3-dose-interp_s149_cpu20261031-163250-a962/metrics.json, cpa_tahoe_crc_T3-dose-counts_s149_cpu20261031-182225-1404/metrics.json, baselines_tahoe_crc_T3-dose_s149_cpu20261031-130917-571c/metrics.json; matched-subset values recomputed from each run's per_condition_*.csv over the intersection conditions (per-condition means).

Interpolation and extrapolation fail simultaneously, ruling out the explanation that CPA cannot extrapolate and pointing to a setup–data-form interaction; the raw-count stream recovers directional information (Jaccard 0.350) but the magnitudes remain unusable.

## Cross-contract perturbation-vocabulary atlas (community resource)

Exact perturbation-vocabulary intersections across the five package contracts, computed by `scripts/build_vocab_atlas.py` from the `condition` columns (genetic vocabulary = non-`ctrl` tokens; chemical vocabulary = drug names); deterministic, no RNG. Frozen artefact: `数据与结果/vocab_atlas.json`.

| Pair | class | verdict | \|A\| | \|B\| | intersection | feasible shared conditions |
|---|---|---|---|---|---|---|
| norman × adamson | genetic–genetic | disjoint | 105 | 86 | 0 | 0 (T2 redesign) |
| norman × replogle-K562 | genetic–genetic | partial | 105 | 1,092 | 1 (NCL) | 1 |
| norman × replogle-RPE1 | genetic–genetic | partial | 105 | 1,543 | 5 | 5 |
| adamson × replogle-K562 | genetic–genetic | partial | 86 | 1,092 | 41 | 41 |
| adamson × replogle-RPE1 | genetic–genetic | partial | 86 | 1,543 | 45 | 45 |
| replogle-K562 × replogle-RPE1 | genetic–genetic | same-family | 1,092 | 1,543 | 848 | 848 (T1) |
| genetic × tahoe-CRC (4 pairs) | cross-class | n/a by construction | — | 362 | 0 | 0 |

Reading: cross-study genetic vocabularies are near-disjoint in general (≤45 shared genes, and 0 for norman–adamson), so shared-condition transfer evaluation is ill-posed for most study pairs; only the same-family pair (Replogle K562/RPE1) supports an 848-condition within-family protocol (T1). The T2 protocol redesign is therefore a general property of the public Perturb-seq landscape rather than an accident of one pair.