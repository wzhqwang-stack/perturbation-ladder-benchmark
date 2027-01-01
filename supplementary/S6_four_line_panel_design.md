# Table S6. Four-line leave-one-line-out panel: design, protocol alignment and reproducibility

Companion to Section 3.8 of the main text. All numbers in Table S7 and Figure-free statements of Section 3.8 derive from the artefacts described here.

## S6.1 Data provenance

| Line | Source screen | Cells | Non-control perturbations |
|---|---|---|---|
| HepG2 | Nadig et al. (2025) perturbation atlas (as redistributed in the Arc `State-Replogle-Filtered` collection) | 96,616 | 1,340 |
| Jurkat | Nadig et al. (2025) perturbation atlas (same collection) | 184,470 | 1,537 |
| K562 | Replogle et al. (2022) genome-scale Perturb-seq essentialome | 188,590 | 1,383 |
| RPE1 | Replogle et al. (2022) genome-scale Perturb-seq essentialome | 173,737 | 1,499 |
| **Total** | | **643,413** | |

- Gene panel: **6,546 genes** shared by all four lines (unified gene symbols).
- Expression: log-normalized profiles only. Raw counts are **not** retained in this harmonized panel (see S6.4).
- Conditions: 638 perturbations are shared by **all four** lines; pairwise intersections range from 940 (HepG2∩K562) to 1,183 (Jurkat∩RPE1).

## S6.2 Folds

Four leave-one-line-out folds. In each fold the three remaining lines are the sources and the held-out line is the target. No target-line cells, deltas or condition labels enter any prediction; the only target-derived quantity in the calibrated method is the ten target conditions used to fit four scalars (S6.3, `srcw_md_K10`).

## S6.3 Methods compared

| Method | Definition |
|---|---|
| `identity_mean3` | predicted delta = mean of the three source-line true deltas for the same condition (multi-source "borrow a real delta") |
| `identity_<line>` | predicted delta = one source line's true delta (single-source reference) |
| `random` | predicted delta = the held-out line's own true delta of a randomly permuted condition (permutation floor, seed 7) |
| `mean_delta_src` | predicted delta = constant vector: mean over conditions and sources of the source deltas |
| `srcw_md_K10` | weighted source combination, weights (three) plus a mean-delta term (one) fitted by least squares on K = 10 randomly drawn target conditions, averaged over five draws (seeds 300–304, aligned with the K-sweep in Table S7C); the ten drawn conditions are listed by name for every draw in Section S9.9 (`fit_conditions.json`) |
| `scgen_3src` | scGen retrained jointly on the three source lines, source-delta arithmetic applied to target controls |

## S6.4 Protocol alignment with the main-text ladder

| Dimension | Main-text T1/T2 | This four-line extension |
|---|---|---|
| Design | single-source training → cross-line / cross-study evaluation (engines: GEARS, scGen, CPA) | leave-one-line-out; three-source composite baselines; held-out line evaluated |
| Datasets | norman, adamson, replogle-K562, replogle-RPE1 (GEARS PertData contracts) | Replogle K562/RPE1 + Nadig HepG2/Jurkat, harmonized |
| Gene panel | per-dataset PertData panels (≈5,000 genes); T1 uses the 2,832-gene K562↔RPE1 intersection | 6,546 genes shared by all four lines |
| Counts | retained in contracts | not retained (log-normalized only) |
| Engines runnable | GEARS, scGen, CPA | scGen only; GEARS and CPA require counts and were not run |
| Baselines | random permutation, control passthrough, linear transfer | multi-source identity, random permutation, mean source delta, weighted calibration |
| Seeds | 149/150/151 | one deterministic fold (cell-subsampling seed 149); no seed dimension |
| Metrics | top-20 DE by \|mean difference\|; shared control ruler n = 2,000; condition cells ≤ 500; Pearson / MSE / R² / Jaccard@20 / delta-Pearson | **identical functions** (`metrics.py`, `appendix_delta_r2.py`) and identical sampling rule |
| Conditions evaluated | T1: 848 shared; T2: 0 shared | 638 shared by all four lines |

The four-line evaluation therefore reuses the main text's metric implementations and ruler rule verbatim; the material differences are the gene panel (6,546 shared orthologues vs per-dataset ≈5,000-gene panels), the absence of counts, and the single deterministic fold.

## S6.5 Reproducibility artefacts and the recomputation gate

| Artefact | Content |
|---|---|
| `deltas_4lines.npz` (115 MB) | control means `C_<line>` (6,546); per-condition true deltas `D_<line>` (638 × 6,546); true mean profiles `T_<line>` (638 × 6,546); top-20 DE indices per condition `DE` |
| `s25_gate_loo4.py` | cache-only recomputation gate: rebuilds `identity_mean3`, `random`, `mean_delta_src` and `srcw_md_K10` from the frozen cache with the paper's metric library |
| `s26_ruler_bridge.py` | cell-level recomputation (streaming row-chunk reads) with a 5,000-gene variance panel, reproducing the full-panel values as an internal gate |
| `gate_report.json`, `bridge_results.json` | machine-readable outputs, including every check and its deviation |

**Gate result.** All 60 checks reproduce the archived values to four decimals (maximum absolute deviation 0.0000): 48 metric cells for `identity_mean3` / `random` / `mean_delta_src` against `multiline_models.json` (the archive that owns the frozen cache) and 12 cells for `srcw_md_K10` against `srcweight_results.json`. An earlier, independent run archived as `loo4_results.json` differs from the recomputed values beyond the 0.002 tolerance in 9 of 60 cells as recorded in gate_report.json (max 0.0065; a cell-by-cell recheck finds 38 of 60 cells differ at all and 11 strictly above 0.002, the two extra being borderline at 0.0021–0.0024); the difference is consistent with a different control subsample draw between two runs of the same protocol. The reproducible archive (`multiline_models.json`) is used throughout Table S7, and the divergence is recorded here rather than hidden.
