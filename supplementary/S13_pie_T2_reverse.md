# Table S13. PIE T2 reverse (adamson → norman, 283 conditions): does the three-reading structure reproduce in reverse?

> **Script path note**: the `code/...` references point to the study-period standalone workspaces `_pie_ladder/code/` or `_state_ladder/code/` (see `PILOT_SCRIPTS_NOTE.md`), not the repository-root `scripts/`; the frozen artefacts are archived and can be re-checked without re-running.

- Engine: arc-pie 1.0.1 (`pie train` / `pie infer`, no alternative implementation); training used **adamson** only, and evaluation covers **all 283 norman conditions**
- Training: 2,000 steps, batch 16, bf16-mixed, seed 149, a single RTX 5060 Ti 16 GB (74.9 minutes; best@step 250 / last@step 2000); 54 training perturbations (adamson T3-s149 train) + 6 validation
- Knowledge sources: esm2 / string_space / depmap_gene_effect / perturbation_text / context_text + gene_text, reusing the forward direction's union source set `pie_data/sources_t2` (key set = norman 230 ∪ adamson 86)
- Evaluation: the paper's own implementation (per-condition true-value means vs predicted means, DE = top-20 |mean difference|, ctrl subsample n=2,000, condition ≤500 cells, rng 149, centered R², Jaccard@20); gene space = the 1731 genes of norman∩adamson

## 0. One-sentence conclusion

**The three-reading structure reproduces in reverse.** as-deployed R²(DE) = +0.3870 (276 conditions comparable with GEARS; over all 283 conditions, +0.3884), GEARS reverse (same adamson training side) as-deployed = -0.3070, a gap of +0.6940; same anchor (both anchored to norman ctrl, delta only) PIE +0.3870 vs GEARS +0.4249, a gap of -0.0379; with the adamson anchor forced, PIE drops to -0.5594. Under the preregistered criterion (as-deployed R²(DE) governs: >0 and above the best of the three baselines → broken; >0 and ≥ control passthrough → partial; otherwise (≤0 or below control passthrough) → not broken), the verdict for this round is: **not broken**.

Three readings that must be kept separate:

| Reading | PIE | GEARS | Note |
|---|---|---|---|
| A. as-deployed (each engine's own output convention, n=276) | **+0.3870** | -0.3070 | PIE = norman ctrl + delta; GEARS = absolute expression (implied anchor is the training-side adamson ctrl) |
| B. same-anchor (both anchored to norman ctrl, delta only) | +0.3870 | +0.4249 | removes the control-level difference |
| C. forced-adamson-anchor (PIE anchored to adamson as well) | -0.5594 | -0.3070 | what PIE looks like once it loses the target ctrl |
| Reference: control passthrough (same subsample) | +0.3991 | – | zero-information baseline (over all 283 conditions, +0.4050) |

The entire Reading-A gap of +0.6940 comes from the single fact that PIE receives the target dataset's control means; once anchored the same way, the two differ by -0.0379.

## 1. Self-verification of the evaluation (the ruler is verified first)

### 1.1 Digit-for-digit reconciliation of the reverse-direction baseline trio

| Method | R²(DE) recomputed this round | archived metrics.json | abs diff | n |
|---|---|---|---|---|
| linear_transfer | 0.4155389451 | 0.4155389451 | 0.0e+00 | 283 |
| mean_passthrough | 0.4002081707 | 0.4002081707 | 0.0e+00 | 283 |
| random | 0.2992834323 | 0.2992834323 | 0.0e+00 | 283 |

For all three methods the abs diff is exactly 0.0 (283 conditions, 1,731 genes, same rng sequence): gene space, ctrl subsample, cell cap, DE rule, centered R² and Jaccard all match the submission-package implementation digit-for-digit. **The ruler is sound.**

### 1.2 283 conditions vs 236 perturbation keys

The 283 norman condition strings collapse into 236 unique perturbation keys: 47 groups are order variants of `GENE+ctrl` / `ctrl+GENE`. PIE's rows are keyed at (context, perturbation key) granularity, so within each of these 47 groups the two variants share the same prediction; ground truth and DE are still computed separately on each condition's own cell subset. GEARS and the baselines predict and compute per condition string and are unaffected.

### 1.3 Checkpoint selection

The protocol selects best by validation AUPRC: this round's best stopped at **step 250** (val AUPRC never improved after the first validation; train loss 0.3 / val loss 2.4–2.9 – overfitting to the 54 training perturbations). As required, the main table reports the last-ckpt reading after the full 2,000-step training: Reading-A R²(DE) +0.3836 (best, step 250) vs +0.3884 (last, step 2,000). The two checkpoints give the same conclusion (both below control passthrough), so the checkpoint choice does not affect the verdict.


> **Protocol distinction (note of 2026-12-22)**: the 276/283 in this section use the **knowledge-source coverage** protocol (the 7 conditions missing from all four sources are excluded); in §0/§3/§4 the 276 use the **GEARS-feasible** protocol (the 7 infeasible conditions are excluded). The two 7-condition sets overlap in only 4 conditions; PIE's means on the two "276" sets are 0.383 (coverage protocol) and 0.387 (feasibility protocol) – not the same subset.
## 2. Knowledge-source coverage (reverse side: norman perturbed genes)

The 236 unique norman perturbation keys were looked up one by one against the four perturbation-level knowledge sources (the model's actual table-lookup `key_to_row`):

| Source | Covered (keys) | Missing |
|---|---|---|
| esm2 | 227/236 | 9 |
| string_space | 228/236 | 8 |
| depmap_gene_effect | 226/236 | 10 |
| perturbation_text | 161/236 | 75 |
| gene_text (output-side gene axis) | 1731/1731 | 0 |

- **≥1 source hits: 228/236; all four sources hit: 161/236; all four sources miss: 8/236** (C19orf26, C3orf72, IER5L, KIAA1804, LYL1+IER5L, RHOXF2BB, RHOXF2BB+SET, RHOXF2BB+ZBTB25)
- Condition level: 276/283 conditions have at least one perturbed gene with a source; 7 conditions are missed by all four sources (C19orf26+ctrl, C3orf72+ctrl, IER5L+ctrl, KIAA1804+ctrl, RHOXF2BB+ctrl, ctrl+C19orf26, ctrl+IER5L), and for these conditions PIE can only produce context-only predictions.
- Note: `perturbation_text` covers only 161/236, the weakest of the four sources; this also explains why "hit by all four sources" is only 161.

## 3. Main results (paper protocol, six metrics, 283 conditions; GEARS at 276 conditions)

| Method | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(mean profile) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE (as-deployed)** | **+0.3884** | +0.8090 | 0.5108 | 0.0645 | 0.9688 | 0.0464 | 283 |
| PIE (forced adamson anchor, diagnostic) | -0.5319 | +0.6580 | 1.1286 | 0.0966 | 0.9188 | 0.0464 | 283 |
| ctrl-mimic (= norman ctrl passthrough, same subsample) | +0.4050 | +0.8178 | – | 0.0000 | – | – | 283 |
| linear_transfer (paper, n=283) | +0.4155 | – | – | – | – | – | 283 |
| mean_passthrough (paper, n=283) | +0.4002 | – | – | – | – | – | 283 |
| random permutation (paper, n=283) | +0.2993 | – | – | – | – | – | 283 |
| GEARS (as-deployed, recomputed locally) | -0.3070 | +0.6747 | 0.9607 | 0.0877 | 0.9218 | – | 276 |
| GEARS (same anchor: delta attached to norman ctrl) | +0.4249 | +0.8066 | 0.5077 | 0.0699 | 0.9748 | – | 276 |

### 3.1 Single-gene vs two-gene conditions

| Subset | n | PIE as-deployed R²(DE) | PIE forced R²(DE) | ctrl-mimic |
|---|---|---|---|---|
| Single-gene (GENE+ctrl / ctrl+GENE) | 152 | +0.5175 | -0.6516 | +0.5520 |
| Two-gene (GENE+GENE) | 131 | +0.2386 | -0.3930 | +0.2344 |

## 4. Direct comparison with GEARS (Reading-B detail)

| Comparison | PIE | GEARS | Δ(PIE−GEARS) |
|---|---|---|---|
| as-deployed (same 276 conditions) | +0.3870 | -0.3070 | +0.6940 |
| same-anchor (both anchored to norman ctrl) | +0.3870 | +0.4249 | -0.0379 |
| forced-adamson-anchor | -0.5594 | -0.3070 | -0.2524 |

GEARS reverse has 276/283 feasible conditions (perturbed genes must be in the model's gene table; 7 infeasible). Same-anchor Jaccard: PIE 0.0611 vs GEARS 0.0699; cos(delta): PIE 0.0949 vs GEARS 0.1404.

## 5. Verdict and interpretation

**Not broken**. Verdict rule (stated first): as-deployed R²(DE) governs: >0 and above the best of the three baselines → broken; >0 and ≥ control passthrough → partial; otherwise (≤0 or below control passthrough) → not broken.

1. **The as-deployed gap**: PIE +0.3870 (n=276) vs GEARS -0.3070, a gap of +0.6940. This gap comes from PIE's output convention (ctrl + delta), not from more accurate prediction of perturbation effects.
2. **Same anchor**: PIE +0.3870 vs GEARS +0.4249, a gap of -0.0379. The two are tied (|Δ|<0.05 counts as a tie).
3. **Forced anchor**: anchoring PIE back to the training side (adamson) as well, R²(DE) falls from +0.3870 to -0.5594, the same order of magnitude as GEARS's absolute convention.
4. **Against the baselines**: control passthrough on the same subsample +0.4050; the paper's three baselines linear +0.4155 / mean +0.4002 / random +0.2993. PIE as-deployed +0.3884 is below control passthrough.

## 6. Limitations

1. The training side has only adamson's 54 perturbations (T3-s149 train), far fewer than norman on the forward training side; PIE's evidence donor pool is therefore an order of magnitude smaller – this is both a data fact and the boundary of this reading.
2. After collapsing, norman's 283 conditions yield only 236 unique perturbation keys, and 47 groups of order variants share predictions (§1.2).
3. A single training seed (149); there is no seed variance on the PIE side.
4. GEARS reverse uses the archived adamson T3-s149 model (the same training perturbation set as PIE), not a T2-specific retraining; this matches the forward direction's practice of reporting with the archived norman model.
5. The verdict covers only whether the three-reading structure reproduces in the reverse direction, not the role of the knowledge sources in other settings.
6. This training run was interrupted twice by the environment: 3 GPU driver resets (nvlddmkm event 153) and 1 DataLoader worker killed by system memory exhaustion (a separate CellGemma large-model job on the same machine was occupying GPU/RAM). The final numbers come from `resume=true` continuing from step 1250 to the full 2,000 steps (segments: 48.8 min to ~step 1,419 + 26.1 min resumed); Lightning restored the optimizer/scheduler state, but the dataloader could not be resumed (official warning); strictly speaking, this is not one uninterrupted 2,000-step run.

## 7. Reproduction entry point

```
python code/s25_build_adamson2norman.py          # norman 236-key labels + splits_t2rev
pie prep dataset=replogle label_format=table name=norman_t2rev ...  # -> pie_data/norman_t2rev/preprocessed
python code/s26_rev_eval.py --mode baselines-check  # digit-for-digit baseline reconciliation
pie train experiment=norman2adamson experiment_name=adamson2norman_pie ...  # 2000 steps
pie infer experiment_name=adamson2norman_pie ckpt=last ...   # main table; ckpt=best_auprc is the diagnostic
python code/s26_rev_eval.py --mode pie --pred runs/adamson2norman_pie/infer/test_pred_last.parquet --tag t2rev_last
python code/s27_gears_rev.py                    # GEARS reverse prediction
python code/s26_rev_eval.py --mode gears --npz data/rev_gears_pred_common.npz
python code/s28_coverage_rev.py --src pie_data/sources_t2 --tag t2rev
python code/s29_make_rev_report.py
```
