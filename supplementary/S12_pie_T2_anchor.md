# Table S12. PIE T2 forward (norman → adamson, zero-overlap perturbation vocabulary): can knowledge-source conditioning break "no engine transfers"?

> **Script path note**: `code/...` in this table refers to the research-period standalone workspaces `_pie_ladder/code/` or `_state_ladder/code/` (see `PILOT_SCRIPTS_NOTE.md`), not the repository-root `scripts/`; the frozen artifacts are archived and can be re-checked without re-running.

- Engine: arc-pie 1.0.1 (`pie train` / `pie infer`, no alternative implementation used); training uses norman only, and testing covers all 86 adamson perturbation conditions
- Training: 2,000 steps, batch 16, bf16, seed 149, single RTX 5060 Ti 16 GB (63.2 min, 07:20-08:24; nvidia-smi peak 15,456 MiB / 16,311); best ckpt @ step 1000 (seed 149)
- Knowledge sources: esm2 / string_space / depmap_gene_effect / perturbation_text / context_text + gene_text; the T2-specific source key set = norman 230 ∪ adamson 86 (embeddings copied verbatim from the official sources, see §2)
- Evaluation: the paper's implementation (per-condition true mean vs predicted mean, DE = top-20 |mean difference|, ctrl subsample n=2,000, ≤500 cells per condition, rng 149, centered R², Jaccard@20); gene space = the 1,731 genes of norman∩adamson

## 0. One-sentence conclusion

**Not broken.** Under PIE's as-deployed protocol (adamson ctrl + predicted delta), R²(DE) over the 86 conditions is **+0.3746**, which is +1.47 above GEARS's -1.0960, **but below the zero-information control passthrough (+0.3985) and all of the paper's baselines** (linear 0.399 / mean 0.413 / random 0.631). Placing the two engines on the same control anchor and looking only at the perturbation effect, PIE +0.3746 vs GEARS +0.3720, a tie. The knowledge sources covered 82/86 of the unseen perturbed genes, yet bought no transferable perturbation effect; "no engine transfers under a zero-overlap vocabulary" still holds in substance (the engines are worse than borrowing a real delta/control).

The three readings that must be kept apart:

| Reading | PIE | GEARS | Note |
|---|---|---|---|
| A. as-deployed (each engine's own output convention) | **+0.3746** | -1.0960 | PIE = adamson ctrl + delta; GEARS = absolute expression (implicit anchor norman) |
| B. same-anchor (both hung on adamson ctrl, comparing delta only) | +0.3746 | +0.3720 | removes the control-level difference |
| C. forced-norman-anchor (PIE also anchored to norman) | -1.1127 | -1.0960 | what PIE looks like once it loses the target ctrl |
| Reference: control passthrough (mean_passthrough) | +0.3985 | +0.3918 | zero-information baseline, same subsample |

The +1.47 of reading A comes almost entirely from one item, "PIE gets the target dataset's control means" (under reading B the two tie); reading C shows that once PIE is also anchored at the training-side level it drops to -1.1127, the same disease as GEARS.

## 1. Evaluation self-check (prove the ruler first, then report scores)

### 1.1 Recomputing the T2 baselines with the same implementation (bit-level reconciliation)

| Method | recomputed here, R²(DE) | archived metrics.json | abs diff | n |
|---|---|---|---|---|
| linear_transfer | 0.4020430463 | 0.4020430463 | 0.0e+00 | 86 |
| mean_passthrough | 0.4066288224 | 0.4066288224 | 0.0e+00 | 86 |
| random | 0.6316996456 | 0.6316996456 | 0.0e+00 | 86 |

All three methods have abs diff of 0.0 (86 conditions, 1,731 genes, the same rng sequence): gene space, ctrl subsample, cell cap, DE rule, centered R² and Jaccard all match the submission-package implementation digit-for-digit. **The ruler is fine.**

### 1.2 GEARS T2 forward recomputation

The submission package's `results_runs` contains **no** GEARS T2 run directory (only the baselines' T2 runs; briefing #06 records the gears T2 v2–v4 directories as failed/empty). We therefore recomputed with the only archived norman s149 GEARS model (`gears_norman_T3-simulation_s149_r20261030-232742-82a2/gears_model`), using the T2-branch logic of `run_gears_t1.py`:

| Item | Value |
|---|---|
| Feasible conditions (perturbed gene ∈ model.pert_list) | 81/86 |
| R²(DE) (absolute; s16 self-check, 81-condition sampling stream) | **-1.0816** ± 0.766 |
| Pearson(DE) | +0.5584 |
| Jaccard@20 (absolute protocol, includes the control offset) | 0.1200 |
| Paper per-seed record | [-0.348, -1.012, -0.974] (n=[7, 81, 81]), cross-seed -0.7794±0.374 |

The recomputed value falls within the range of the paper's two n=81 seeds (−1.012 / −0.974, differences -0.070 / -0.108); **this is not a digit-for-digit reproduction**: the archive holds only the canonical T3 model, and that year's T2 run directory and split are no longer in the package, so the vocabulary yields 81 feasible conditions rather than seed-149's 7. Direction, magnitude, and the "negative value" conclusion agree; two independent recomputations give -1.0816 / −1.0828 (same model, same code, difference 0.001). **Sampling-stream protocol note (2026-12-22)**: the s16 self-check loops over only the 81 feasible conditions (advancing the rng(149) stream 81 times), whereas the PIE main evaluation s17 and the delta diagnostic s24 loop over all 86 conditions (advancing the stream 86 times), so the same condition draws a different cell subsample under the two streams. The 86-stream GEARS absolute mean of s24 is **-1.0960** (per-condition max|diff| over the 81 conditions = 0.574); §0/§3.2/§4/§5 of this document use the 86-stream -1.0960 consistently when compared side-by-side with PIE (the same stream as the §3.4 per-condition pairing), and the s16 -1.0816 is retained only as a code self-check record.

## 2. Knowledge-source coverage (does PIE really "see" the unseen genes)

The 86 adamson perturbed genes were looked up key-by-key against the four perturbation-level knowledge sources (using the model's actual table-lookup `key_to_row`, not the primary-key list in the meta):

| Source | as-is local sources (key set = norman 230) | T2 union sources (norman 230 ∪ adamson 86) |
|---|---|---|
| esm2 | 0/86 (n_keys 227) | 75/86 (n_keys 302) |
| string_space | 0/86 (n_keys 228) | 75/86 (n_keys 303) |
| depmap_gene_effect | 0/86 (n_keys 226) | 75/86 (n_keys 301) |
| perturbation_text | 0/86 (n_keys 161) | 68/86 (n_keys 229) |
| gene_text (output-side gene axis) | 1731/1731 | 1731/1731 |

- **Key fact 1**: the local sources adapted by `s06` truncate the official PIE_sources to norman's 230 perturbation keys, and the 86 adamson perturbed genes hit **0/86**. Running T2 directly on them, PIE has only the NO_SOURCE mask token for every test perturbation, and the prediction degrades to a context-only mean; that is not a test of "knowledge-source conditioning".
- **Key fact 2**: after rebuilding the T2-specific sources (`s19`, union key set, embeddings copied verbatim from the official sources, zero fitting), esm2 / string_space / depmap_gene_effect each reach 75/86 and perturbation_text 68/86; **≥1 source hits 82/86**, all four sources hit 61/86, and all four sources miss for **4/86**.
- All four sources missing (PIE can only give a context-only prediction): ATP5B, SARS, SLMO2, SRPR. Mechanism self-check: the delta predictions of these four conditions have pairwise max|diff| = 0.0e+00 (= 0, confirming that there is no perturbation information).
- The training side is unchanged: norman's 230 keys are retained verbatim in the same batch of sources; gene_text still covers the 5,045-gene axis (3,417 with text + 1,628 zero-filled, same as the T3 round); the delta_p grid is still 19 bins / max 0.813, consistent with T3.

## 3. Main results (the paper's protocol, six metrics)

### 3.1 All 86 conditions

| Method | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(mean profile) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE (as-deployed)** | **+0.3746** | +0.8362 | 0.4117 | 0.0735 | 0.9842 | 0.1080 | 86 |
| PIE (forced norman anchor, diagnostic) | -1.1127 | +0.5618 | 1.3454 | 0.1094 | 0.9276 | 0.1080 | 86 |
| ctrl-mimic (= mean_passthrough, same subsample) | +0.3985 | +0.8377 | – | 0.0000 | – | – | 86 |
| linear_transfer (paper, n=86) | +0.3989 | 0.8478 | – | 0.0963 | – | – | 86 |
| mean_passthrough (paper, n=86) | +0.4132 | 0.8429 | – | 0.0000 | – | – | 86 |
| random permutation (paper, n=86) | +0.6307 | 0.8908 | – | 0.2628 | – | – | 86 |
| GEARS (paper cross-seed, mean n 56) | -0.7794±0.374 | – | – | 0.1131 | – | – | 7/81/81 |

For PIE, Jaccard/cosine are shape metrics of "delta vs the true delta"; for GEARS (absolute output) their frame of reference includes the control offset, and the two are not directly comparable. For the same-anchor Jaccard see §3.3.

### 3.2 Aligned to the GEARS feasible subset (the same 81 conditions)

| Method | R²(DE) | Pearson(DE) | MSE(DE) | Jaccard@20 | cosine(mean profile) | AUPRC(DE@20) | n |
|---|---|---|---|---|---|---|---|
| **PIE (as-deployed)** | **+0.3686** | +0.8353 | 0.4195 | 0.0758 | 0.9840 | 0.1087 | 81 |
| PIE (forced norman anchor) | -1.0985 | +0.5618 | 1.3520 | 0.1110 | 0.9274 | 0.1087 | 81 |
| **GEARS (recomputed on this machine, absolute; 86-condition sampling stream)** | **-1.0960** | +0.5584 | – | 0.1200 | – | – | 81 |
| GEARS (same anchor: delta hung on adamson ctrl) | +0.3720 | – | – | 0.0506 | – | – | 81 |
| ctrl-mimic (same conditions) | +0.3918 | +0.8369 | – | 0.0000 | – | – | 81 |

### 3.3 Quality of the engines' "implied delta" (details of reading B)

Engine delta: PIE outputs `delta_p_pred` directly; GEARS uses `pred − norman ctrl mean` (training-side anchor). Both are hung on the **adamson** ctrl to compute the metrics, examining only the perturbation effect.

| Engine | n | ‖pred delta‖ | magnitude ratio (pred/true) | cos(delta) | Jaccard@20 (same anchor) | same-anchor R²(DE) |
|---|---|---|---|---|---|---|
| PIE | 86 | 2.866 | 0.69 | +0.1696 | 0.0735 | +0.3746 |
| GEARS | 81 | 1.960 | 0.46 | +0.2427 | 0.0506 | +0.3720 |

- The true deltas have a mean norm of 4.499; both engines **underestimate the magnitude** (PIE 0.69×, GEARS 0.46×).
- Same-anchor R²: PIE +0.3746 vs GEARS +0.3720, a tie; **both are below their own ctrl-mimic (+0.3985 on all 86 / +0.3918 on the same 81 conditions)**: in the R²(DE) sense, both engines' deltas are worse than "doing nothing". On same-anchor Jaccard, PIE 0.0735 is slightly above GEARS 0.0506, and on cos GEARS is slightly higher (+0.24 vs +0.17); each engine takes one metric, and neither dominates.

### 3.4 Per-condition pairing with GEARS (the same cell subsamples)

| Item | Value |
|---|---|
| Paired conditions | 81 |
| PIE (as-deployed) wins per-condition over GEARS (absolute) | 76/81 |
| Mean difference (as-deployed) | +1.4645 |
| Paired mean difference (same anchor: PIE as-deployed − GEARS same-anchor) | -0.0034 |
| PIE as-deployed median R² | 0.5192 (72/81 conditions >0) |
| GEARS absolute median R² | -1.1777 (7/81 conditions >0) |

### 3.5 Split by whether the perturbed gene has a knowledge-source representation (mechanistic attribution)

| Subset | n | R²(DE) as-deployed | R²(DE) forced-norman | ctrl-mimic |
|---|---|---|---|---|
| has ≥1 perturbation source | 82 | +0.3850 | -1.1022 | +0.4086 |
| all four sources missing (context-only) | 4 | +0.1596 | -1.3276 | +0.1901 |

## 4. Direct comparison against GEARS −0.779

| Comparison | PIE | GEARS | Δ(PIE−GEARS) |
|---|---|---|---|
| as-deployed (each engine's own output convention) | +0.3746 | -1.0960 (recomputed on this machine, n=81, 86-condition sampling stream) | +1.4705 |
| same-anchor (both hung on adamson ctrl; difference of means) | +0.3746 | +0.3720 | +0.0026 |
| forced-norman-anchor (each on its training-side anchor) | -1.1127 | -1.0960 | -0.0167 |
| paper cross-seed reference (GEARS can only be evaluated on the feasible subset) | +0.3746 | -0.7794 (mean n 56) | +1.1540 |

## 5. Verdict and interpretation

**Not broken**. Verdict rule (declared first): the as-deployed R²(DE) governs; >0 and above the highest of the three baselines (random 0.631) → broken; >0 and ≥ the control passthrough → partial; otherwise (≤0, or below the control passthrough, i.e. the perturbation component is worse than doing nothing) → not broken.

1. **The sign changed, but it is not transfer**: PIE +0.3746 is positive and GEARS -1.0960 is negative; this +1.47 comes from "PIE's output is ctrl + delta and it can get adamson's control means". Compared on the same anchor (§3.3), PIE +0.3746 vs GEARS +0.3720, a tie.
2. **It does not even beat the zero-information baseline**: the control passthrough on the same subsample is +0.3985 (paper mean 0.4132, linear 0.3989, random 0.6307); PIE is +0.3746. The engine delta is a net negative contribution (same-anchor R² below the ctrl-mimic).
3. **Coverage is not the explanation**: 82/86 of the perturbed genes have at least one knowledge-source embedding, and 61/86 have all four sources; the with-source group scores +0.3850 vs +0.1596 for the without-source group (those 4 conditions are harder to begin with, with a ctrl-mimic of only +0.1901); the key point is that within each subset, both groups' deltas fall short of their own ctrl-mimic (+0.3850 < +0.4086; +0.1596 < +0.1901). The knowledge sources supplied representations, not transferable **effects**.
4. **The same disease**: once PIE is also anchored at norman's level (reading C), it drops to -1.1127, the same order as GEARS's -1.0960. Both engines lack "cross-study effect magnitude + direction"; the only difference is whose control anchor they get.

## 6. Limitations

1. The gene space is the 1,731 genes of norman∩adamson (data-determined: the adamson contract has 5,060 genes and its intersection with norman is 1,731). GEARS's T2 is also evaluated in the same space, so the two are comparable; PIE's native 5,045-gene axis has no ground truth on adamson.
2. GEARS's −0.779 is a cross-seed mean (n=7/81/81); on this machine only the archived T3 model is available for recomputation, reaching n=81 at -1.0960 (86-condition sampling stream, the same stream as PIE); a digit-for-digit alignment is impossible, and this document takes the same-conditions recomputation as authoritative.
3. A single training seed (149); no seed variance on the PIE side. Best ckpt @ step 1000; last (2000 steps) R²(DE) as-deployed = +0.3171, i.e. overfitting in the final segment (train loss 0.6 / val loss 2.3); conclusions are read from best.
4. 4/86 of the perturbed genes are missing from all four perturbation sources (ATP5B, SARS, SLMO2, SRPR); their predictions contain no perturbation information. This is both a capability boundary of PIE and a coverage boundary of the official source construction.
5. The verdict covers only "whether the no-engine-transfers-under-a-zero-overlap-vocabulary claim is broken"; it does not cover "whether the knowledge sources are useful in other settings" (PIE is effective in the in-distribution T3 setting, see PIE_norman_T3s149_report.md).
6. Side note: runs/norman2adamson_pie_nosrc is a configuration attempt that "switches back to norman-only sources"; pie infer reads only the embedded ckpt config and CLI overrides have no effect, so the outputs are digit-for-digit identical to the main run. It is kept for the record only and must not be read as an ablation result.

## 7. Reproduction entry points

```
python code/s15_build_adamson.py                 # adamson -> PIE input (1,731-gene axis)
pie prep dataset=replogle label_format=table name=adamson ... # -> pie_data/adamson/preprocessed
python code/s19_build_t2_sources.py              # union-key knowledge sources -> pie_data/sources_t2
python code/s18_coverage_adamson.py --src pie_data/sources_t2 --tag t2_union
powershell -File code/s20_run_t2.ps1 -Stage full # train 2000 -> infer -> s17 eval
python code/s17_pie_t2_eval.py --mode baselines-check   # evaluation self-check (bit-level)
python code/s16_gears_t2_selfcheck.py                   # GEARS recomputation + preds dump
python code/s24_engine_delta_diag.py                    # engine delta quality (reading B)
python code/s21_make_t2_report.py                       # this report
```
