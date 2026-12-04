# -*- coding: utf-8 -*-
"""s32_fit_conditions.py -- recover the identity (condition names) of the K=10 fitting sets.

Why this works
--------------
`deltas_4lines.npz` stores D/T/C with 638 rows but no row labels.  The row order was
produced by the panel builder (`multiline_models.py`, not shipped in this package) and
re-derived independently by `s26_ruler_bridge.py:64`:

    return sorted(set.intersection(*vocab.values())), genes0
    vocab[ln] = set(x for x in adata.obs["condition"].astype(str).unique() if x != "ctrl")

i.e. python3 string sort of the intersection of the four per-line condition sets with the
literal "ctrl" removed.  `s26` recomputed every condition mean from the raw h5ad under that
order and reproduced all 60 archived metrics with max_delta = 0.0 (bridge_results.json, PASS),
which is only possible if row i of the npz is exactly CONDS[i].

This script does not rely on that alone.  It
  1) rebuilds CONDS from the four h5ad obs columns (h5py only, no X read) and asserts 638;
  2) proves row identity directly: for sampled conditions with <= 500 cells (so the panel
     mean uses every cell and is deterministic), recompute the mean over all its cells from
     raw X and compare with T_<line>[i]; also compare with the shifted row T_<line>[i+1] as a
     negative control, to show a wrong row order would not reproduce;
  3) reproduces the S7C / s30 draws: rng = default_rng(300+rep); idx = rng.permutation(638);
     fit = idx[:10]; checks them against the fit_idx archived in holdout_results.json;
  4) recomputes the four RPE1 parameters per draw (three source weights + mean-delta term)
     and checks them against holdout_results.json;
  5) writes supplementary/four_line/fit_conditions.json.

Reads raw h5ad in backed/h5py mode only (obs + the few sampled rows of X).  Writes nothing
else; never touches results_runs/ or existing scripts.
"""
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

PKG = Path(__file__).resolve().parents[2]
OUT = PKG / "supplementary" / "four_line"
LINES = ["hepg2", "jurkat", "k562", "rpe1"]
NAME = {"hepg2": "HepG2", "jurkat": "Jurkat", "k562": "K562", "rpe1": "RPE1"}
LINES_DIR = Path(os.environ.get("FOUR_LINE_PANEL", "D:/AI本地部署/cell-eval2-VCC/F_datasets/lines"))
SEED0, K, N_REPS = 300, 10, 5
N_SAMPLE_PER_LINE = 5          # row-identity spot checks per line
ALIGN_TOL = 1e-4               # float32 means, float64 accumulation
CTRL = "ctrl"

for ln in LINES:
    p = LINES_DIR / f"{ln}.h5ad"
    if not p.exists():
        raise SystemExit(
            f"source panel not found: {p}\n"
            f"set FOUR_LINE_PANEL to the directory holding hepg2/jurkat/k562/rpe1.h5ad"
        )

z = np.load(OUT / "deltas_4lines.npz", allow_pickle=True)
D = {ln: z[f"D_{ln}"] for ln in LINES}
T = {ln: z[f"T_{ln}"] for ln in LINES}
C = {ln: z[f"C_{ln}"] for ln in LINES}
n, G = D[LINES[0]].shape
hold = json.loads((OUT / "holdout_results.json").read_text(encoding="utf-8"))
DE_arr = {ln: np.stack([np.asarray(v, dtype=np.int64) for v in z["DE"].item()[ln]])
          for ln in LINES}


def batch_r2(pred, true, de):
    """Same formula as metrics.r2_deg, applied row-wise (as in s30)."""
    x = np.take_along_axis(pred.astype(np.float64), de, axis=1)
    y = np.take_along_axis(true.astype(np.float64), de, axis=1)
    ss_res = ((y - x) ** 2).sum(1)
    ss_tot = ((y - y.mean(1, keepdims=True)) ** 2).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 1.0 - ss_res / ss_tot


# ------------------------------------------------------------------ obs only (no X)
def obs_condition(path):
    """Return (categories, codes) of obs['condition']; h5ad categorical, no X touch."""
    with h5py.File(path, "r") as f:
        g = f["obs"]["condition"]
        if isinstance(g, h5py.Group):                      # categorical
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]]
            codes = np.asarray(g["codes"][:], dtype=np.int64)
        else:                                              # plain string array
            vals = [c.decode() if isinstance(c, bytes) else str(c) for c in g[:]]
            cats = sorted(set(vals))
            lut = {v: i for i, v in enumerate(cats)}
            codes = np.array([lut[v] for v in vals], dtype=np.int64)
    return cats, codes


vocab, codes_of, counts_of, cats_of = {}, {}, {}, {}
for ln in LINES:
    cats, codes = obs_condition(LINES_DIR / f"{ln}.h5ad")
    cats_of[ln], codes_of[ln] = cats, codes
    counts = np.bincount(codes[codes >= 0], minlength=len(cats))
    counts_of[ln] = counts
    vocab[ln] = set(c for c, k in zip(cats, counts) if k > 0 and c != CTRL)
    print(f"[{ln}] categories={len(cats)} conditions(no ctrl)={len(vocab[ln])}", flush=True)

CONDS = sorted(set.intersection(*vocab.values()))
print(f"[panel] shared conditions = {len(CONDS)}  (npz rows = {n})", flush=True)
assert len(CONDS) == n, f"condition order cannot be rebuilt: got {len(CONDS)} names for {n} rows"
idx_of = {c: i for i, c in enumerate(CONDS)}


# ------------------------------------------------------------------ row identity proof
def cond_mean_from_x(ln, cat_name):
    """Mean expression over every cell of one condition, straight from X."""
    cats, codes, counts = cats_of[ln], codes_of[ln], counts_of[ln]
    j = cats.index(cat_name)
    rows = np.sort(np.where(codes == j)[0])
    with h5py.File(LINES_DIR / f"{ln}.h5ad", "r") as f:
        X = f["X"]
        acc = np.zeros(G, dtype=np.float64)
        B = 512
        for r0 in range(0, len(rows), B):
            blk = rows[r0:r0 + B]
            acc += np.asarray(X[blk], dtype=np.float64).sum(0)
    return acc / len(rows), len(rows)


align = []
for ln in LINES:
    counts = counts_of[ln]
    pool = [i for i, c in enumerate(CONDS)
            if counts[cats_of[ln].index(c)] <= 500]
    picks = sorted({pool[int(round(q * (len(pool) - 1)))] for q in
                    np.linspace(0, 1, N_SAMPLE_PER_LINE)}, key=lambda i: i)
    for i in picks:
        c = CONDS[i]
        m, ncell = cond_mean_from_x(ln, c)
        d_aligned = float(np.abs(m - T[ln][i].astype(np.float64)).max())
        j = (i + 1) % n
        d_shift = float(np.abs(m - T[ln][j].astype(np.float64)).max())
        align.append({"line": ln, "row": i, "condition": c, "n_cells": int(ncell),
                      "max_abs_diff_vs_T_row_i": d_aligned,
                      "max_abs_diff_vs_T_row_i_plus_1": d_shift,
                      "aligned": bool(d_aligned <= ALIGN_TOL),
                      "shifted_rejected": bool(d_shift > ALIGN_TOL)})
        print(f"  [{ln}] row {i:3d} {c:<24s} n={ncell:4d} "
              f"|d(T[i])|={d_aligned:.2e}  |d(T[i+1])|={d_shift:.2e}", flush=True)

n_align_ok = sum(a["aligned"] for a in align)
n_shift_ok = sum(a["shifted_rejected"] for a in align)
print(f"[proof] aligned rows {n_align_ok}/{len(align)}; "
      f"shifted control rejected {n_shift_ok}/{len(align)}", flush=True)
if n_align_ok != len(align):
    raise SystemExit("row identity check FAILED -- refusing to name conditions")


# ------------------------------------------------------------------ draws + parameters
def fit_draw(rep, tgt):
    """Reproduce s25/s26/s30: same rng, same fit/test split, same lstsq parameterisation."""
    rng = np.random.default_rng(SEED0 + rep)
    idx = rng.permutation(n)
    fit = idx[:K]
    srcs = [l for l in LINES if l != tgt]
    Xf = np.stack([D[s][fit] for s in srcs], axis=-1).reshape(-1, len(srcs))
    y = D[tgt][fit].reshape(-1)
    w3 = np.linalg.lstsq(Xf, y, rcond=None)[0]
    md = D[tgt][fit].mean(0)
    Xf2 = np.concatenate([Xf, np.tile(md, len(fit))[:, None]], axis=1)
    w4 = np.linalg.lstsq(Xf2, y, rcond=None)[0]
    return idx, fit, srcs, w3, md, w4


def heldout_r2(tgt, srcs, fit, w3, md, w4):
    """R2(DE) on the 628 non-fit conditions, plus the joint-4-parameter counterfactual."""
    test = np.setdiff1d(np.arange(n), fit)
    de = DE_arr[tgt][test]
    pred_mixed = (C[tgt][None, :]
                  + sum(w3[j] * D[srcs[j]][test] for j in range(len(srcs)))
                  + w4[-1] * md[None, :])
    pred_joint = (C[tgt][None, :]
                  + sum(w4[j] * D[srcs[j]][test] for j in range(len(srcs)))
                  + w4[-1] * md[None, :])
    return (float(batch_r2(pred_mixed, T[tgt][test], de).mean()),
            float(batch_r2(pred_joint, T[tgt][test], de).mean()))


folds, idx_agree, w_agree, r2_agree = {}, 0, 0, 0
r2_dmax = 0.0
for tgt in LINES:
    reps_arch = {r["seed"]: r for r in hold["folds"][tgt]["reps"]}
    draws = []
    for rep in range(N_REPS):
        idx, fit, srcs, w3, md, w4 = fit_draw(rep, tgt)
        seed = SEED0 + rep
        a = reps_arch[seed]
        same_idx = [int(x) for x in a["fit_idx"]] == [int(x) for x in fit]
        dw = max(abs(float(a["weights_srcs_order"][j]) - float(w3[j])) for j in range(len(srcs)))
        dm = abs(float(a["w_mean_delta"]) - float(w4[-1]))
        r2_mixed, r2_joint = heldout_r2(tgt, srcs, fit, w3, md, w4)
        dr2 = abs(r2_mixed - float(a["r2_heldout_628"]))
        r2_same = dr2 < 1e-7          # float32 accumulation order; observed max ~5e-9
        r2_dmax = max(r2_dmax, dr2)
        idx_agree += int(same_idx)
        w_agree += int(dw < 1e-6 and dm < 1e-6)
        r2_agree += int(r2_same)
        draws.append({
            "seed": seed,
            "fit_idx": [int(x) for x in fit],
            "fit_conditions": [CONDS[int(x)] for x in fit],
            "sources": [NAME[s] for s in srcs],
            "weights": {NAME[s]: round(float(w3[j]), 6) for j, s in enumerate(srcs)},
            "w_mean_delta": round(float(w4[-1]), 6),
            "weights_3param_srcw_K10": [round(float(v), 6) for v in w3],
            "weights_4param_srcw_md_K10": [round(float(v), 6) for v in w4],
            "prediction_rule": ("delta_hat = sum_j w3[j] * D_src_j + w_mean_delta * md, with md = mean of "
                                "D_target over the ten fit conditions; w3 from the 3-term least squares, "
                                "w_mean_delta the fourth coefficient of the joint 4-term least squares"),
            "fit_idx_matches_holdout_results": bool(same_idx),
            "r2_heldout_628_recomputed": round(r2_mixed, 9),
            "r2_heldout_628_if_joint4_solution": round(r2_joint, 9),
            "params_match_holdout_results": {"max_abs_dw_sources": round(float(dw), 9),
                                             "abs_dw_mean_delta": round(float(dm), 9),
                                             "pass": bool(dw < 1e-6 and dm < 1e-6)},
            "r2_heldout_628": a.get("r2_heldout_628"),
        })
    folds[tgt] = {
        "fold": NAME[tgt],
        "sources": [NAME[l] for l in LINES if l != tgt],
        "n_fit": K, "n_test": int(n - K),
        "draws": draws,
    }
    print(f"[{tgt}] draws rebuilt; fit sets identical across folds: "
          f"{all(d['fit_idx_matches_holdout_results'] for d in draws)}", flush=True)

print(f"[check] fit_idx agreement {idx_agree}/{len(LINES) * N_REPS}, "
      f"param agreement {w_agree}/{len(LINES) * N_REPS}, "
      f"held-out R2 agreement {r2_agree}/{len(LINES) * N_REPS}", flush=True)
if not (idx_agree == w_agree == r2_agree == len(LINES) * N_REPS):
    raise SystemExit("draw reproduction FAILED against holdout_results.json")

EN_SENTENCE = (
    "The ten conditions used to fit the four-parameter calibration are listed by name for "
    "every fold and draw (Section S9.9; fit_conditions.json), so each fitted set can be "
    "traced from the frozen delta matrices back to the source panels and re-fitted without "
    "access to the original row indices."
)

report = {
    "generated_by": "code/scripts/s32_fit_conditions.py",
    "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "purpose": "condition identities for the K=10 fitting sets behind srcw_md_K10 / S7C / S9",
    "n_conditions": n,
    "n_genes": G,
    "line_order": LINES,
    "ordering": {
        "source_of_truth": "supplementary/four_line/deltas_4lines.npz row order",
        "rule": ("CONDS = sorted(set.intersection(*vocab)); "
                 "vocab[line] = {unique obs['condition'] in <line>.h5ad} \\ {'ctrl'}"),
        "rule_in_code": "code/scripts/s26_ruler_bridge.py:64 (builder: multiline_models.py, not shipped)",
        "sort": "python3 str sort (unicode code point), ascending",
        "rebuilt_condition_count": len(CONDS),
        "reproduced_npz_row_count": bool(len(CONDS) == n),
    },
    "row_identity_evidence": {
        "method": ("for conditions with <= 500 cells the panel mean uses every cell, so the "
                   "mean recomputed from raw X is deterministic; compared with T_<line>[row] "
                   "and with the shifted control T_<line>[row+1]"),
        "tolerance": ALIGN_TOL,
        "n_checked": len(align),
        "n_aligned": n_align_ok,
        "n_shifted_rejected": n_shift_ok,
        "bridge_gate": "supplementary/four_line/bridge_results.json: s26 rebuilt all 60 "
                       "metrics from raw h5ad under this order with max_delta = 0.0 (PASS)",
        "checks": align,
    },
    "draw_protocol": {
        "seeds": [SEED0 + r for r in range(N_REPS)],
        "rng": "numpy.random.default_rng(300 + rep); idx = rng.permutation(638); fit = idx[:10]",
        "fit_idx_agreement_with_holdout_results": f"{idx_agree}/{len(LINES) * N_REPS}",
        "parameter_agreement_with_holdout_results": f"{w_agree}/{len(LINES) * N_REPS}",
        "heldout_r2_agreement_with_holdout_results": (f"{r2_agree}/{len(LINES) * N_REPS} "
                                                     f"(tolerance 1e-7; max abs diff {r2_dmax:.2e})"),
        "note": "rng is seeded identically for every fold, so the ten fitting conditions are "
                "the same across folds within a draw",
    },
    "parameterization": {
        "prediction": ("delta_hat = w3[0]*D_s1 + w3[1]*D_s2 + w3[2]*D_s3 + w_mean_delta*md, "
                       "md = mean of D_target over the ten fit conditions"),
        "applied_four_coefficients": ["w3[0]", "w3[1]", "w3[2]", "w_mean_delta"],
        "note": ("the three source weights are the 3-term least-squares solution and w_mean_delta is the "
                 "fourth coefficient of the joint 4-term least-squares solution; the first three "
                 "coefficients of that joint solution are NOT applied. This is exactly what "
                 "s25_gate_loo4.py, s26_ruler_bridge.py and s30_holdout_fold.py do, and what S9.4 lists, "
                 "so the four numbers below reproduce the published held-out R2."),
        "joint4_counterfactual": ("r2_heldout_628_if_joint4_solution gives the R2 that would follow from "
                                  "applying the joint 4-term solution as-is; on RPE1 it is lower than the "
                                  "published value by 0.042-0.063 per draw"),
    },
    "conditions": CONDS,
    "folds": folds,
    "english_sentence_manuscript": EN_SENTENCE,
}

(OUT / "fit_conditions.json").write_text(
    json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"[done] wrote {OUT / 'fit_conditions.json'}", flush=True)
print(json.dumps({"rpe1_seed300": folds["rpe1"]["draws"][0]["fit_conditions"],
                  "rpe1_seed300_weights": folds["rpe1"]["draws"][0]["weights"],
                  "rpe1_seed300_w_mean_delta": folds["rpe1"]["draws"][0]["w_mean_delta"]},
                 ensure_ascii=False, indent=1))
