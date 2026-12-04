# -*- coding: utf-8 -*-
"""s27_make_S7.py — 由归档 JSON 直接生成 Table S7（四系结果 + HVG 桥接），避免手抄。

输入：multiline_models.json（缓存自洽归档）、srcweight_results.json、
      scgen_multiline.json、bridge_results.json（s26 输出）
输出：S7_four_line_results.md
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
W = Path(__file__).resolve().parent
OUT = Path(r"D:\资料\课题\虚拟细胞\cki\论文②\论文②投稿包\supplementary\four_line")
LINES = ["hepg2", "jurkat", "k562", "rpe1"]
NAME = {"hepg2": "HepG2", "jurkat": "Jurkat", "k562": "K562", "rpe1": "RPE1"}

multi = json.loads((OUT / "multiline_models.json").read_text(encoding="utf-8"))
srcw = json.loads((OUT / "srcweight_results.json").read_text(encoding="utf-8"))
scgen = json.loads((OUT / "scgen_multiline.json").read_text(encoding="utf-8"))
bridge = json.loads((W / "bridge_results.json").read_text(encoding="utf-8"))


def f3(x):
    return f"{x:.3f}"


def best_single(tgt):
    cands = {k: multi[tgt]["table"][k] for k in multi[tgt]["table"] if k.startswith("identity_") and k != "identity_mean3"}
    k = max(cands, key=lambda kk: cands[kk]["r2_deg"])
    return k.replace("identity_", ""), cands[k]


rows_a, rows_b = [], []
for meth, label in [("identity_mean3", "identity_mean3 (multi-source)"),
                    ("__best__", "identity_best (one source)"),
                    ("random", "random permutation"),
                    ("mean_delta_src", "mean source delta"),
                    ("__srcw__", "srcw_md_K10 (4-parameter calibration)"),
                    ("__scgen__", "scGen (3-source retrain)")]:
    if meth == "__best__":
        names = [best_single(t)[0] for t in LINES]
        vals = [best_single(t)[1]["r2_deg"] for t in LINES]
        dps = [best_single(t)[1]["dp_de"] for t in LINES]
        label = "identity_best (single source: " + "/".join(NAME[n] + "" for n in names) + ")"
    elif meth == "__srcw__":
        vals = [srcw[t]["srcw_md_K10"]["r2_deg"] for t in LINES]
        dps = [srcw[t]["srcw_md_K10"]["dp_de"] for t in LINES]
    elif meth == "__scgen__":
        vals = [scgen[t]["scgen_3src"]["r2_deg"] for t in LINES]
        dps = [scgen[t]["scgen_3src"]["dp_de"] for t in LINES]
    else:
        vals = [multi[t]["table"][meth]["r2_deg"] for t in LINES]
        dps = [multi[t]["table"][meth]["dp_de"] for t in LINES]
    rows_a.append(f"| {label} | " + " | ".join(f3(v) for v in vals) + " |")
    rows_b.append(f"| {label} | " + " | ".join(f3(v) for v in dps) + " |")

# few-shot sweep
sweep_rows = []
for K in (10, 25, 50, 100):
    vals = [srcw[t][f"srcw_md_K{K}"]["r2_deg"] for t in LINES]
    sweep_rows.append(f"| K = {K} | " + " | ".join(f3(v) for v in vals) + " |")
w_rows = []
for t in LINES:
    ws = srcw[t]["weights_K10"]["mean"]
    srcs = [l for l in LINES if l != t]
    w_rows.append(f"| {NAME[t]} | " + " | ".join(f"{w:.2f}" for w in ws) + f" | {', '.join(NAME[s] for s in srcs)} |")

# bridge (HVG vs full)
br_rows = []
for meth, label in [("identity_mean3", "identity_mean3"), ("random", "random permutation"),
                    ("mean_delta_src", "mean source delta"), ("srcw_md_K10", "srcw_md_K10")]:
    cells = []
    for t in LINES:
        hv = bridge["results"][t]["hvg5000"][meth]["r2_deg"]
        fu = bridge["results"][t]["full6546"][meth]["r2_deg"]
        cells.append(f"{hv:.3f} / {fu:.3f}")
    br_rows.append(f"| {label} | " + " | ".join(cells) + " |")

dps_hvg = []
for meth, label in [("identity_mean3", "identity_mean3"), ("random", "random permutation"),
                    ("mean_delta_src", "mean source delta"), ("srcw_md_K10", "srcw_md_K10")]:
    cells = []
    for t in LINES:
        hv = bridge["results"][t]["hvg5000"][meth]["dp_de"]
        fu = bridge["results"][t]["full6546"][meth]["dp_de"]
        cells.append(f"{hv:.3f} / {fu:.3f}")
    dps_hvg.append(f"| {label} | " + " | ".join(cells) + " |")

md = f"""# Table S7. Four-line leave-one-line-out results (638 shared conditions per fold)

Companion to Section 3.8; design, sampling and protocol alignment in Table S6. All values are reproducible from the frozen delta cache (`s25_gate_loo4.py`, 60/60 checks, maximum deviation 0.0000); the earlier duplicate archive `loo4_results.json` differs from both by ≤ 0.007 in 9 of 60 cells (Table S6.5).

## S7A. R² on top-20 DE genes, full 6,546-gene panel

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(rows_a)}

## S7B. Delta-Pearson on top-20 DE genes, full panel

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(rows_b)}

## S7C. Few-shot calibration sweep (srcw_md, R²(DE)) and fitted source weights at K = 10

| K | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(sweep_rows)}

| Fold (target) | w₁ | w₂ | w₃ | sources (in order) |
|---|---|---|---|---|
{chr(10).join(w_rows)}

Weights are least-squares coefficients on the three source deltas fitted on K = 10 target conditions (five draws, seeds 300–304; `mean_delta` term = mean target delta of the fit conditions). The calibration is a four-parameter probe, not a new engine.

## S7D. Panel bridge: top-5,000 variance genes vs the full panel (R²(DE) / delta-Pearson(DE), HVG / full)

| Method | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(br_rows)}

| Method (delta-Pearson) | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(dps_hvg)}

HVG definition: top-5,000 genes by variance in the 2,000-cell control subsample of each target line; DE genes were re-selected within the restricted panel (same |mean difference| rule and sampling). This is the closest available analogue of the per-dataset ≈5,000-gene contracts of the main text; it is an internal robustness bridge, not a replication of the T1/T2 panels.
"""
(W / "S7_four_line_results.md").write_text(md, encoding="utf-8")
print("S7 written:", len(md), "chars")
print("bridge status:", bridge["status"], "checks:", bridge["n_checks"], "fail:", bridge["n_fail"])
