# -*- coding: utf-8 -*-
"""s25_gate_loo4.py — 四系 LOO 结果的缓存复现闸门（论文② D12–D15 折入 Step 1 前置）。

锚定对象：multiline_models.json（它构建了 deltas_4lines.npz 缓存，自洽可复现）
           + srcweight_results.json（srcw_md_K10）。
旁证：更早的 loo4_results.json 是独立一次运行，仅记录其与本复算的差值（不作为门限）。

判定：每个方法每个折的 r2_deg / dp_de / jaccard / pearson_deg 与归档值 |Δ| ≤ 0.002 → PASS。
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

PKG = Path(__file__).resolve().parents[2]
SCRIPTS = PKG / "code" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import metrics as M          # noqa: E402
import appendix_delta_r2 as AX  # noqa: E402

OUT = PKG / "supplementary" / "four_line"
LINES = ["hepg2", "jurkat", "k562", "rpe1"]
TOL = 0.002

z = np.load(OUT / "deltas_4lines.npz", allow_pickle=True)
D = {ln: z[f"D_{ln}"] for ln in LINES}
T = {ln: z[f"T_{ln}"] for ln in LINES}
C = {ln: z[f"C_{ln}"] for ln in LINES}
DEs = z["DE"].item()
n = D[LINES[0]].shape[0]

ref_multi = json.loads((OUT / "multiline_models.json").read_text(encoding="utf-8"))
ref_src = json.loads((OUT / "srcweight_results.json").read_text(encoding="utf-8"))
ref_loo = json.loads((OUT / "loo4_results.json").read_text(encoding="utf-8"))


def met(pred_delta, tgt, i):
    pred = C[tgt] + pred_delta
    tm, de = T[tgt][i], DEs[tgt][i]
    return {"r2_deg": M.r2_deg(pred, tm, de), "mse_deg": M.mse_top20(pred, tm, de),
            "pearson_deg": M.pearson_deg(pred, tm, de),
            "jaccard": M.jaccard_topk(pred_delta, tm - C[tgt], k=20),
            "dp_de": AX.delta_pearson(pred, tm, C[tgt], de)}


computed, checks, loo_spread = {}, [], []
for tgt in LINES:
    srcs = [l for l in LINES if l != tgt]
    groups = {"identity_mean3": [], "random": [], "mean_delta_src": []}
    perm = np.random.default_rng(7).permutation(n)
    gmean = {s: np.mean(D[s], axis=0) for s in srcs}
    mean_delta_all = np.mean([gmean[s] for s in gmean], axis=0)
    for j in range(n):
        groups["identity_mean3"].append(met(np.mean([D[s][j] for s in srcs], axis=0), tgt, j))
        groups["mean_delta_src"].append(met(mean_delta_all, tgt, j))
        groups["random"].append(met(D[tgt][perm[j]], tgt, j))

    K = 10
    recs = []
    for rep in range(5):
        rng = np.random.default_rng(300 + rep)
        idx = rng.permutation(n)
        fit, test = idx[:K], idx[K:]
        Xf = np.stack([D[s][fit] for s in srcs], axis=-1).reshape(-1, len(srcs))
        y = D[tgt][fit].reshape(-1)
        w = np.linalg.lstsq(Xf, y, rcond=None)[0]
        md = D[tgt][fit].mean(0)
        Xf2 = np.concatenate([Xf, np.tile(md, len(fit))[:, None]], axis=1)
        w2 = np.linalg.lstsq(Xf2, y, rcond=None)[0]
        for i in test:
            pred = sum(w[j] * D[srcs[j]][int(i)] for j in range(len(srcs)))
            recs.append(met(pred + w2[-1] * md, tgt, int(i)))
    df = pd.DataFrame(recs)

    tbl = {}
    for g in ("identity_mean3", "random", "mean_delta_src"):
        d = pd.DataFrame(groups[g])
        tbl[g] = {m: round(float(d[m].mean()), 4) for m in d.columns}
    tbl["srcw_md_K10"] = {m: round(float(df[m].mean()), 4) for m in df.columns}
    computed[tgt] = tbl

    for meth in ("identity_mean3", "random", "mean_delta_src"):
        for m in ("r2_deg", "dp_de", "jaccard", "pearson_deg"):
            ref = ref_multi[tgt]["table"][meth][m]
            got = tbl[meth][m]
            checks.append({"fold": tgt, "method": meth, "metric": m, "ref": ref,
                           "got": got, "delta": round(abs(ref - got), 6),
                           "pass": abs(ref - got) <= TOL})
            loo_spread.append({"fold": tgt, "method": meth, "metric": m,
                               "value": got, "loo4": ref_loo[tgt]["metrics"][meth][m],
                               "delta_vs_loo4": round(abs(ref_loo[tgt]["metrics"][meth][m] - got), 6)})
    for m in ("r2_deg", "dp_de", "jaccard"):
        ref = ref_src[tgt]["srcw_md_K10"][m]
        got = tbl["srcw_md_K10"][m]
        checks.append({"fold": tgt, "method": "srcw_md_K10", "metric": m, "ref": ref,
                       "got": got, "delta": round(abs(ref - got), 6),
                       "pass": abs(ref - got) <= TOL})
    print(f"[{tgt}] gate checked", flush=True)

fails = [c for c in checks if not c["pass"]]
report = {"tolerance": TOL, "n_checks": len(checks), "n_fail": len(fails),
          "max_delta": max(c["delta"] for c in checks),
          "status": "PASS" if not fails else "FAIL",
          "anchor": "multiline_models.json (cache owner) + srcweight_results.json",
          "loo4_duplicate_archive": {
              "note": "earlier independent run; informational only",
              "max_delta_vs_recomputed": max(x["delta_vs_loo4"] for x in loo_spread),
              "n_cells_over_0.002": sum(1 for x in loo_spread if x["delta_vs_loo4"] > 0.002)},
          "computed": computed, "checks": checks, "loo4_spread": loo_spread}
W = Path(__file__).resolve().parent
(W / "gate_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps({k: report[k] for k in ("status", "n_checks", "n_fail", "max_delta")}, ensure_ascii=False))
print(json.dumps(report["loo4_duplicate_archive"], ensure_ascii=False))
if fails:
    print(json.dumps(fails[:10], ensure_ascii=False, indent=1))
print("GATE_DONE", flush=True)
