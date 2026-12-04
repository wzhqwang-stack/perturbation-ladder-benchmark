# -*- coding: utf-8 -*-
"""s26_ruler_bridge.py — 四系证据的论文②口径桥接：全 6,546 面板 + 5,000 基因方差面板。

协议（与 _multiline_models.py 完全同序，seed 149）：
  控制细胞随机取 2,000（不足全取）；每条件细胞 ≤500（超出随机取 500）；
  DE = |均值差| top-20（metrics.de_top_genes；本脚本用逐条件均值复现同一排序）；
  指标 = 论文② metrics.py / appendix_delta_r2.py。

两段任务：
  1) 闸门第二段：从细胞重算全 6,546 面板的 DE 与四头条方法指标，
     对照 multiline_models.json 与 srcweight_results.json（|Δ| ≤ 0.002）。
  2) 桥接：限制到控制细胞方差 top-5,000 基因面板，重算同四方法，
     检验结论对基因面板口径的稳健性。

读盘：X 为 (n_obs, 6546) float32、chunk=(1474,52) 列分块，逐条件 fancy 读极慢，
故按整行块顺序读 + 按条件 reduceat 归并（每行数据只顺序读一次）。
"""
import os
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import anndata as ad

sys.stdout.reconfigure(encoding="utf-8")

PKG = Path(__file__).resolve().parents[2]
SCRIPTS = PKG / "code" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import metrics as M          # noqa: E402
import appendix_delta_r2 as AX  # noqa: E402

LINES_DIR = Path(os.environ.get("FOUR_LINE_PANEL", "D:/AI本地部署/cell-eval2-VCC/F_datasets/lines"))
if not (LINES_DIR / "hepg2.h5ad").exists():
    raise SystemExit(
        f"四系源面板不在包内（6.6 GB，未随投稿包分发）。请设置环境变量 FOUR_LINE_PANEL 指向含 "
        f"hepg2/jurkat/k562/rpe1.h5ad 的目录（来源：Arc State-Replogle-Filtered 公开集合，"
        f"见 Data availability）。当前查找路径：{LINES_DIR}"
    )
OUT = PKG / "supplementary" / "four_line"
W = Path(__file__).resolve().parent
LINES = ["hepg2", "jurkat", "k562", "rpe1"]
SEED, N_CTRL, CAP, N_HVG, TOL = 149, 2000, 500, 5000, 0.002

z = np.load(OUT / "deltas_4lines.npz", allow_pickle=True)
D = {ln: z[f"D_{ln}"] for ln in LINES}
T = {ln: z[f"T_{ln}"] for ln in LINES}
C = {ln: z[f"C_{ln}"] for ln in LINES}
ref_multi = json.loads((OUT / "multiline_models.json").read_text(encoding="utf-8"))
ref_src = json.loads((OUT / "srcweight_results.json").read_text(encoding="utf-8"))


def conditions_and_genes():
    vocab, genes0 = {}, None
    for ln in LINES:
        a = ad.read_h5ad(LINES_DIR / f"{ln}.h5ad", backed="r")
        vocab[ln] = set(x for x in a.obs["condition"].astype(str).unique() if x != "ctrl")
        if genes0 is None:
            genes0 = np.asarray(a.var["gene_name"].astype(str))
        a.file.close()
    return sorted(set.intersection(*vocab.values())), genes0


CONDS, GENES = conditions_and_genes()
n = len(CONDS)
print(f"conds={n} genes={len(GENES)}", flush=True)


def line_means(ln):
    """返回 (ctrl_mean, ctrl_var, cond_mean[n,G])，采样与 _multiline_models.py 同序。带磁盘缓存。"""
    CACHE = W / "cells_cache"
    CACHE.mkdir(exist_ok=True)
    cpath = CACHE / f"cells_{ln}.npz"
    if cpath.exists():
        zz = np.load(cpath)
        print(f"[{ln}] cells cache hit", flush=True)
        return (zz["ctrl_mean"], zz["ctrl_var"], zz["cond_mean"],
                int(zz["n_ctrl"]), int(zz["n_sel"]))
    a = ad.read_h5ad(LINES_DIR / f"{ln}.h5ad", backed="r")
    cond = a.obs["condition"].astype(str).to_numpy()
    genes = np.asarray(a.var["gene_name"].astype(str))
    a.file.close()
    assert list(genes) == list(GENES), "gene order mismatch"

    rng = np.random.default_rng(SEED)
    ci = np.where(cond == "ctrl")[0]
    ctrl_sel = np.sort(rng.choice(ci, min(len(ci), N_CTRL), replace=False))

    # 逐条件选中全局行号（同序消耗 rng）
    sel_rows = []          # global row ids (unsorted order irrelevant)
    sel_cond = []          # condition index per selected row
    for j, cc in enumerate(CONDS):
        idx = np.where(cond == cc)[0]
        if len(idx) > CAP:
            idx = idx[rng.choice(len(idx), CAP, replace=False)]
        sel_rows.append(idx)
        sel_cond.append(np.full(len(idx), j, dtype=np.int32))
    sel_rows = np.concatenate(sel_rows)
    sel_cond = np.concatenate(sel_cond)
    row2j = {int(r): int(j) for r, j in zip(sel_rows, sel_cond)}

    G = len(GENES)
    acc = np.zeros((n, G), dtype=np.float64)
    cnt = np.zeros(n, dtype=np.int64)
    csum = np.zeros(G, dtype=np.float64)
    csq = np.zeros(G, dtype=np.float64)
    ctrl_set = set(int(x) for x in ctrl_sel)

    with h5py.File(LINES_DIR / f"{ln}.h5ad", "r") as f:
        X = f["X"]
        n_obs, _ = X.shape
        B = 4000
        for r0 in range(0, n_obs, B):
            r1 = min(r0 + B, n_obs)
            block = np.asarray(X[r0:r1], dtype=np.float32)
            ids = np.arange(r0, r1)
            # ctrl rows
            cmask = np.array([int(i) in ctrl_set for i in ids], dtype=bool)
            if cmask.any():
                cb = block[cmask].astype(np.float64)
                csum += cb.sum(0)
                csq += (cb ** 2).sum(0)
            # selected condition rows in this block
            smask = np.array([int(i) in row2j for i in ids], dtype=bool)
            if smask.any():
                jj = np.array([row2j[int(i)] for i in ids[smask]], dtype=np.int32)
                vv = block[smask]
                order = np.argsort(jj, kind="stable")
                jj_s, vv_s = jj[order], vv[order]
                b = np.flatnonzero(np.diff(jj_s)) + 1
                parts = np.add.reduceat(vv_s.astype(np.float64), np.r_[0, b], axis=0)
                cids = jj_s[np.r_[0, b]]
                acc[cids] += parts
                np.add.at(cnt, jj_s, 1)
    ctrl_mean = csum / len(ctrl_sel)
    ctrl_var = csq / len(ctrl_sel) - ctrl_mean ** 2
    cond_mean = acc / cnt[:, None]
    np.savez_compressed(cpath, ctrl_mean=ctrl_mean, ctrl_var=ctrl_var,
                        cond_mean=cond_mean, n_ctrl=len(ctrl_sel), n_sel=cnt.sum())
    return ctrl_mean, ctrl_var, cond_mean, int(len(ctrl_sel)), int(cnt.sum())


def de_from_means(ctrl_mean, mean_rows, cols=None):
    if cols is None:
        return M.de_top_genes(ctrl_mean[None, :], mean_rows[None, :], n_top=20)
    return M.de_top_genes(ctrl_mean[cols][None, :], mean_rows[cols][None, :], n_top=20)


def met(pred_delta, tgt, i, de, cols):
    if cols is None:
        pred = C[tgt] + pred_delta
        tm = T[tgt][i]
        ctrl = C[tgt]
        pdl = pred_delta
    else:
        pred = (C[tgt] + pred_delta)[cols]
        tm = T[tgt][i][cols]
        ctrl = C[tgt][cols]
        pdl = pred_delta[cols]
    return {"r2_deg": M.r2_deg(pred, tm, de), "mse_deg": M.mse_top20(pred, tm, de),
            "pearson_deg": M.pearson_deg(pred, tm, de),
            "jaccard": M.jaccard_topk(pdl, tm - ctrl, k=20),
            "dp_de": AX.delta_pearson(pred, tm, ctrl, de)}


results, checks = {}, []
for tgt in LINES:
    print(f"=== {tgt}: reading cells ===", flush=True)
    ctrl_mean, ctrl_var, cond_mean, n_ctrl, n_sel = line_means(tgt)
    hvg = np.sort(np.argsort(-ctrl_var)[:N_HVG])
    print(f"[{tgt}] ctrl={n_ctrl} selected_rows={n_sel} hvg={len(hvg)}", flush=True)

    de_full = np.stack([de_from_means(ctrl_mean, cond_mean[j]) for j in range(n)])
    de_hvg = np.stack([de_from_means(ctrl_mean, cond_mean[j], hvg) for j in range(n)])
    del cond_mean

    perm = np.random.default_rng(7).permutation(n)
    srcs = [l for l in LINES if l != tgt]
    mean_delta_all = np.mean([np.mean(D[s], axis=0) for s in srcs], axis=0)

    # srcw_md_K10 weights (5 reps, seeds 300..304) — full and hvg
    def srcw_weights(cols_mask=None):
        K, store = 10, []
        for rep in range(5):
            rng = np.random.default_rng(300 + rep)
            idx = rng.permutation(n)
            fit = idx[:K]
            Xf = np.stack([D[s][fit] if cols_mask is None else D[s][fit][:, cols_mask]
                           for s in srcs], axis=-1).reshape(-1, len(srcs))
            y = (D[tgt][fit] if cols_mask is None else D[tgt][fit][:, cols_mask]).reshape(-1)
            w = np.linalg.lstsq(Xf, y, rcond=None)[0]
            md = (D[tgt][fit].mean(0) if cols_mask is None else D[tgt][fit].mean(0)[cols_mask])
            Xf2 = np.concatenate([Xf, np.tile(md, len(fit))[:, None]], axis=1)
            w2 = np.linalg.lstsq(Xf2, y, rcond=None)[0]
            store.append((w, w2, md, idx))
        return store

    def eval_all(cols, de_arr, tag):
        out = {}
        groups = {"identity_mean3": [], "random": [], "mean_delta_src": []}
        for j in range(n):
            groups["identity_mean3"].append(met(np.mean([D[s][j] for s in srcs], axis=0), tgt, j, de_arr[j], cols))
            groups["mean_delta_src"].append(met(mean_delta_all, tgt, j, de_arr[j], cols))
            groups["random"].append(met(D[tgt][perm[j]], tgt, j, de_arr[j], cols))
        for g, recs in groups.items():
            d = pd.DataFrame(recs)
            out[g] = {m: round(float(d[m].mean()), 4) for m in d.columns}
        # srcw_md_K10
        recs = []
        for w, w2, md, idx in srcw_weights(cols):
            test = idx[10:]
            for i in test:
                if cols is None:
                    pred = sum(w[j] * D[srcs[j]][int(i)] for j in range(len(srcs))) + w2[-1] * md
                    recs.append(met(pred, tgt, int(i), de_arr[int(i)], cols))
                else:
                    base = sum(w[j] * D[srcs[j]][int(i)][cols] for j in range(len(srcs)))
                    pred_hvg = base + w2[-1] * md
                    pred_full = np.zeros_like(D[tgt][0])
                    pred_full[cols] = pred_hvg
                    recs.append(met(pred_full, tgt, int(i), de_arr[int(i)], cols))
        d = pd.DataFrame(recs)
        out["srcw_md_K10"] = {m: round(float(d[m].mean()), 4) for m in d.columns}
        results.setdefault(tgt, {})[tag] = out
        return out

    full = eval_all(None, de_full, "full6546")
    hv = eval_all(hvg, de_hvg, "hvg5000")

    for meth in ("identity_mean3", "random", "mean_delta_src"):
        for m in ("r2_deg", "dp_de", "jaccard", "pearson_deg"):
            ref = ref_multi[tgt]["table"][meth][m]; got = full[meth][m]
            checks.append({"fold": tgt, "method": meth, "metric": m, "ref": ref, "got": got,
                           "delta": round(abs(ref - got), 6), "pass": abs(ref - got) <= TOL})
    for m in ("r2_deg", "dp_de", "jaccard"):
        ref = ref_src[tgt]["srcw_md_K10"][m]; got = full["srcw_md_K10"][m]
        checks.append({"fold": tgt, "method": "srcw_md_K10", "metric": m, "ref": ref, "got": got,
                       "delta": round(abs(ref - got), 6), "pass": abs(ref - got) <= TOL})
    print(json.dumps({tgt: {"full": full, "hvg5000": hv}}, ensure_ascii=False), flush=True)

fails = [c for c in checks if not c["pass"]]
report = {"tolerance": TOL, "n_checks": len(checks), "n_fail": len(fails),
          "max_delta": max(c["delta"] for c in checks),
          "status": "PASS" if not fails else "FAIL",
          "hvg_definition": f"top-{N_HVG} variance genes in the {N_CTRL}-cell control subsample",
          "results": results, "checks": checks}
W = Path(__file__).resolve().parent
(W / "bridge_results.json").write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps({k: report[k] for k in ("status", "n_checks", "n_fail", "max_delta")}, ensure_ascii=False))
if fails:
    print(json.dumps(fails[:8], ensure_ascii=False, indent=1))
print("BRIDGE_DONE", flush=True)
