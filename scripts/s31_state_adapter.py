# -*- coding: utf-8 -*-
"""s31_state_adapter.py — 把我们契约 h5ad 转成 Arc STATE `tx` 管线格式并做格式验收。

STATE(arc-state 0.11.1) 的 tx 管线默认要求：
  data.kwargs.pert_col      = gene        （扰动标签）
  data.kwargs.batch_col     = gem_group   （批次）
  data.kwargs.cell_type_key = cell_type
  data.kwargs.control_pert  = DMSO_TF     （配合 map_controls=true）
  preprocess_train --adata A --output B --num_hvgs N

本脚本只做「格式转换 + 验收」，不训练、不评测。真实评测需接 tx train / tx predict /
tx infer，并按本文的 DE 标尺（top-20 by |mean diff|，共享 control 子样本）计算
R²(DE)/Pearson/Jaccard——这一步尚未完成，见 RUNBOOK「STATE 第 4 引擎」节。
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np

PKG = Path(__file__).resolve().parents[2]
CONTRACTS = PKG / "data_contracts"
OUT = PKG / "supplementary" / "four_line"


def perturbed_label(cond: str) -> str:
    """'AHR+ctrl' -> 'AHR'；'ctrl' -> '' （控制组）。"""
    c = str(cond).strip()
    if c.lower() in ("ctrl", "control", "dmso_tf", "none", ""):
        return ""
    parts = [p for p in c.split("+") if p.strip().lower() not in ("ctrl", "control")]
    return "+".join(parts) if parts else ""


def convert(dataset: str, num_hvgs: int, cell_type: str, drop_n: int | None):
    src = CONTRACTS / f"{dataset}.h5ad"
    a = ad.read_h5ad(src)
    cond = a.obs["condition"].astype(str).values
    labels = np.array([perturbed_label(c) for c in cond], dtype=object)

    a.obs["gene"] = np.where(labels == "", "DMSO_TF", labels)
    a.obs["cell_type"] = cell_type
    a.obs["gem_group"] = "0"
    a.obs["condition_raw"] = cond

    if drop_n is not None and drop_n > 0 and a.n_obs > drop_n:
        rng = np.random.default_rng(149)
        keep = np.sort(rng.choice(a.n_obs, size=drop_n, replace=False))
        a = a[keep].copy()

    dst = OUT / f"_state_{dataset}_train.h5ad"
    a.write_h5ad(dst)
    stats = {
        "dataset": dataset,
        "n_cells": int(a.n_obs),
        "n_genes": int(a.n_vars),
        "n_pert_labels": int(len(set(a.obs["gene"])) - 1),
        "control_label": "DMSO_TF",
        "control_cells": int((a.obs["gene"] == "DMSO_TF").sum()),
        "obs_cols": ["gene", "cell_type", "gem_group", "condition_raw"],
        "num_hvgs_requested": num_hvgs,
        "output": str(dst),
    }
    print(json.dumps(stats, ensure_ascii=False, indent=2))
    return dst, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="norman")
    ap.add_argument("--num-hvgs", type=int, default=2000)
    ap.add_argument("--cell-type", default="K562")
    ap.add_argument("--drop-n", type=int, default=20000,
                    help="截断细胞数以做快速格式验收；0 表示全量")
    args = ap.parse_args()
    dst, stats = convert(args.dataset, args.num_hvgs, args.cell_type, args.drop_n)
    (OUT / "_state_adapter_stats.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n转出: {dst}")


if __name__ == "__main__":
    main()
