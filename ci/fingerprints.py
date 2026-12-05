#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ci/fingerprints.py — CPU numeric-kernel fingerprints for cross-machine checks.

The paper's reproducibility claim rests on two CPU-only code paths:

  1. reduction path — ``pfloors.permutation_floor`` (R^2 over the top-20 DE genes)
     and ``pfloors.split_delta_pearson`` (control-split delta-Pearson).  Both are
     pure NumPy reductions: elementwise arithmetic + ``np.sum`` + a final divide.
  2. BLAS path — cosine of a 1,092 x 5,000 delta library against one query delta
     vector (the T4 retrieval geometry), i.e. one ``D @ d`` gemv plus row norms.

The fixtures below are generated in-process from NumPy's PCG64 with fixed seeds
and are *exact binary fractions* (integers / 2**30).  No data file, network call
or libm-dependent random draw enters the inputs, so the same fixture is produced
on every platform; what is compared is bit-exact (``float.hex()`` for scalars,
SHA-256 over the raw little-endian float64 bytes of the whole cosine vector).

Usage
-----
    python ci/fingerprints.py                          # print local values
    python ci/fingerprints.py --write EXPECTED.json    # record local values
    python ci/fingerprints.py --expect EXPECTED.json   # exit 1 on any mismatch
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from pfloors import permutation_floor, split_delta_pearson  # noqa: E402

# --- fixture constants (changing any of them changes the fingerprints) -------
FLOOR_COND, FLOOR_GENE, FLOOR_DE = 96, 1024, 20
SPLIT_CELLS, SPLIT_GENE = 128, 5000
LIB_COND, LIB_GENE = 1092, 5000
BITS = 30                      # dyadic grid: exact in binary64
FLOOR_SEED, FLOOR_DRAWS = 149, 10


def dyadic(seed: int, shape: tuple[int, ...]) -> np.ndarray:
    """Deterministic float64 matrix of exact binary fractions in [-1, 1)."""
    rng = np.random.default_rng(seed)
    hi = 1 << BITS
    ints = rng.integers(-hi, hi, size=shape, dtype=np.int64, endpoint=False)
    return ints.astype(np.float64) / float(hi)


def blas_label() -> str:
    """Best-effort BLAS build label across NumPy versions."""
    try:
        cfg = np.show_config(mode="dicts")
        blas = cfg["Build Dependencies"]["blas"]
        return f"{blas.get('name')} {blas.get('version')} ({blas.get('openblas configuration', '').strip()})"
    except Exception:
        try:
            return str(np.__config__.get_info("blas"))  # NumPy < 2.0
        except Exception:
            return "unknown"


def compute() -> dict:
    # ---- 1a. permutation floor: pure reduction over 20 DE genes ------------
    # Shared axis + condition-specific noise: the structure the floor measures,
    # so the fixture lands in the paper's range instead of near -1.
    axis = dyadic(101, (FLOOR_GENE,))
    deltas = axis[None, :] + 0.95 * dyadic(20261205, (FLOOR_COND, FLOOR_GENE))
    de_idx = np.argsort(-np.abs(deltas), axis=1, kind="stable")[:, :FLOOR_DE]
    floor = permutation_floor(deltas, de_idx=de_idx, seed=FLOOR_SEED,
                              n_draws=FLOOR_DRAWS, metric="r2_de")
    floor_mean = float(floor["summary"]["mean"])

    # ---- 1b. control-split delta-Pearson: reduction over 5,000 genes ------
    ctrl_a = dyadic(11, (SPLIT_CELLS, SPLIT_GENE))
    ctrl_b = dyadic(12, (SPLIT_CELLS, SPLIT_GENE))
    effect = dyadic(101, (SPLIT_GENE,)) + 0.30 * dyadic(13, (SPLIT_GENE,))
    pred_mean = ctrl_b.mean(axis=0) + 0.90 * effect + 0.25 * dyadic(14, (SPLIT_GENE,))
    true_mean = ctrl_a.mean(axis=0) + effect
    split_de = np.argsort(-np.abs(effect), kind="stable")[:FLOOR_DE]
    split_r = float(split_delta_pearson(pred_mean, true_mean, ctrl_a, ctrl_b, split_de))

    # ---- 2. BLAS gemv: 5,000-dimensional cosine vector, hashed ------------
    library = dyadic(149, (LIB_COND, LIB_GENE))
    # Query = attenuated copy of library row 0 + noise: a retrieval-like cosine
    # (~0.4) rather than an orthogonal-random near-zero, which keeps the printed
    # statistic comparable in meaning to the paper's signed-cosine columns.
    query = 0.30 * library[0] + 0.95 * dyadic(150, (LIB_GENE,))
    denom = np.linalg.norm(library, axis=1) * np.linalg.norm(query)
    cos = (library @ query) / denom

    return {
        "floor_mean": floor_mean,
        "floor_mean_hex": floor_mean.hex(),
        "floor_sha256": hashlib.sha256(np.asarray([floor_mean], dtype="<f8").tobytes()).hexdigest(),
        "split_pearson": split_r,
        "split_pearson_hex": split_r.hex(),
        "cos_top1": float(cos[0]),
        "cos_top1_hex": float(cos[0]).hex(),
        "cos_sha256": hashlib.sha256(np.ascontiguousarray(cos, dtype="<f8").tobytes()).hexdigest(),
        "cos_len": int(cos.size),
        "fixture": {
            "floor": {"n_cond": FLOOR_COND, "n_gene": FLOOR_GENE, "de": FLOOR_DE,
                      "seed": FLOOR_SEED, "n_draws": FLOOR_DRAWS},
            "split": {"n_cells": SPLIT_CELLS, "n_gene": SPLIT_GENE, "de": FLOOR_DE},
            "cos": {"n_cond": LIB_COND, "n_gene": LIB_GENE},
        },
        "env": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "machine": platform.machine(),
            "blas": blas_label(),
        },
    }


GATED_KEYS = ("floor_mean_hex", "split_pearson_hex", "cos_sha256")


def main() -> int:
    ap = argparse.ArgumentParser(description="CPU numeric-kernel fingerprints")
    ap.add_argument("--expect", help="JSON recorded by --write; exit 1 on mismatch")
    ap.add_argument("--write", help="record the values computed here")
    ap.add_argument("--json", help="also write the full result to this path")
    a = ap.parse_args()

    res = compute()
    print(f"python  : {res['env']['python']} ({res['env']['machine']})")
    print(f"numpy   : {res['env']['numpy']}")
    print(f"platform: {res['env']['platform']}")
    print(f"blas    : {res['env']['blas']}")
    print(f"floor_mean          = {res['floor_mean']!r}  hex={res['floor_mean_hex']}")
    print(f"floor_mean_sha256   = {res['floor_sha256']}")
    print(f"split_pearson       = {res['split_pearson']!r}  hex={res['split_pearson_hex']}")
    print(f"cos_top1            = {res['cos_top1']!r}")
    print(f"cos_sha256 ({res['cos_len']} dims) = {res['cos_sha256']}")

    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=2), encoding="utf-8")
    if a.write:
        Path(a.write).write_text(json.dumps(res, indent=2), encoding="utf-8")
        print(f"[OK] recorded -> {a.write}")

    if not a.expect:
        return 0
    exp = json.loads(Path(a.expect).read_text(encoding="utf-8"))
    bad = [k for k in GATED_KEYS if res.get(k) != exp.get(k)]
    print("-" * 60)
    for k in GATED_KEYS:
        mark = "PASS" if res.get(k) == exp.get(k) else "FAIL"
        print(f"[{mark}] {k}: got {res.get(k)}")
        if mark == "FAIL":
            print(f"        expected {exp.get(k)}")
    print("-" * 60)
    if bad:
        print(f"{len(GATED_KEYS) - len(bad)}/{len(GATED_KEYS)} bit-identical; MISMATCH={bad}")
        return 1
    print(f"{len(GATED_KEYS)}/{len(GATED_KEYS)} bit-identical to {a.expect}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
