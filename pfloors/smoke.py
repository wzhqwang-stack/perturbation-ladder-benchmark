#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""smoke.py：用 200×50 合成数据跑通三件仪器（无 GPU、无网络、无真实数据）。

在包根执行：
  D:\\资料\\课题\\虚拟细胞\\cki\\论文②\\venv\\Scripts\\python.exe code\\pfloors\\smoke.py

全部数字来自 numpy 随机数（seed=0），因此可逐位复现；脚本末尾做 4 项健全性检查，
任一不满足则以非零码退出。
"""
import sys
import time
from pathlib import Path

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pfloors import permutation_floor, split_delta_pearson, vocabulary_audit  # noqa: E402


def _pearson(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    return float(np.corrcoef(x, y)[0, 1])


def main():
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass

    n_cond, n_gene = 200, 50
    rng = np.random.default_rng(0)
    # 共享轴 + 稀疏条件特异效应：地板本身因此携带真实信号（对应正文 §3.6 的共线轴）
    shared = rng.normal(0.0, 0.6, n_gene)
    deltas = shared[None, :] + rng.normal(0.0, 0.5, (n_cond, n_gene))
    for i in range(n_cond):
        idx = rng.choice(n_gene, 10, replace=False)
        deltas[i, idx] += rng.normal(0.0, 1.5, 10)
    de_idx = np.argsort(-np.abs(deltas), axis=1)[:, :20]  # 逐条件 top-20 DE

    print(f"== pfloors smoke: {n_cond} conditions x {n_gene} genes, synthetic, CPU-only ==")

    t0 = time.perf_counter()
    floor = permutation_floor(deltas, de_idx=de_idx, seed=0, n_draws=10, metric="r2_de")
    t_floor = time.perf_counter() - t0
    s = floor["summary"]
    print(f"[1] permutation_floor  n_draws=10  metric=r2_de  ({t_floor:.2f} s)")
    print(
        f"    mean={s['mean']:+.4f}  sd={s['sd']:.4f}  median={s['median']:+.4f}  "
        f"n_valid={s['n_valid']}/{n_cond}"
    )

    n_cells = 200
    ctrl_a = rng.normal(0.0, 1.0, (n_cells, n_gene))
    ctrl_b = rng.normal(0.0, 1.0, (n_cells, n_gene))
    true_delta = deltas[0]
    true_mean = ctrl_a.mean(axis=0) + true_delta
    pred_mean = ctrl_a.mean(axis=0) + 0.85 * true_delta  # 欠拟合 15% 的“好模型”
    de0 = de_idx[0]
    shared = _pearson(
        (pred_mean - ctrl_a.mean(axis=0))[de0], (true_mean - ctrl_a.mean(axis=0))[de0]
    )
    split = split_delta_pearson(pred_mean, true_mean, ctrl_a, ctrl_b, de0)
    print(f"[2] split_delta_pearson  ({n_cells} control cells/side, 20 DE genes)")
    print(f"    shared-control r={shared:.6f}  split r={split:.6f}  gap={shared - split:+.6f}")

    vocab_a = [f"GENE{i}" for i in range(105)] + ["ctrl"]
    vocab_b = [f"ORF{i}" for i in range(86)] + ["ctrl"]
    audit = vocabulary_audit(vocab_a, vocab_b)
    print("[3] vocabulary_audit")
    print(
        f"    n_a={audit['n_a']}  n_b={audit['n_b']}  shared={audit['n_shared']}  "
        f"union={audit['n_union']}  disjoint={audit['disjoint']}"
    )

    checks = [
        ("floor mean in (0, 0.8)", 0.0 < s["mean"] < 0.8),
        ("floor n_valid == n_cond", s["n_valid"] == n_cond),
        ("split r < shared r (控制拆分去掉共享噪声)", split < shared),
        ("vocab disjoint & union == 191", audit["disjoint"] and audit["n_union"] == 191),
    ]
    banned = [m for m in ("torch", "scanpy") if m in sys.modules]
    checks.append(("no torch/scanpy imported", not banned))

    print("")
    for name, ok in checks:
        print(f"    [{'PASS' if ok else 'FAIL'}] {name}")
    passed = sum(1 for _, ok in checks if ok)
    print(f"\n{passed}/{len(checks)} checks passed")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
