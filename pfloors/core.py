#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""pfloors.core：论文②的三个诊断仪器（参考实现，只依赖 numpy/scipy）。

三件仪器与正文的对应：
  permutation_floor      §2.3 置换基线（"地板镜"）/ §2.4 逐条件指标口径
  split_delta_pearson    §2.5 控制拆分稳健性（Nicol et al. 2026）
  vocabulary_audit       §3.1 与 §2.2 的扰动词表不相交性审计

约定（与 code/scripts/metrics.py 一致）：
  - delta 矩阵形状 (n_cond, n_gene)：行=条件、列=基因；
  - de_idx 可为 1-D（所有条件共用同一把尺子）或 2-D (n_cond, k)（逐条件 DE，
    每行长度必须相同，即 top-k 截齐）；
  - 任一向量在评测基因上方差为 0 时，Pearson / R² 记 NaN；汇总统计只统计有限值。
"""
from __future__ import annotations

import numpy as np
from scipy import stats

__all__ = ["permutation_floor", "split_delta_pearson", "vocabulary_audit"]

_METRICS = ("r2_de", "pearson_de", "mse_de")


# --------------------------------------------------------------------------- #
# 内部工具
# --------------------------------------------------------------------------- #
def _as_matrix(name, arr):
    a = np.asarray(arr, dtype=np.float64)
    if a.ndim != 2:
        raise ValueError(f"{name} must be 2-D (n_cond, n_gene), got shape {a.shape}")
    return a


def _as_vector(name, arr):
    a = np.asarray(arr, dtype=np.float64)
    if a.ndim != 1:
        raise ValueError(f"{name} must be 1-D (n_gene,), got shape {a.shape}")
    return a


def _de_matrix(de_idx, n_cond, n_gene):
    """把 de_idx 规整为 (n_cond, k) 的整数索引矩阵；None 表示全部基因。"""
    if de_idx is None:
        return None
    a = np.asarray(de_idx)
    if np.issubdtype(a.dtype, np.bool_):
        raise ValueError("de_idx must hold integer gene indices, not a boolean mask")
    if a.ndim == 1:
        a = np.broadcast_to(a[None, :], (n_cond, a.shape[0]))
    elif a.ndim == 2:
        if a.shape[0] != n_cond:
            raise ValueError(
                f"de_idx has {a.shape[0]} rows but deltas has {n_cond} conditions"
            )
    else:
        raise ValueError(f"de_idx must be 1-D or 2-D, got shape {a.shape}")
    if a.shape[1] == 0:
        raise ValueError("de_idx is empty")
    if np.issubdtype(a.dtype, np.floating):
        if not np.all(np.isfinite(a)) or not np.all(a == np.floor(a)):
            raise ValueError("de_idx must contain integer-valued gene indices")
        a = a.astype(np.int64)
    elif not np.issubdtype(a.dtype, np.integer):
        raise ValueError(f"de_idx must be integer, got dtype {a.dtype}")
    if a.min() < 0 or a.max() >= n_gene:
        raise ValueError(f"de_idx out of range for {n_gene} genes")
    return a.astype(np.int64, copy=False)


def _de_vector(de_idx, n_gene):
    """split 版用的单把尺子：返回 1-D 索引或 None。"""
    if de_idx is None:
        return None
    a = np.asarray(de_idx)
    if a.ndim != 1:
        raise ValueError(f"de_idx must be 1-D here, got shape {a.shape}")
    if a.shape[0] == 0:
        raise ValueError("de_idx is empty")
    if np.issubdtype(a.dtype, np.bool_):
        raise ValueError("de_idx must hold integer gene indices, not a boolean mask")
    if np.issubdtype(a.dtype, np.floating):
        if not np.all(np.isfinite(a)) or not np.all(a == np.floor(a)):
            raise ValueError("de_idx must contain integer-valued gene indices")
        a = a.astype(np.int64)
    elif not np.issubdtype(a.dtype, np.integer):
        raise ValueError(f"de_idx must be integer, got dtype {a.dtype}")
    if a.min() < 0 or a.max() >= n_gene:
        raise ValueError(f"de_idx out of range for {n_gene} genes")
    return a.astype(np.int64, copy=False)


def _pair_metric(pred, true, idx, metric):
    """单对 delta 的指标；pred/true 为整基因向量，idx 为 DE 索引或 None。"""
    x = pred if idx is None else pred[idx]
    y = true if idx is None else true[idx]
    if metric == "r2_de":
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        if not np.isfinite(ss_tot) or ss_tot <= 0.0:
            return float("nan")
        return 1.0 - float(np.sum((y - x) ** 2)) / ss_tot
    if metric == "pearson_de":
        if x.std() == 0.0 or y.std() == 0.0:
            return float("nan")
        return float(stats.pearsonr(x, y)[0])
    if metric == "mse_de":
        return float(np.mean((x - y) ** 2))
    raise ValueError(f"unknown metric: {metric!r} (choose from {_METRICS})")


def _control_mean(name, ctrl, n_gene):
    """控制矩阵 (n_cells, n_gene) → 均值向量；也接受已算好的 1-D 均值。"""
    a = np.asarray(ctrl, dtype=np.float64)
    if a.ndim == 1:
        if a.shape[0] != n_gene:
            raise ValueError(f"{name} has {a.shape[0]} genes, expected {n_gene}")
        return a
    if a.ndim == 2:
        if a.shape[1] != n_gene:
            raise ValueError(f"{name} has {a.shape[1]} genes, expected {n_gene}")
        if a.shape[0] == 0:
            raise ValueError(f"{name} has no cells")
        return a.mean(axis=0)
    raise ValueError(f"{name} must be 1-D mean or 2-D cells x genes, got shape {a.shape}")


def _vocab_set(vocab):
    if isinstance(vocab, str):
        items = [vocab]
    elif isinstance(vocab, np.ndarray):
        items = vocab.ravel().tolist()
    else:
        items = list(vocab)
    return {str(x).strip() for x in items if str(x).strip()}


def _exclude_set(exclude):
    if exclude is None:
        return set()
    if isinstance(exclude, str):
        return {exclude.strip()}
    return {str(x).strip() for x in exclude if str(x).strip()}


# --------------------------------------------------------------------------- #
# 1. 置换地板
# --------------------------------------------------------------------------- #
def permutation_floor(deltas, de_idx=None, seed=0, n_draws=1, metric="r2_de", space="delta"):
    """置换地板（"floor mirror"）：为每个条件随机借另一个条件的真实 delta 当预测。

    对条件 i，第 b 次抽样从 {0..n_cond-1} \\ {i} 均匀抽一个供体 j，计算
    metric(deltas[j], deltas[i])（借来的 delta 当预测，查询条件是真相）；
    条件 i 的地板值 = n_draws 次的均值。

    Parameters
    ----------
    deltas : array-like, shape (n_cond, n_gene)
        真实 delta 矩阵（行=条件，列=基因）。
    de_idx : array-like or None
        1-D 共用 DE 索引，或 2-D (n_cond, k) 逐条件 DE 索引；None = 全部基因。
    seed : int
        numpy SeedSequence 种子；同种子逐位可复现。
    n_draws : int
        每个条件的借贷次数（有放回，允许重复抽到同一供体）。
    metric : {"r2_de", "pearson_de", "mse_de"}
        r2_de 用中心化分母（真实向量在 DE 基因上的离差平方和）；pearson_de 为 DE 基因上的
        Pearson；mse_de 为 DE 基因 MSE。
    space : {"delta", "absolute"}
        仅作语义标签，不改变算法。传 delta 矩阵时填 "delta"；传绝对均值轮廓矩阵时填
        "absolute"——后者与论文 §3.8 的 permutation 地板同口径（HepG2 0.551 / Jurkat
        0.606 / K562 0.713 / RPE1 0.440）。两种口径的数值幅度完全不同，不可混用。

    Returns
    -------
    dict
        metric, seed, n_draws, n_cond, n_gene,
        per_condition (n_cond,), per_condition_sd (n_cond,),
        summary: mean / sd / median / min / max / n_valid（仅统计有限值，sd 用 ddof=1）。

    Notes
    -----
    地板是"零信息预测器"的可实现参照：借来的 delta 是真实生物信号，故地板本身
    含真实效应量；任何模型必须超过它才算有信号。T1 中供体取自目标细胞系，
    因此该地板是 oracle 级参照，而非可部署的零信息基线（正文 §2.3）。
    """
    d = _as_matrix("deltas", deltas)
    n_cond, n_gene = d.shape
    if n_cond < 2:
        raise ValueError("permutation_floor needs at least 2 conditions to borrow a donor")
    seed = int(seed)
    n_draws = int(n_draws)
    if n_draws < 1:
        raise ValueError(f"n_draws must be >= 1, got {n_draws}")
    if metric not in _METRICS:
        raise ValueError(f"unknown metric: {metric!r} (choose from {_METRICS})")

    if space not in ("delta", "absolute"):
        raise ValueError(f"space must be 'delta' or 'absolute', got {space!r}")
    de = _de_matrix(de_idx, n_cond, n_gene)

    rng = np.random.default_rng(seed)
    per_draw = np.full((n_cond, n_draws), np.nan, dtype=np.float64)
    all_idx = np.arange(n_cond)
    for i in range(n_cond):
        donors = rng.choice(np.delete(all_idx, i), size=n_draws, replace=True)
        idx = None if de is None else de[i]
        for b, j in enumerate(donors):
            per_draw[i, b] = _pair_metric(d[j], d[i], idx, metric)  # 借来的 delta 是预测，查询条件是真相

    valid = np.isfinite(per_draw)
    cnt = valid.sum(axis=1)
    per_cond = np.full(n_cond, np.nan, dtype=np.float64)
    has = cnt > 0
    per_cond[has] = np.nansum(per_draw[has], axis=1) / cnt[has]
    per_sd = np.full(n_cond, np.nan, dtype=np.float64)
    multi = cnt > 1
    per_sd[multi] = np.nanstd(per_draw[multi], axis=1, ddof=1)

    good = per_cond[np.isfinite(per_cond)]
    if good.size:
        summary = {
            "mean": float(good.mean()),
            "sd": float(good.std(ddof=1)) if good.size > 1 else float("nan"),
            "median": float(np.median(good)),
            "min": float(good.min()),
            "max": float(good.max()),
            "n_valid": int(good.size),
        }
    else:
        summary = {k: float("nan") for k in ("mean", "sd", "median", "min", "max")}
        summary["n_valid"] = 0

    return {
        "metric": metric,
        "space": space,
        "seed": seed,
        "n_draws": n_draws,
        "n_cond": int(n_cond),
        "n_gene": int(n_gene),
        "per_condition": per_cond,
        "per_condition_sd": per_sd,
        "summary": summary,
    }


# --------------------------------------------------------------------------- #
# 2. 控制拆分 delta-Pearson
# --------------------------------------------------------------------------- #
def split_delta_pearson(pred_mean, true_mean, ctrl_a, ctrl_b, de_idx=None):
    """控制拆分版 delta-Pearson：真实 delta 用 ctrl_a 中心化，预测用 ctrl_b。

    delta_true = true_mean - mean(ctrl_a)
    delta_pred = pred_mean - mean(ctrl_b)
    r = Pearson(delta_pred[de_idx], delta_true[de_idx])

    共享同一控制时（预测也用 ctrl_a 中心化），控制群体的抽样噪声以同号进入
    两侧 delta，相关性被系统性抬高。当预测以该共享控制为基座时（本文所有引擎
    的构造方式），拆分后预测侧换用独立子集，r 下降；对任意预测不保证逐条下降。
    按 §2.5 的口径，above-floor 是真实信号的**下界**。

    Parameters
    ----------
    pred_mean, true_mean : array-like, shape (n_gene,)
        预测与真实的平均表达轮廓（log-normalized 空间）。
    ctrl_a, ctrl_b : array-like
        (n_cells, n_gene) 控制细胞矩阵，或已算好的 (n_gene,) 控制均值。
    de_idx : array-like or None
        1-D DE 基因索引；None = 全部基因。

    Returns
    -------
    float
        Pearson r；任一 delta 在评测基因上方差为 0 时返回 NaN。
    """
    pred = _as_vector("pred_mean", pred_mean)
    true = _as_vector("true_mean", true_mean)
    if pred.shape != true.shape:
        raise ValueError(f"pred_mean {pred.shape} and true_mean {true.shape} differ")
    n_gene = pred.shape[0]
    ca = _control_mean("ctrl_a", ctrl_a, n_gene)
    cb = _control_mean("ctrl_b", ctrl_b, n_gene)
    idx = _de_vector(de_idx, n_gene)
    return _pair_metric(pred - cb, true - ca, idx, "pearson_de")


# --------------------------------------------------------------------------- #
# 3. 扰动词表审计
# --------------------------------------------------------------------------- #
def vocabulary_audit(vocab_a, vocab_b, exclude=("ctrl",)):
    """两套扰动词表的精确集合审计（大小、交集、并集、是否不相交）。

    A = set(vocab_a) \\ exclude，B = set(vocab_b) \\ exclude。
    仅去除首尾空白并按字符串精确比较（大小写敏感，不做同义词/别名归并）。

    Parameters
    ----------
    vocab_a, vocab_b : iterable of str
        扰动词表（如 GEARS checkpoint 的 vocab 列表、数据契约的条件名）。
    exclude : str or iterable of str
        控制/占位词，默认 ("ctrl",)；传入更多占位词如 ("ctrl", "control", "UT24")。

    Returns
    -------
    dict
        n_a_raw / n_b_raw（去重后、exclude 前）、n_a / n_b（exclude 后）、
        n_shared / n_union、jaccard（并集为空记 0.0）、disjoint（bool）、
        shared / only_a / only_b（排序后的列表）、excluded（实际被剔除的词）。
    """
    ex = _exclude_set(exclude)
    raw_a = _vocab_set(vocab_a)
    raw_b = _vocab_set(vocab_b)
    a = raw_a - ex
    b = raw_b - ex
    shared = a & b
    union = a | b
    return {
        "n_a_raw": len(raw_a),
        "n_b_raw": len(raw_b),
        "n_a": len(a),
        "n_b": len(b),
        "n_shared": len(shared),
        "n_union": len(union),
        "jaccard": (len(shared) / len(union)) if union else 0.0,
        "disjoint": len(shared) == 0,
        "shared": sorted(shared),
        "only_a": sorted(a - b),
        "only_b": sorted(b - a),
        "excluded": sorted((raw_a | raw_b) & ex),
        "exclude": sorted(ex),
    }
