#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""pfloors.cli：三件仪器的命令行入口（读 CSV / NPZ，输出 JSON）。

在包根（含 pfloors/ 的目录）执行：
  python -m pfloors.cli floor --deltas deltas.csv --de-idx de.csv --n-draws 10
  python -m pfloors.cli split --pred pred.csv --true true.csv \
      --ctrl-a ctrl_a.npz:ctrl_a --ctrl-b ctrl_b.csv --de-idx de.csv
  python -m pfloors.cli audit --vocab-a gears_vocab.npz:vocab --vocab-b conds.txt

路径可写成 ``file.npz:key`` 指定数组；npz 内只有一个数组时可省略 key。
JSON 里的 NaN 写成 null（严格 JSON）。
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from .core import permutation_floor, split_delta_pearson, vocabulary_audit

_VOCAB_HEADERS = {
    "gene", "genes", "perturbation", "perturbations", "vocab",
    "vocabulary", "condition", "condition_name", "pert",
}


def _split_spec(spec):
    """'data.npz:key' → ('data.npz', 'key')；Windows 盘符不会被误切。"""
    if ":" in spec:
        head, tail = spec.rsplit(":", 1)
        if head.lower().endswith((".npz", ".npy")) and tail and not re.search(r"[\\/]", tail):
            return head, tail
    return spec, None


def _load_array(spec):
    """读 CSV / NPZ / NPY 为 numpy 数组。"""
    path, key = _split_spec(spec)
    p = Path(path)
    suffix = p.suffix.lower()
    if suffix == ".npz":
        with np.load(p, allow_pickle=False) as z:
            if key is None:
                if len(z.files) != 1:
                    raise ValueError(
                        f"{p.name} holds {len(z.files)} arrays {z.files}; use '{spec}:<key>'"
                    )
                key = z.files[0]
            if key not in z.files:
                raise ValueError(f"{p.name} has no array '{key}'; available: {z.files}")
            return np.asarray(z[key])
    if suffix == ".npy":
        if key is not None:
            raise ValueError("a .npy file has no keys; drop the ':key' suffix")
        return np.asarray(np.load(p, allow_pickle=False))
    if suffix in (".csv", ".txt", ".tsv"):
        sep = "\t" if suffix == ".tsv" else ","
        df = pd.read_csv(p, header=None, sep=sep)
        try:
            return df.to_numpy(dtype=np.float64)
        except (TypeError, ValueError):
            df = pd.read_csv(p, header=0, sep=sep)
            return df.to_numpy(dtype=np.float64)
    raise ValueError(f"unsupported input '{spec}' (expected .csv/.txt/.tsv/.npz/.npy)")


def _load_vocab(spec):
    """读词表：npz/npy 数组，或按行/逗号/分号/Tab 分隔的文本。"""
    path, _ = _split_spec(spec)
    p = Path(path)
    if p.suffix.lower() in (".npz", ".npy"):
        return _load_array(spec).ravel().tolist()
    text = p.read_text(encoding="utf-8-sig")
    tokens = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        for tok in re.split(r"[,;\t]", line):
            tok = tok.strip()
            if tok:
                tokens.append(tok)
    if tokens and tokens[0].lower() in _VOCAB_HEADERS:
        tokens = tokens[1:]
    return tokens


def _to_jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _to_jsonable(obj.tolist())
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    return obj


def _emit(payload, out):
    text = json.dumps(_to_jsonable(payload), indent=2, ensure_ascii=False, allow_nan=False)
    if out:
        Path(out).write_text(text + "\n", encoding="utf-8")
    print(text)


def _cmd_floor(args):
    deltas = _load_array(args.deltas)
    de = None if args.de_idx is None else _row_or_vector(args.de_idx)
    res = permutation_floor(
        deltas, de_idx=de, seed=args.seed, n_draws=args.n_draws, metric=args.metric
    )
    _emit({"command": "floor", **res}, args.out)


def _row_or_vector(spec):
    """读 1-D 向量；顺带接受单行/单列 CSV（1×n 或 n×1）。"""
    a = np.asarray(_load_array(spec))
    if a.ndim == 2 and 1 in a.shape:
        a = a.ravel()
    return a


def _cmd_split(args):
    pred = _row_or_vector(args.pred)
    true = _row_or_vector(args.true)
    ca = _load_array(args.ctrl_a)
    cb = _load_array(args.ctrl_b)
    de = None if args.de_idx is None else _row_or_vector(args.de_idx)
    value = split_delta_pearson(pred, true, ca, cb, de)
    n_gene = int(np.asarray(pred).size)
    _emit(
        {
            "command": "split",
            "metric": "split_delta_pearson",
            "value": value,
            "n_gene": n_gene,
            "n_de": None if de is None else int(np.asarray(de).size),
        },
        args.out,
    )


def _cmd_audit(args):
    vocab_a = _load_vocab(args.vocab_a)
    vocab_b = _load_vocab(args.vocab_b)
    exclude = tuple(t for t in re.split(r"[,;\s]+", args.exclude) if t)
    res = vocabulary_audit(vocab_a, vocab_b, exclude=exclude)
    _emit({"command": "audit", **res}, args.out)


def build_parser():
    p = argparse.ArgumentParser(
        prog="python -m pfloors.cli",
        description="论文②三件诊断仪器：置换地板 / 控制拆分 delta-Pearson / 扰动词表审计",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    sub = p.add_subparsers(dest="command", required=True)

    f = sub.add_parser(
        "floor", help="置换地板（借其它条件的真实 delta 当预测）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    f.add_argument("--deltas", required=True, help="delta 矩阵 CSV 或 NPZ[:key]，形状 n_cond×n_gene")
    f.add_argument("--de-idx", default=None, help="DE 基因索引 CSV/NPZ[:key]；1-D 共用或 2-D 逐条件")
    f.add_argument("--seed", type=int, default=0)
    f.add_argument("--n-draws", type=int, default=1, help="每个条件的借贷次数")
    f.add_argument("--metric", default="r2_de", choices=["r2_de", "pearson_de", "mse_de"])
    f.add_argument("--out", default=None, help="另存 JSON 到此路径")
    f.set_defaults(func=_cmd_floor)

    s = sub.add_parser(
        "split", help="控制拆分 delta-Pearson（真 delta 用 A，预测用 B）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    s.add_argument("--pred", required=True, help="预测平均轮廓 CSV/NPZ[:key]，长度 n_gene")
    s.add_argument("--true", required=True, help="真实平均轮廓 CSV/NPZ[:key]，长度 n_gene")
    s.add_argument("--ctrl-a", required=True, help="控制 A 细胞矩阵（或已算好的均值）")
    s.add_argument("--ctrl-b", required=True, help="控制 B 细胞矩阵（或已算好的均值）")
    s.add_argument("--de-idx", default=None, help="DE 基因索引 CSV/NPZ[:key]")
    s.add_argument("--out", default=None, help="另存 JSON 到此路径")
    s.set_defaults(func=_cmd_split)

    a = sub.add_parser(
        "audit", help="扰动词表集合审计",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    a.add_argument("--vocab-a", required=True, help="词表 A：文本/CSV 或 NPZ[:key]")
    a.add_argument("--vocab-b", required=True, help="词表 B：文本/CSV 或 NPZ[:key]")
    a.add_argument("--exclude", default="ctrl", help="逗号分隔的控制/占位词")
    a.add_argument("--out", default=None, help="另存 JSON 到此路径")
    a.set_defaults(func=_cmd_audit)
    return p


def main(argv=None):
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
            sys.stderr.reconfigure(encoding="utf-8")
        except Exception:
            pass
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except (ValueError, OSError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
