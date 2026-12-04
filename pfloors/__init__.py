#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""pfloors：论文②的三个诊断仪器（self-contained reference models）。

对外只暴露三个函数：
  permutation_floor(deltas, de_idx=None, seed=0, n_draws=1, metric="r2_de")
  split_delta_pearson(pred_mean, true_mean, ctrl_a, ctrl_b, de_idx=None)
  vocabulary_audit(vocab_a, vocab_b, exclude=("ctrl",))

依赖仅 numpy / scipy（CLI 额外用 pandas 读 CSV）；不导入 torch/scanpy。
"""
from .core import permutation_floor, split_delta_pearson, vocabulary_audit

__all__ = ["permutation_floor", "split_delta_pearson", "vocabulary_audit"]
__version__ = "1.0.0"
