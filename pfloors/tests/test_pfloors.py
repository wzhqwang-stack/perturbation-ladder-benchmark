#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""tests/test_pfloors.py：纯合成小数据的断言（不需要 GPU / 网络 / 真实数据）。

运行（包根）：
  D:\\...\\venv\\Scripts\\python.exe -m unittest discover -s tests -v -t .
"""
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]  # code/（pfloors 的父目录）
sys.path.insert(0, str(ROOT))

from pfloors import permutation_floor, split_delta_pearson, vocabulary_audit  # noqa: E402
from pfloors import cli as pfloors_cli  # noqa: E402


class TestPermutationFloor(unittest.TestCase):
    def test_perfect_borrow_saturates_at_one(self):
        """唯一可借的供体携带与查询完全相同的真 delta → 地板 = 1（指标上界）。"""
        row = np.array([0.4, -1.2, 0.7, 2.1, -0.3, 1.5, -2.0, 0.9, 0.1, -0.6])
        deltas = np.vstack([row, row])  # 两个条件互为唯一供体
        res = permutation_floor(deltas, seed=1, n_draws=5)
        np.testing.assert_allclose(res["per_condition"], 1.0, atol=1e-12)
        self.assertEqual(res["summary"]["n_valid"], 2)
        self.assertAlmostEqual(res["summary"]["mean"], 1.0, places=12)

    def test_borrow_never_uses_self(self):
        """三条件正交 delta：借任意其它条件都得 R² = -2；若允许借自己会得 1。"""
        deltas = np.eye(3)
        res = permutation_floor(deltas, seed=0, n_draws=8)
        np.testing.assert_allclose(res["per_condition"], -2.0, atol=1e-12)
        np.testing.assert_allclose(res["per_condition_sd"], 0.0, atol=1e-12)

    def test_de_idx_restricts_the_ruler(self):
        """只在前两个 DE 基因上评测：两条件在其上相同 → 1；全基因口径为负。"""
        deltas = np.array([
            [1.0, -2.0, 5.0, 0.0, 0.0, 0.0],
            [1.0, -2.0, -4.0, 9.0, -9.0, 3.0],
        ])
        de = np.array([0, 1])
        on_de = permutation_floor(deltas, de_idx=de, seed=0)
        on_de_2d = permutation_floor(deltas, de_idx=np.vstack([de, de]), seed=0)
        full = permutation_floor(deltas, seed=0)
        np.testing.assert_allclose(on_de["per_condition"], 1.0, atol=1e-12)
        np.testing.assert_allclose(on_de_2d["per_condition"], 1.0, atol=1e-12)
        self.assertLess(full["summary"]["mean"], 0.0)

    def test_pearson_and_mse_match_scipy(self):
        """两条件时供体唯一，指标可与 scipy/闭式解逐位对照。"""
        rng = np.random.default_rng(11)
        deltas = rng.normal(size=(2, 12))
        de = np.arange(0, 12, 2)
        pear = permutation_floor(deltas, de_idx=de, metric="pearson_de")
        expected = float(stats.pearsonr(deltas[0][de], deltas[1][de])[0])
        self.assertAlmostEqual(pear["per_condition"][0], expected, places=12)
        mse = permutation_floor(deltas, de_idx=de, metric="mse_de")
        expected_mse = float(np.mean((deltas[0][de] - deltas[1][de]) ** 2))
        self.assertAlmostEqual(mse["per_condition"][0], expected_mse, places=12)

    def test_seed_reproducible(self):
        rng = np.random.default_rng(7)
        deltas = rng.normal(size=(8, 12))
        a = permutation_floor(deltas, seed=3, n_draws=4)
        b = permutation_floor(deltas, seed=3, n_draws=4)
        c = permutation_floor(deltas, seed=4, n_draws=4)
        np.testing.assert_array_equal(a["per_condition"], b["per_condition"])
        self.assertFalse(np.allclose(a["per_condition"], c["per_condition"]))

    def test_nan_policy_for_constant_delta(self):
        """常数真 delta 的 R² 无定义 → NaN；汇总只统计有限值。"""
        deltas = np.zeros((2, 5))
        deltas[1] = [1.0, -1.0, 2.0, -2.0, 0.5]
        res = permutation_floor(deltas, seed=0)
        self.assertTrue(np.isnan(res["per_condition"][0]))
        self.assertTrue(np.isfinite(res["per_condition"][1]))
        self.assertEqual(res["summary"]["n_valid"], 1)

    def test_invalid_inputs_raise(self):
        with self.assertRaises(ValueError):
            permutation_floor(np.zeros((1, 4)))
        with self.assertRaises(ValueError):
            permutation_floor(np.zeros((3, 4)), n_draws=0)
        with self.assertRaises(ValueError):
            permutation_floor(np.zeros((3, 4)), metric="r2")
        with self.assertRaises(ValueError):
            permutation_floor(np.zeros((3, 4)), de_idx=np.array([[0, 1], [0, 1]]))
        with self.assertRaises(ValueError):
            permutation_floor(np.zeros((3, 4)), de_idx=np.array([0, 9]))


class TestSplitDeltaPearson(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(0)
        self.n_gene = 40
        self.n_ctrl = 10  # 小控制组放大共享控制偏置，方向本身与细胞数无关
        self.ctrl_a = self.rng.normal(0.0, 1.0, (self.n_ctrl, self.n_gene))
        self.ctrl_b = self.rng.normal(0.0, 1.0, (self.n_ctrl, self.n_gene))
        self.de = np.sort(self.rng.choice(self.n_gene, 20, replace=False))

    def _shared(self, pred_mean, true_mean, de_idx):
        """论文的共享控制版本：预测与真实都用 ctrl_a 中心化。"""
        x = (pred_mean - self.ctrl_a.mean(axis=0))[de_idx]
        y = (true_mean - self.ctrl_a.mean(axis=0))[de_idx]
        return float(stats.pearsonr(x, y)[0])

    def test_oracle_is_one_when_shared_and_below_one_when_split(self):
        """把真 delta 原样加到控制上：共享控制 → 1.0；拆分 → <1（地板被高估）。"""
        true_delta = np.zeros(self.n_gene)
        true_delta[:8] = self.rng.normal(0.0, 1.0, 8)
        true_mean = self.ctrl_a.mean(axis=0) + true_delta
        pred_mean = true_mean.copy()  # oracle：预测轮廓 = 真轮廓

        shared = self._shared(pred_mean, true_mean, self.de)
        split = split_delta_pearson(pred_mean, true_mean, self.ctrl_a, self.ctrl_b, self.de)

        self.assertAlmostEqual(shared, 1.0, places=12)
        self.assertLess(split, 0.95)
        self.assertLess(split, shared - 0.05)

    def test_split_is_lower_than_shared_on_average(self):
        """30 个条件的平均：拆分版系统性低于共享控制版。"""
        shared_vals, split_vals = [], []
        for _ in range(30):
            eff = np.zeros(self.n_gene)
            eff[:8] = self.rng.normal(0.0, 1.0, 8)
            true_mean = self.ctrl_a.mean(axis=0) + eff + self.rng.normal(0.0, 0.3, self.n_gene)
            pred_mean = self.ctrl_a.mean(axis=0) + eff + self.rng.normal(0.0, 0.3, self.n_gene)
            shared_vals.append(self._shared(pred_mean, true_mean, self.de))
            split_vals.append(
                split_delta_pearson(pred_mean, true_mean, self.ctrl_a, self.ctrl_b, self.de)
            )
        self.assertGreater(np.mean(shared_vals) - np.mean(split_vals), 0.01)

    def test_accepts_precomputed_control_means(self):
        delta = self.rng.normal(0.0, 0.3, self.n_gene)
        true_mean = self.ctrl_a.mean(axis=0) + delta
        pred_mean = self.ctrl_a.mean(axis=0) + 0.7 * delta
        a = split_delta_pearson(pred_mean, true_mean, self.ctrl_a, self.ctrl_b, self.de)
        b = split_delta_pearson(
            pred_mean, true_mean, self.ctrl_a.mean(axis=0), self.ctrl_b.mean(axis=0), self.de
        )
        self.assertAlmostEqual(a, b, places=12)

    def test_zero_variance_predictor_returns_nan(self):
        true_mean = self.ctrl_a.mean(axis=0) + 1.0
        pred_mean = self.ctrl_b.mean(axis=0)  # 拆分后预测 delta 恒为 0
        self.assertTrue(
            np.isnan(split_delta_pearson(pred_mean, true_mean, self.ctrl_a, self.ctrl_b))
        )

    def test_shape_mismatch_raises(self):
        with self.assertRaises(ValueError):
            split_delta_pearson(np.zeros(5), np.zeros(6), self.ctrl_a, self.ctrl_b)
        with self.assertRaises(ValueError):
            split_delta_pearson(np.zeros(6), np.zeros(6), self.ctrl_a, np.zeros((3, 5)))


class TestVocabularyAudit(unittest.TestCase):
    def test_disjoint_panels_105_vs_86(self):
        """复刻 §3.1 的 norman/adamson 规模：105 vs 86，无交集。"""
        a = [f"G{i:03d}" for i in range(105)] + ["ctrl"]
        b = [f"H{i:03d}" for i in range(86)] + ["ctrl"]
        res = vocabulary_audit(a, b)
        self.assertEqual(res["n_a"], 105)
        self.assertEqual(res["n_b"], 86)
        self.assertEqual(res["n_shared"], 0)
        self.assertEqual(res["n_union"], 191)
        self.assertTrue(res["disjoint"])
        self.assertEqual(res["jaccard"], 0.0)
        self.assertEqual(res["excluded"], ["ctrl"])
        self.assertEqual(res["n_a_raw"], 106)

    def test_overlap_counts_and_lists(self):
        res = vocabulary_audit(["A", "B", "C", "ctrl"], ["B", "C", "D"])
        self.assertEqual((res["n_a"], res["n_b"]), (3, 3))
        self.assertEqual(res["shared"], ["B", "C"])
        self.assertEqual(res["only_a"], ["A"])
        self.assertEqual(res["only_b"], ["D"])
        self.assertEqual(res["n_union"], 4)
        self.assertAlmostEqual(res["jaccard"], 0.5)
        self.assertFalse(res["disjoint"])

    def test_duplicates_collapse_and_exclude_is_configurable(self):
        res = vocabulary_audit(
            ["A", "A", "B", "ctrl", "control"],
            ["B", "ctrl", "control"],
            exclude=("ctrl", "control"),
        )
        self.assertEqual(res["n_a"], 2)
        self.assertEqual(res["n_b"], 1)
        self.assertEqual(res["excluded"], ["control", "ctrl"])

    def test_default_exclude_leaves_control(self):
        res = vocabulary_audit(["A", "control"], ["B"])
        self.assertEqual(res["n_a"], 2)
        self.assertEqual(res["only_a"], ["A", "control"])

    def test_empty_vocabularies(self):
        res = vocabulary_audit([], [])
        self.assertEqual(res["n_union"], 0)
        self.assertEqual(res["jaccard"], 0.0)
        self.assertTrue(res["disjoint"])


class TestCli(unittest.TestCase):
    def test_help_exits_zero(self):
        env = dict(os.environ, PYTHONIOENCODING="utf-8")
        proc = subprocess.run(
            [sys.executable, "-m", "pfloors.cli", "--help"],
            cwd=ROOT, env=env, capture_output=True, text=True, encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for cmd in ("floor", "split", "audit"):
            self.assertIn(cmd, proc.stdout)

    def test_floor_csv_to_json_matches_api(self):
        rng = np.random.default_rng(5)
        deltas = rng.normal(size=(6, 9))
        de = np.array([0, 3, 5])
        with tempfile.TemporaryDirectory() as td:
            dpath = Path(td) / "deltas.csv"
            depath = Path(td) / "de.csv"
            out = Path(td) / "floor.json"
            np.savetxt(dpath, deltas, delimiter=",")
            np.savetxt(depath, de, delimiter=",", fmt="%d")
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = pfloors_cli.main([
                    "floor", "--deltas", str(dpath), "--de-idx", str(depath),
                    "--seed", "2", "--n-draws", "3", "--out", str(out),
                ])
            self.assertEqual(rc, 0)
            payload = json.loads(buf.getvalue())
            on_disk = json.loads(out.read_text(encoding="utf-8"))
        direct = permutation_floor(deltas, de_idx=de, seed=2, n_draws=3)
        np.testing.assert_allclose(payload["per_condition"], direct["per_condition"], atol=1e-12)
        self.assertAlmostEqual(payload["summary"]["mean"], direct["summary"]["mean"], places=12)
        self.assertEqual(payload, on_disk)
        self.assertEqual(payload["n_gene"], 9)


if __name__ == "__main__":
    unittest.main(verbosity=2)
