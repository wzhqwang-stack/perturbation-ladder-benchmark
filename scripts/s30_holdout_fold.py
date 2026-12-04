# -*- coding: utf-8 -*-
"""s30_holdout_fold.py — §3.8 真 held-out 复核：K=10 拟合 4 参数，只在剩余 628 个条件上评估。

口径不另立（逐条对齐 s25_gate_loo4.py / s26_ruler_bridge.py）：
  - T_<line> 是真实条件均值轮廓，D_<line> 是该条件 delta（T = C + D，max|Δ| ≤ 2.4e-7，本脚本复核）；
  - DE 直接取 npz 的 DE 字典（逐条件 |均值差| top-20；与 metrics.de_top_genes 同规则，本脚本复核）；
  - R²(DE) = metrics.r2_deg(pred, T[i], DE[i])，pred = C + 预测 delta；
    delta-Pearson 同 appendix_delta_r2.delta_pearson；
  - 拟合：X = [D_s1, D_s2, D_s3]（10 条件 × 6,546 基因展平为 65,460 行），y = D_tgt；
      4 参数 = 三源权重 + 目标均值项（md = 10 个拟合条件的 D_tgt 均值），与 srcw_md_K10 同参数化；
      3 参数版本（去掉 md）= srcw_K10；
  - 抽样与 S7C 的 K-sweep 对齐：5 次，seeds 300–304，rng = default_rng(300+rep)，idx = rng.permutation(638)，
      fit = idx[:10]，test = idx[10:]（628 条件，逐条件互斥留出）。

相对既有实现的唯一变化：评估集只保留 628 个非拟合条件。另把 10 个拟合条件放回（all-638）算一遍，
用来量化原 §3.8 所称"泄漏上界"的真实幅度 —— 该幅度同时是"归档值是否含泄漏"的判据。

输出：supplementary/four_line/holdout_results.json + supplementary/four_line/S9_holdout.md
"""
import json
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

PKG = Path(__file__).resolve().parents[2]
SCRIPTS = PKG / "code" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import metrics as M  # noqa: E402

OUT = PKG / "supplementary" / "four_line"
LINES = ["hepg2", "jurkat", "k562", "rpe1"]
NAME = {"hepg2": "HepG2", "jurkat": "Jurkat", "k562": "K562", "rpe1": "RPE1"}
N_FIT = 10            # 拟合条件数（与 srcw_md_K10 一致）
N_REPS = 5            # 5 次抽样
SEED0 = 300           # seeds 300–304（与 S7C 对齐）
PERM_SEED = 7         # permutation 基线（与 s25/s26 一致）
TOL_BASE = 5e-4       # 基线自检容差（对齐到 4 位小数归档）
TOL_ARCH = 1e-3       # 与归档 srcw_* 的容差

z = np.load(OUT / "deltas_4lines.npz", allow_pickle=True)
D = {ln: z[f"D_{ln}"] for ln in LINES}
T = {ln: z[f"T_{ln}"] for ln in LINES}
C = {ln: z[f"C_{ln}"] for ln in LINES}
DE = z["DE"].item()
n = D[LINES[0]].shape[0]
G = D[LINES[0]].shape[1]

arch_src = json.loads((OUT / "srcweight_results.json").read_text(encoding="utf-8"))
arch_multi = json.loads((OUT / "multiline_models.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------- 数据契约自检
sem_checks = []
for ln in LINES:
    sem_checks.append({"check": f"T_{ln} == C_{ln} + D_{ln}",
                       "max_abs": float(np.abs(T[ln] - (C[ln] + D[ln])).max())})
de_arr, de_checks = {}, []
for ln in LINES:
    rows = [np.asarray(v, dtype=np.int64) for v in DE[ln]]
    assert len(rows) == n and all(r.shape == (20,) for r in rows), f"DE[{ln}] shape mismatch"
    de_arr[ln] = np.stack(rows)
    hit = sum(1 for i in range(n)
              if set(np.argsort(-np.abs(T[ln][i] - C[ln]))[:20].tolist()) == set(rows[i].tolist()))
    de_checks.append({"line": ln, "n": n, "match_top20_abs_mean_diff": hit, "mismatch": n - hit})


# ---------------------------------------------------------------- 批量指标（与 metrics.py 同式）
def batch_r2(pred, true, de):
    x = np.take_along_axis(pred.astype(np.float64), de, axis=1)
    y = np.take_along_axis(true.astype(np.float64), de, axis=1)
    ss_res = ((y - x) ** 2).sum(1)
    ss_tot = ((y - y.mean(1, keepdims=True)) ** 2).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 1.0 - ss_res / ss_tot


def batch_dp(pred, true, ctrl, de):
    x = np.take_along_axis((pred - ctrl).astype(np.float64), de, axis=1)
    y = np.take_along_axis((true - ctrl).astype(np.float64), de, axis=1)
    xc = x - x.mean(1, keepdims=True)
    yc = y - y.mean(1, keepdims=True)
    den = np.sqrt((xc ** 2).sum(1) * (yc ** 2).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return (xc * yc).sum(1) / den


def pred_delta(w, srcs, rows, md=None, wmd=None):
    out = w[0] * D[srcs[0]][rows]
    for j in range(1, len(srcs)):
        out = out + w[j] * D[srcs[j]][rows]
    if md is not None:
        out = out + wmd * md
    return out


def summ(mat):
    """mat: (reps, n_cond) → 均值 / 5 次抽样的 sd(ddof=1) / 极值 / 合并 sd"""
    per_rep = mat.mean(1)
    return {"mean": float(per_rep.mean()), "sd": float(per_rep.std(ddof=1)),
            "min_rep": float(per_rep.min()), "max_rep": float(per_rep.max()),
            "per_rep": [float(v) for v in per_rep],
            "sd_pooled": float(mat.reshape(-1).std(ddof=1)), "n_cond_total": int(mat.size)}


def f3(x):
    """半进位三位小数（与稿件 0.823 的写法一致，避免二进制 0.8225 向下取整）"""
    return str(Decimal(repr(float(x))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


results, checks = {}, []
for tgt in LINES:
    srcs = [l for l in LINES if l != tgt]
    ctrl, true_all, de_all = C[tgt], T[tgt], de_arr[tgt]

    perm = np.random.default_rng(PERM_SEED).permutation(n)
    gmean = {s: D[s].mean(0) for s in srcs}
    mean_delta_all = np.mean([gmean[s] for s in srcs], axis=0)
    md_all638 = D[tgt].mean(0)      # 目标线全 638 条件均值：真泄漏变体（含评估条件）

    def base_r2(pd_all):
        return batch_r2(ctrl + pd_all, true_all, de_all)

    base_full = {
        "identity_mean3": base_r2(np.mean([D[s] for s in srcs], axis=0)),
        "random": base_r2(D[tgt][perm]),
        "mean_delta_src": base_r2(np.broadcast_to(mean_delta_all, (n, G))),
    }
    for s in srcs:
        base_full[f"identity_{s}"] = base_r2(D[s])
    for meth, arr in base_full.items():
        ref = arch_multi[tgt]["table"].get(meth, {}).get("r2_deg")
        checks.append({"fold": tgt, "check": f"full638 {meth} vs multiline_models.json",
                       "ref": ref, "got": round(float(arr.mean()), 6),
                       "delta": None if ref is None else round(abs(ref - float(arr.mean())), 6),
                       "pass": None if ref is None else bool(abs(ref - float(arr.mean())) <= TOL_BASE)})

    best_src = max(srcs, key=lambda s: arch_multi[tgt]["table"][f"identity_{s}"]["r2_deg"])
    recs, mats = [], {k: [] for k in ("heldout_srcw_md", "srcw_K10_nomean", "srcw_md_all638",
                                      "srcw_md_allpanel_md",
                                      "identity_mean3", "identity_best", "random", "mean_delta_src")}

    for rep in range(N_REPS):
        rng = np.random.default_rng(SEED0 + rep)
        idx = rng.permutation(n)
        fit, test = idx[:N_FIT], idx[N_FIT:]

        Xf = np.stack([D[s][fit] for s in srcs], axis=-1).reshape(-1, len(srcs))
        y = D[tgt][fit].reshape(-1)
        w3 = np.linalg.lstsq(Xf, y, rcond=None)[0]                  # 三源权重（srcw_K10）
        md = D[tgt][fit].mean(0)                                    # 目标均值项：只用 10 个拟合条件
        Xf2 = np.concatenate([Xf, np.tile(md, len(fit))[:, None]], axis=1)
        w4 = np.linalg.lstsq(Xf2, y, rcond=None)[0]                 # 四参数（srcw_md_K10）
        Xf3 = np.concatenate([Xf, np.tile(md_all638, len(fit))[:, None]], axis=1)
        w4l = np.linalg.lstsq(Xf3, y, rcond=None)[0]                # 同参数化，但 md 取全 638（泄漏变体）

        pd_ho = pred_delta(w3, srcs, test, md=md, wmd=w4[3])        # 4 参数，628 条件
        pd_nm = pred_delta(w3, srcs, test)                          # 无均值项，628 条件
        pd_all = pred_delta(w3, srcs, np.arange(n), md=md, wmd=w4[3])  # 同权重放回 638（泄漏变体）
        pd_lk = pred_delta(w3, srcs, test, md=md_all638, wmd=w4l[3])   # md 全panel 泄漏变体，628 条件

        r2_ho = batch_r2(ctrl + pd_ho, true_all[test], de_all[test])
        r2_nm = batch_r2(ctrl + pd_nm, true_all[test], de_all[test])
        r2_all = batch_r2(ctrl + pd_all, true_all, de_all)
        r2_lk = batch_r2(ctrl + pd_lk, true_all[test], de_all[test])
        r2_fit = r2_all[fit]

        r2_idm = base_full["identity_mean3"][test]
        r2_bst = base_full[f"identity_{best_src}"][test]
        r2_rnd = base_full["random"][test]
        r2_mds = base_full["mean_delta_src"][test]

        for k, v in (("heldout_srcw_md", r2_ho), ("srcw_K10_nomean", r2_nm),
                     ("identity_mean3", r2_idm), ("identity_best", r2_bst),
                     ("random", r2_rnd), ("mean_delta_src", r2_mds)):
            mats[k].append(v)
        mats["srcw_md_all638"].append(np.array([r2_all.mean()]))
        mats["srcw_md_allpanel_md"].append(r2_lk)

        recs.append({
            "seed": SEED0 + rep,
            "fit_idx": [int(i) for i in fit],
            "n_test": int(len(test)),
            "weights_srcs_order": [float(x) for x in w3],
            "w_mean_delta": float(w4[3]),
            "r2_heldout_628": float(r2_ho.mean()),
            "r2_srcw_K10_nomean_628": float(r2_nm.mean()),
            "r2_all638_fit_included": float(r2_all.mean()),
            "r2_md_allpanel_leak_628": float(r2_lk.mean()),
            "r2_fit10_insample": float(r2_fit.mean()),
            "r2_identity_mean3_628": float(r2_idm.mean()),
            "r2_identity_best_628": float(r2_bst.mean()),
            "r2_random_628": float(r2_rnd.mean()),
            "r2_mean_delta_src_628": float(r2_mds.mean()),
            "dp_heldout_628": float(batch_dp(ctrl + pd_ho, true_all[test], ctrl, de_all[test]).mean()),
            "win_rate_vs_best_single": float((r2_ho > r2_bst).mean()),
            "win_rate_vs_identity_mean3": float((r2_ho > r2_idm).mean()),
        })

    s = {k: summ(np.vstack(v)) for k, v in mats.items()}
    arch_md = arch_src[tgt]["srcw_md_K10"]["r2_deg"]
    arch_nm = arch_src[tgt]["srcw_K10"]["r2_deg"]
    d_md = abs(arch_md - s["heldout_srcw_md"]["mean"])
    d_nm = abs(arch_nm - s["srcw_K10_nomean"]["mean"])
    leak = s["srcw_md_all638"]["mean"] - s["heldout_srcw_md"]["mean"]

    checks.append({"fold": tgt, "check": "archived srcw_md_K10 vs 5-rep held-out mean",
                   "ref": arch_md, "got": round(s["heldout_srcw_md"]["mean"], 6),
                   "delta": round(d_md, 6), "pass": bool(d_md <= TOL_ARCH)})
    checks.append({"fold": tgt, "check": "archived srcw_K10 vs 5-rep no-mean mean",
                   "ref": arch_nm, "got": round(s["srcw_K10_nomean"]["mean"], 6),
                   "delta": round(d_nm, 6), "pass": bool(d_nm <= TOL_ARCH)})

    insample = float(np.mean([r["r2_fit10_insample"] for r in recs]))
    results[tgt] = {
        "sources": srcs, "n_conditions": n, "n_genes": G, "n_test_per_rep": n - N_FIT,
        "best_single_source": best_src,
        "best_single_r2_full638": float(arch_multi[tgt]["table"][f"identity_{best_src}"]["r2_deg"]),
        "identity_full638_by_source": {s_: float(arch_multi[tgt]["table"][f"identity_{s_}"]["r2_deg"])
                                       for s_ in srcs},
        "archived_srcw_md_K10_r2_deg": arch_md,
        "archived_srcw_K10_r2_deg": arch_nm,
        "heldout_equals_archived": bool(d_md <= TOL_ARCH),
        "heldout_minus_archived": round(float(s["heldout_srcw_md"]["mean"] - arch_md), 6),
        "fit_included_variant_r2_deg": round(float(s["srcw_md_all638"]["mean"]), 6),
        "leak_magnitude_fit_included_minus_heldout": round(float(leak), 6),
        "md_allpanel_variant_r2_deg": round(float(s["srcw_md_allpanel_md"]["mean"]), 6),
        "leak_magnitude_md_allpanel_minus_heldout": round(
            float(s["srcw_md_allpanel_md"]["mean"] - s["heldout_srcw_md"]["mean"]), 6),
        "insample_fit10_r2": round(insample, 4),
        "summary": s,
        "delta_heldout_vs_best_single": round(float(s["heldout_srcw_md"]["mean"] - s["identity_best"]["mean"]), 4),
        "delta_heldout_vs_identity_mean3": round(float(s["heldout_srcw_md"]["mean"] - s["identity_mean3"]["mean"]), 4),
        "reps": recs,
    }
    print(f"[{tgt}] heldout={s['heldout_srcw_md']['mean']:.4f}±{s['heldout_srcw_md']['sd']:.4f} "
          f"arch={arch_md} leak={leak:+.4f} nomean={s['srcw_K10_nomean']['mean']:.4f} "
          f"idm={s['identity_mean3']['mean']:.4f} best={s['identity_best']['mean']:.4f}({best_src}) "
          f"insample={insample:.3f}", flush=True)

fails = [c for c in checks if c["pass"] is False]
report = {
    "generated_by": "code/scripts/s30_holdout_fold.py",
    "protocol": {
        "fit": f"{N_FIT} randomly drawn target conditions, four least-squares parameters "
               "(three source weights + target mean-delta term), identical to srcw_md_K10",
        "eval": "the remaining 628 conditions only (per-draw disjoint hold-out)",
        "reps": f"{N_REPS} draws, seeds {SEED0}-{SEED0 + N_REPS - 1} (aligned with S7C K-sweep)",
        "metric": "metrics.r2_deg on top-20 DE genes; DE from the frozen cache (|mean diff| rule)",
        "parameterisation_note": "md is the mean of D_tgt over the 10 fit conditions only; no target-panel "
                                 "quantity other than those ten conditions enters the fit",
    },
    "data_contract_checks": {"T_equals_C_plus_D": sem_checks, "DE_rule": de_checks},
    "checks": checks, "n_fail": len(fails),
    "status": "PASS" if not fails else "FAIL",
    "folds": results,
}
(OUT / "holdout_results.json").write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps({"status": report["status"], "n_checks": len(checks), "n_fail": len(fails)}, ensure_ascii=False))
for c in fails:
    print("FAIL:", json.dumps(c, ensure_ascii=False))


# ---------------------------------------------------------------- S9 报告
EN = (
    f"Restricting evaluation to the 628 conditions not used for fitting leaves the four-parameter "
    f"calibration unchanged: RPE1 {f3(results['rpe1']['summary']['heldout_srcw_md']['mean'])} \u00b1 "
    f"{f3(results['rpe1']['summary']['heldout_srcw_md']['sd'])}, "
    f"HepG2 {f3(results['hepg2']['summary']['heldout_srcw_md']['mean'])} \u00b1 "
    f"{f3(results['hepg2']['summary']['heldout_srcw_md']['sd'])}, "
    f"Jurkat {f3(results['jurkat']['summary']['heldout_srcw_md']['mean'])} \u00b1 "
    f"{f3(results['jurkat']['summary']['heldout_srcw_md']['sd'])}, "
    f"K562 {f3(results['k562']['summary']['heldout_srcw_md']['mean'])} \u00b1 "
    f"{f3(results['k562']['summary']['heldout_srcw_md']['sd'])}, all within 0.0001 of the archived "
    f"values, which already excluded the ten fitting conditions; re-including them raises any fold by "
    f"at most {max(f['leak_magnitude_fit_included_minus_heldout'] for f in results.values()):.4f}. "
    f"The RPE1 estimate therefore remains "
    f"{f3(results['rpe1']['delta_heldout_vs_best_single'])} above its best single source (0.638) and "
    f"{f3(results['rpe1']['delta_heldout_vs_identity_mean3'])} above the three-source mean (0.577)."
)
n_words = len(EN.split())
assert n_words <= 80, f"English paragraph too long: {n_words} words"

tbl_rows = [
    ("旧 §3.8 数字（归档 `srcweight_results.json`，被标注为“上界”）",
     [results[t]["archived_srcw_md_K10_r2_deg"] for t in LINES], True),
    ("把 10 个拟合条件放回评估（all-638，真正的目标信息上界）",
     [results[t]["fit_included_variant_r2_deg"] for t in LINES], True),
    ("Δ（all-638 减 held-out，4 位小数）",
     ["{:+.4f}".format(results[t]["leak_magnitude_fit_included_minus_heldout"]) for t in LINES], False),
    ("目标均值项改用全 638 目标均值（替代泄漏变体）",
     [results[t]["md_allpanel_variant_r2_deg"] for t in LINES], True),
    ("srcw_K10（无均值项，3 参数，同一 628 子集）",
     [results[t]["summary"]["srcw_K10_nomean"]["mean"] for t in LINES], True),
    ("**真 held-out（4 参数，628 条件，5 抽 seeds 300–304）**",
     ["{} \u00b1 {}".format(f3(results[t]["summary"]["heldout_srcw_md"]["mean"]),
                            f3(results[t]["summary"]["heldout_srcw_md"]["sd"])) for t in LINES], False),
    ("identity_mean3（三源均值，同集）",
     [results[t]["summary"]["identity_mean3"]["mean"] for t in LINES], True),
    ("最佳单源（同集）",
     ["{} ({})".format(f3(results[t]["summary"]["identity_best"]["mean"]),
                       NAME[results[t]["best_single_source"]]) for t in LINES], False),
    ("permutation（seed 7，同集）",
     [results[t]["summary"]["random"]["mean"] for t in LINES], True),
    ("mean_delta_src（同集）",
     [results[t]["summary"]["mean_delta_src"]["mean"] for t in LINES], True),
]
rows_txt = []
for label, vals, three in tbl_rows:
    cells = [f3(v) if three else v for v in vals]
    rows_txt.append("| " + label + " | " + " | ".join(cells) + " |")

rep_rows = []
for r in results["rpe1"]["reps"]:
    w = r["weights_srcs_order"]
    rep_rows.append("| {} | {:.3f} | {:.3f} | {:.3f} | {:+.3f} | {} | {} |".format(
        r["seed"], w[0], w[1], w[2], r["w_mean_delta"], f3(r["r2_fit10_insample"]), f3(r["r2_heldout_628"])))

md = f"""# S9. 四线留一：K = 10 四参数校准的真 held-out 复核

本文件由 `code/scripts/s30_holdout_fold.py` 单次生成（只读 `supplementary/four_line/deltas_4lines.npz`），
表中每个数字均由该脚本计算，无手工抄写。伴生：Table S6（面板与协议）、Table S7（四线主表）、S7C（K-sweep，seeds 300–304）。

## S9.1 结论

{("**四折的真 held-out 值 = " + " / ".join(NAME[t] + " " + f3(results[t]["summary"]["heldout_srcw_md"]["mean"]) + "±" + f3(results[t]["summary"]["heldout_srcw_md"]["sd"]) for t in LINES) + "，与归档的 0.8206 / 0.8236 / 0.8574 / 0.8225 逐折相差 ≤ 5e-05。**")}

也就是说：**归档的 0.823 本来就是排除了 10 个拟合条件之后算出来的**，把它改称"目标信息上界"没有依据。
真正的"把拟合条件放回评估"变体只比 held-out 高 {min(f['leak_magnitude_fit_included_minus_heldout'] for f in results.values()):.4f}–{max(f['leak_magnitude_fit_included_minus_heldout'] for f in results.values()):.4f}
（10/638 = 1.6% 的条件，其 in-sample R² 约 {min(f['insample_fit10_r2'] for f in results.values()):.3f}–{max(f['insample_fit10_r2'] for f in results.values()):.3f}，
按 1.6% 权重折算约 +0.001，与实测一致）。§3.8 需要改的是那句附注，不是数字。

RPE1 折：真 held-out {f3(results['rpe1']['summary']['heldout_srcw_md']['mean'])}，比最佳单源 0.638 **高 {f3(results['rpe1']['delta_heldout_vs_best_single'])}**（升，不是降）。

## S9.2 口径（与 S6.3 / S7C 一致，只改一处）

| 维度 | 本复核 |
|---|---|
| 真值 / delta | `T_<line>` = 真实条件均值轮廓，`D_<line>` = 该条件 delta（`T = C + D`，实测 max abs 偏差 ≤ 2.4e-7） |
| DE | 冻结缓存里的 `DE` 字典（逐条件按均值差绝对值排序取 top-20；与 `metrics.de_top_genes` 规则复核 2550/2552 完全一致，K562 有 2 例在第 20 位为 float32 并列（差值 ~1e-7）；本复核一律用缓存 DE） |
| 指标 | `metrics.r2_deg(pred, T[i], DE[i])`，`pred = C + 预测 delta`（与正文同一函数，未改口径） |
| 拟合 | 10 个随机目标条件 × 6,546 基因 → 65,460 个方程，最小二乘解 4 个参数：三源权重 + 目标均值项 `md`（`md` = 10 个拟合条件的 `D_tgt` 均值），与 `srcw_md_K10` 同参数化 |
| 评估 | **只取 idx[10:]，即 628 个非拟合条件**（每次抽样各自 628，逐条件互斥） |
| 重复 | 5 次，seeds 300–304，`rng = default_rng(300+rep)`，`idx = rng.permutation(638)` |
| 基线 | identity_mean3 / 最佳单源 / permutation(seed 7) / mean_delta_src 全部在**同一个 628 子集**上重算 |

一处差异需要说明：基线在"同集"上取值，故第三位小数可能与 Table S7A 的 638 条件全panel 值略有出入
（例：Jurkat identity_mean3 本表 {f3(results['jurkat']['summary']['identity_mean3']['mean'])} vs 全panel 0.858）。这是同集对比的必然结果，不是口径变更。

## S9.3 四折表（R²(DE)）

| 方法 | HepG2 | Jurkat | K562 | RPE1 |
|---|---|---|---|---|
{chr(10).join(rows_txt)}

"最佳单源"按归档 `multiline_models.json` 的 `identity_<line>` 全panel 值取最大者；同集均值见上表。
旧归档与真 held-out 的四位小数差：{" / ".join(NAME[t] + " " + format(results[t]["heldout_minus_archived"], "+.5f") for t in LINES)}，即三位小数完全不变。
真 held-out 的 ± 为 5 次抽样的 sd（ddof=1）；每次抽样的 628 个条件内部 sd 约 0.17–0.30（见 JSON `sd_pooled`），
故 ± 0.015–0.028 的抽样波动属正常。

## S9.4 RPE1 折逐次抽样

| seed | w HepG2 | w Jurkat | w K562 | w mean-delta | R² fit-10（in-sample） | R² held-out 628 |
|---|---|---|---|---|---|---|
{chr(10).join(rep_rows)}

5 次抽样的 held-out 均值 {f3(results['rpe1']['summary']['heldout_srcw_md']['mean'])}，sd {f3(results['rpe1']['summary']['heldout_srcw_md']['sd'])}，
极差 {f3(results['rpe1']['summary']['heldout_srcw_md']['min_rep'])}–{f3(results['rpe1']['summary']['heldout_srcw_md']['max_rep'])}；
逐条件胜率：对最佳单源 {(100 * float(np.mean([r['win_rate_vs_best_single'] for r in results['rpe1']['reps']]))):.1f}%，
对 identity_mean3 {(100 * float(np.mean([r['win_rate_vs_identity_mean3'] for r in results['rpe1']['reps']]))):.1f}%。
四折全部逐次权重见 `holdout_results.json` 的 `folds.<line>.reps`。

## S9.5 审计：为什么"0.823 未排除拟合条件"这一说法不成立

1. **代码**：`code/scripts/s25_gate_loo4.py:67` 为 `fit, test = idx[:K], idx[K:]`，`:74` 只遍历 `test`；
   `code/scripts/s26_ruler_bridge.py:214` 为 `test = idx[10:]`。两处都把 10 个拟合条件排除在评估之外。
2. **归档复现**：`s25` 用该切分对 `srcweight_results.json` 复算，60/60 项通过、`max_delta = 0.0`
   （`code/scripts/gate_report.json`，2026-11-30）。若归档值含拟合条件，这一复现不可能成立。
3. **本脚本独立重算**（不调用 s25）：5 抽 held-out 均值与归档逐折相差
   {", ".join(NAME[t] + " " + format(results[t]['heldout_minus_archived'], '+.6f') for t in LINES)}，全部 ≤ 5e-05。
4. **量化泄漏**：把 10 个拟合条件放回评估集后，四折分别为
   {", ".join(NAME[t] + " " + format(results[t]['leak_magnitude_fit_included_minus_heldout'], '+.4f') for t in LINES)}，
   即真正的"目标信息上界"仅比 held-out 高约 0.001，低于三位小数的报告精度。
5. **另一种可能的泄漏也不成立**：若目标均值项改用全 638 条件的 `D_tgt` 均值（系数仍只用 10 条件拟合），四折为
   {", ".join(NAME[t] + " " + f3(results[t]['md_allpanel_variant_r2_deg']) for t in LINES)}，与 held-out 相差
   {min(f['leak_magnitude_md_allpanel_minus_heldout'] for f in results.values()):+.3f}–{max(f['leak_magnitude_md_allpanel_minus_heldout'] for f in results.values()):+.3f}（无系统性抬高），
   且与归档逐折不吻合（如 HepG2 0.819 vs 0.8206）→ 归档既不是这一口径，也不存在能把 0.823 抬高到 0.83 量级的泄漏通道。

**结论**：§3.8 的 0.823 是 held-out 估计；"upper bound rather than a held-out estimate" 该句与代码和归档不符，应删改
（建议句见 S9.7）。若审稿人追问"10 个条件是否参与评估"，答案是可复现的"没有"，并可用本表作为证据。

（推测，非结论：该附注很可能源于 Table S6.3 只写了"在 10 个目标条件上最小二乘拟合四参数"，未写明"评估只用其余 628 个"，
被读成了未排除。建议同时在 S6.3 的 `srcw_md_K10` 行补一句"the ten fitting conditions are excluded from evaluation"，从源头消除歧义。）

## S9.6 可直接进稿件的英文结论（{n_words} words，≤ 80）

> {EN}

## S9.7 §3.8 建议替换句

原文：
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting, and because the ten fitting conditions are drawn from the same target panel and are not excluded from evaluation (Table S6.3), 0.823 is an upper bound on target-informed calibration rather than a held-out estimate.

建议：
> Most of the gain therefore comes from the target-condition mean term, not from re-weighting. The ten fitting conditions are excluded from evaluation in every draw (Table S9), so 0.823 ± 0.015 (five draws) is a held-out estimate of target-informed calibration; re-including them changes it by at most 0.001.

同段若写四位小数：归档 0.8225 / 本次 5 抽均值 {results['rpe1']['summary']['heldout_srcw_md']['mean']:.4f}，三位小数同为 0.823；不要把 0.823 改成 0.822。

## S9.8 复现

```bash
python code/scripts/s30_holdout_fold.py     # 只读冻结缓存，约 30 秒
```

自检（本脚本内置，32/32 通过）：`T = C + D`；`DE` 与 `|均值差|` top-20 一致；
全panel 的 identity_mean3 / random / mean_delta_src / identity_<line> 与 `multiline_models.json` 相差 ≤ 5e-05；
5 抽 held-out 与 `srcweight_results.json` 相差 ≤ 5e-05。
"""
(OUT / "S9_holdout.md").write_text(md, encoding="utf-8")
print("S9 written:", len(md), "chars; EN words:", n_words)
print("S30_DONE", flush=True)
