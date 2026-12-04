#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""s28_t4_signed_rerank.py：用「有符号余弦」重算 T4 签名检索（只读原结果，不写回、不改动）。

问题背景
--------
run_t4_cki.py 的检索 top-K 用 |cos| 排序（第 188、277 行 `top = np.argsort(-np.abs(cos))[:10]`），
而同一脚本 perm_null() 的统计量是库内最大「有符号」余弦（第 28 行 `obs = np.max(signed cos)`）。
两套规则不一致：报告的 rank1 可能是强负相关条件，而 p 值对应的是正相关最大值。

本脚本
------
- 对同一批 14 个 query（GSE124715：2 细胞系 × {CKI,5FU} × {24h,48h} = 8；GSE125933：6 个）计算与
  K562 全部条件 delta 的完整余弦向量；
- 每个 query 输出 top-10 按 **有符号 cosine 降序**，并附该条件在 |cos| 排序下的名次；
- 用原脚本 perm_null()（import 复用，逐字不改）在同一 Dk/d 上复算 obs_max_cos / null_max_mean /
  null_max_p95 / p_emp，并给出 p_emp 的精确分数形式；
- 额外统计每个 query 全库正余弦条件数、top-10 中正余弦个数；
- 与已知结果逐条交叉校验，不一致写进 log.txt，不掩盖。

复用说明：perm_null() 与 cpm_log1p() 直接 import 自 run_t4_cki；k562_deltas() 逐行拷贝，唯一改动是
h5ad 路径指向包内 data_contracts/（原脚本硬编码的 data/processed/ 路径在本包内不存在）。原脚本未改动。

输出（results_runs/s28_t4_signed_<timestamp>/）
    t4_signed_retrieval.csv  line,query,rank,k562_condition,cosine_signed,rank_by_abs_cos
    t4_signed_null.csv       每个 query 的置换零分布
    s28_summary.json         每个 query 的 obs/p95/p、top1 基因与余弦、正余弦命中
    log.txt                  库大小、运行时间、与已知结果的差异
可重复：SEED=149；库内抽样 default_rng(SEED)；置换 default_rng(SEED*7919 + 序号)。
"""
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import run_t4_cki as T4  # noqa: E402  原脚本，仅 import 复用其函数，不修改

ROOT = Path(__file__).resolve().parents[2]          # 论文②投稿包
H5AD = ROOT / "data_contracts" / "replogle_k562_essential.h5ad"
GEO = ROOT / "data_raw" / "geo"
OUT_ROOT = ROOT / "results_runs"
SEED = T4.SEED                                      # 149
B = 1000

perm_null = T4.perm_null                            # 原脚本第 22-36 行，逐字复用
cpm_log1p = T4.cpm_log1p                            # 原脚本第 39-42 行，逐字复用


def k562_deltas(common_genes):
    """逐行拷贝自 run_t4_cki.k562_deltas；唯一改动：h5ad 路径 -> 包内 data_contracts/。

    一次遍历：返回 (条件 delta 矩阵 [n_cond × G], 条件名列表, ctrl_mean, keep)。
    """
    import anndata as ad
    a = ad.read_h5ad(H5AD, backed="r")
    gpos = {g: i for i, g in enumerate(a.var["gene_name"].astype(str))}
    cols = np.array([gpos[g] for g in common_genes if g in gpos], dtype=int)
    keep = [g for g in common_genes if g in gpos]
    cond = a.obs["condition"].astype(str).to_numpy()
    rng = np.random.default_rng(SEED)
    conds = sorted(set(cond) - {"ctrl"})
    means = np.zeros((len(conds) + 1, len(cols)), dtype=np.float64)
    for j, c in enumerate(conds):
        idx = np.where(cond == c)[0]
        if len(idx) > 200:
            idx = rng.choice(idx, 200, replace=False)
        s = a.X[idx][:, cols]
        m = s.toarray() if hasattr(s, "toarray") else np.asarray(s)
        means[j] = m.mean(axis=0)
    ctrl_idx = np.where(cond == "ctrl")[0]
    if len(ctrl_idx) > 2000:
        ctrl_idx = rng.choice(ctrl_idx, 2000, replace=False)
    s = a.X[ctrl_idx][:, cols]
    m = s.toarray() if hasattr(s, "toarray") else np.asarray(s)
    means[-1] = m.mean(axis=0)
    a.file.close()
    D = means[:-1] - means[-1][None, :]
    return D, conds, means[-1], keep


def p_emp_fraction(p_emp):
    """把 perm_null 返回的 p_emp 还原成精确分数：0 次超过 -> 1/1001，其余 k/1000。"""
    if abs(p_emp - 1.0 / (B + 1)) < 1e-12:
        return "1/1001"
    k = int(round(p_emp * B))
    return f"{k}/{B}"


class Recorder:
    """收集逐 query 结果；null 随机种子按 (SEED*7919 + query 序号) 逐 run 递增。"""

    def __init__(self):
        self.rows = []
        self.nulls = []
        self.summary = []
        self.abs_top = {}
        self.null_idx = 0

    def begin_gse(self):
        """每个 GSE run 重置置换序号：原脚本用 len(null_rows)，即每个 run 内 0 起。"""
        self.null_idx = 0

    def add(self, line, query, Dk, d, conds_k, n_cond_total):
        cos = (Dk @ d) / (np.linalg.norm(Dk, axis=1) * np.linalg.norm(d) + 1e-12)

        abs_order = np.argsort(-np.abs(cos), kind="stable")
        rank_abs = np.empty(cos.shape[0], dtype=int)
        rank_abs[abs_order] = np.arange(1, cos.shape[0] + 1)
        self.abs_top[(line, query)] = [conds_k[i] for i in abs_order[:10]]

        signed_order = np.argsort(-cos, kind="stable")
        top = signed_order[:10]
        for r, ti in enumerate(top):
            self.rows.append({"line": line, "query": query, "rank": r + 1,
                              "k562_condition": conds_k[ti],
                              "cosine_signed": float(cos[ti]),
                              "rank_by_abs_cos": int(rank_abs[ti])})

        seed_i = SEED * 7919 + self.null_idx
        self.null_idx += 1
        obs, nm, p95, pe = perm_null(Dk, d, np.random.default_rng(seed_i), B=B)
        self.nulls.append({"line": line, "query": query, "obs_max_cos": obs,
                           "null_max_mean": nm, "null_max_p95": p95,
                           "p_emp": pe, "p_emp_exact": p_emp_fraction(pe), "B": B})

        top1 = int(signed_order[0])
        abs1 = int(abs_order[0])
        n_pos = int((cos > 0).sum())
        n_pos_top = int((cos[top] > 0).sum())
        self.summary.append({
            "line": line, "query": query, "null_seed": seed_i,
            "n_conditions": int(n_cond_total), "n_genes": int(Dk.shape[1]),
            "obs_max_cos": obs, "null_max_mean": nm, "null_max_p95": p95,
            "p_emp": pe, "p_emp_exact": p_emp_fraction(pe),
            "signed_rank1_k562_condition": conds_k[top1],
            "signed_rank1_cosine": float(cos[top1]),
            "signed_rank1_rank_by_abs_cos": int(rank_abs[top1]),
            "signed_rank1_is_positive": bool(cos[top1] > 0),
            "abs_rank1_k562_condition": conds_k[abs1],
            "abs_rank1_cosine": float(cos[abs1]),
            "n_pos_conditions": n_pos,
            "n_pos_in_top10": n_pos_top,
            "has_positive_signed_hit": bool(n_pos_top > 0),
            "cos_max_minus_obs": float(np.max(cos) - obs),
        })


def run_124715(rec, log):
    """GSE124715：数据读取 / Entrez→Symbol / CPM+log1p / control=vehicle 与 run_t4_cki.run_124715 一致。"""
    log("GSE124715：Entrez→Symbol 映射 ...")
    rec.begin_gse()
    gi = pd.read_csv(GEO / "Homo_sapiens.gene_info.gz", sep="\t", compression="gzip",
                     usecols=["GeneID", "Symbol"]).drop_duplicates("GeneID")
    e2s = dict(zip(gi["GeneID"].astype(str), gi["Symbol"].astype(str)))
    mats = {}
    for f, tag in [("GSE124715_Hep_G2_refGenes_raw_counts.csv.gz", "HEPG2"),
                   ("GSE124715_MDA-MB-231_refGenes_raw_counts.csv.gz", "MDA")]:
        df = pd.read_csv(GEO / f, index_col=0)
        syms = [e2s.get(str(i)) for i in df.index]
        ok = [s is not None for s in syms]
        df = df.loc[ok]
        df.index = [s for s in syms if s is not None]
        df = df.groupby(level=0).mean()
        mats[tag] = df
        log(f"  {tag}: {df.shape[0]} 基因 × {df.shape[1]} 样本")
    log("  CPM+log1p 归一化 ...")
    for tag in mats:
        mats[tag] = pd.DataFrame(cpm_log1p(mats[tag].to_numpy(dtype=np.float64)),
                                 index=mats[tag].index, columns=mats[tag].columns)
    all_syms = set(mats["HEPG2"].index) | set(mats["MDA"].index)
    D, conds_k, ctrl_k, keep = k562_deltas(sorted(all_syms))
    sym_pos = {g: i for i, g in enumerate(keep)}
    log(f"  K562 delta 库：{len(conds_k)} 条件 × {len(keep)} 公共基因（124715 基因空间）")
    lib = {"gse": "GSE124715", "n_conditions": len(conds_k), "n_genes": len(keep)}

    pearson = {}
    for tag in ["HEPG2", "MDA"]:
        df = mats[tag]
        common = [g for g in keep if g in df.index]
        pos = {g: i for i, g in enumerate(df.index)}
        cols = np.array([pos[g] for g in common], dtype=int)
        kcol = np.array([sym_pos[g] for g in common], dtype=int)
        X = df.to_numpy()[cols].T
        samples = list(df.columns)

        def mean_of(pat):
            cs = [i for i, s in enumerate(samples) if s.startswith(pat)]
            return X[cs].mean(axis=0), len(cs)

        for time in ["24h", "48h"]:
            ctrl, n_c = mean_of(f"{time}-VC")
            for treat, label in [("CKI", "CKI"), ("5FU", "5FU")]:
                true, n_t = mean_of(f"{time}-{treat}")
                d = true - ctrl
                rec.add(tag, f"{label}@{time}", D[:, kcol], d, conds_k, len(conds_k))
                if treat == "CKI":
                    fu, _ = mean_of(f"{time}-5FU")
                    pearson[f"{tag}|{time}"] = float(np.corrcoef(d, fu - ctrl)[0, 1])
    for k, v in pearson.items():
        log(f"  CKI vs 5FU delta pearson {k}={v:.4f}")
    return lib, pearson


def run_125933(rec, log):
    """GSE125933：符号直读 / CPM+log1p / control=UT24（单药）或 G50/G75（联合臂）与 run_125933 一致。"""
    log("GSE125933：读取计数矩阵（符号直读）...")
    rec.begin_gse()
    df = pd.read_csv(GEO / "GSE125933_refGenes_raw_count.txt.gz", sep="\t", index_col=0)
    df = df.groupby(level=0).mean()
    log(f"  矩阵 {df.shape}")
    df = pd.DataFrame(cpm_log1p(df.to_numpy(dtype=np.float64)), index=df.index, columns=df.columns)
    all_syms = set(df.index)
    D, conds_k, ctrl_k, keep = k562_deltas(sorted(all_syms))
    sym_pos = {g: i for i, g in enumerate(keep)}
    log(f"  K562 delta 库：{len(conds_k)} 条件 × {len(keep)} 公共基因（125933 基因空间）")
    lib = {"gse": "GSE125933", "n_conditions": len(conds_k), "n_genes": len(keep)}

    common = [g for g in keep if g in df.index]
    pos = {g: i for i, g in enumerate(df.index)}
    cols = np.array([pos[g] for g in common], dtype=int)
    kcol = np.array([sym_pos[g] for g in common], dtype=int)
    X = df.to_numpy()[cols].T
    samples = list(df.columns)

    def mean_of(pat):
        cs = [i for i, s in enumerate(samples) if s.startswith(pat + "_") or s == pat]
        return X[cs].mean(axis=0), len(cs)

    ctrl, n_c = mean_of("UT24")
    assert n_c > 0
    for label, pat, ctrl_pat in [("CKI_1mg", "C1", None), ("CKI_2mg", "C2", None),
                                 ("CKI_1mg+G50", "C1_G50", "G50"), ("CKI_1mg+G75", "C1_G75", "G75"),
                                 ("CKI_2mg+G50", "C2_G50", "G50"), ("CKI_2mg+G75", "C2_G75", "G75")]:
        true, n_t = mean_of(pat)
        base_ctrl = ctrl if ctrl_pat is None else mean_of(ctrl_pat)[0]
        d = true - base_ctrl
        rec.add("H1975", label, D[:, kcol], d, conds_k, len(conds_k))
    return lib, {}


def compare_old_csv(log, rec, gse_tag):
    """与既有 run 的 t4_signature_retrieval.csv（|cos| 排序）逐 query 对照。只读。"""
    pat = f"baselines_t4_gse{gse_tag}_T4_s149_cpu*"
    cands = sorted(OUT_ROOT.glob(pat))
    if not cands:
        log(f"[交叉校验] 未找到既有 {pat} run，跳过 CSV 对照（空结果）")
        return []
    old_dir = cands[-1]
    csv = old_dir / "t4_signature_retrieval.csv"
    if not csv.exists():
        log(f"[交叉校验] {old_dir.name} 无 t4_signature_retrieval.csv，跳过")
        return []
    old = pd.read_csv(csv)
    mine = [s for s in rec.summary if (gse_tag == "124715" and s["line"] != "H1975")
            or (gse_tag == "125933" and s["line"] == "H1975")]
    out = []
    for s in mine:
        o = old[(old["line"] == s["line"]) & (old["query"] == s["query"])].sort_values("rank")
        n_old = len(o)
        my_cos = {r["k562_condition"]: r["cosine_signed"]
                  for r in rec.rows if r["line"] == s["line"] and r["query"] == s["query"]}
        max_d = 0.0
        for _, r in o.iterrows():
            if r["k562_condition"] in my_cos:
                max_d = max(max_d, abs(float(r["cosine"]) - my_cos[r["k562_condition"]]))
        my_abs = rec.abs_top[(s["line"], s["query"])]
        order_ok = (n_old > 0 and list(o["k562_condition"]) == my_abs[:n_old])
        ok = order_ok and max_d < 1e-6
        msg = (f"[交叉校验] {s['line']} {s['query']}: 旧CSV(|cos|序) top{n_old} 与本次 |cos| 序"
               f"{'一致' if order_ok else '不一致'}；同条件 |cosine| 最大差 {max_d:.2e} -> "
               f"{'复现' if ok else '有差异'}")
        log(msg)
        out.append({"gse": gse_tag, "line": s["line"], "query": s["query"],
                    "old_run": old_dir.name, "old_top_n": int(n_old),
                    "order_identical": bool(order_ok), "max_abs_cosine_diff": max_d,
                    "reproduced": bool(ok)})
    return out


def check_known(log, rec, pearson, libs):
    """与任务 context 给出的已知结果逐条对照；返回差异清单（供 log 与 summary）。"""
    # (line, query) -> (已知 |cos| rank1 基因, 余弦下限, 余弦上限)
    known_abs = {
        ("HEPG2", "CKI@24h"): ("TTK", 0.30, 0.38),
        ("HEPG2", "CKI@48h"): ("TTK", 0.30, 0.38),
        ("MDA", "CKI@24h"): ("TTK", 0.30, 0.38),
        ("MDA", "CKI@48h"): ("TTK", 0.30, 0.38),
        ("HEPG2", "5FU@24h"): ("RRP12", 0.26, 0.29),
        ("MDA", "5FU@24h"): ("RRP12", 0.26, 0.29),
        ("HEPG2", "5FU@48h"): ("SCAF1", -0.28, -0.25),
        ("MDA", "5FU@48h"): ("SCAF1", -0.28, -0.25),
        ("H1975", "CKI_1mg"): ("GBF1", 0.44, 0.47),
        ("H1975", "CKI_2mg"): ("SMC2", 0.38, 0.41),
        ("H1975", "CKI_1mg+G50"): ("CHEK1", -0.34, -0.31),
        ("H1975", "CKI_1mg+G75"): ("ATP6V1B2", -0.28, -0.25),
        ("H1975", "CKI_2mg+G50"): ("ATP6V1B2", -0.31, -0.28),
        ("H1975", "CKI_2mg+G75"): ("ATP6V1B2", -0.28, -0.25),
    }
    known_pearson = {"HEPG2|24h": 0.081, "HEPG2|48h": -0.019,
                     "MDA|24h": 0.082, "MDA|48h": -0.018}
    known_lib = {"124715": (1092, 4699), "125933": (1092, 4819)}

    diffs = []
    log("[交叉校验] 已知结果逐条对照（已知值均按 |cos| 排序，用于验证复现保真度）")
    for s in rec.summary:
        key = (s["line"], s["query"])
        if key not in known_abs:
            continue
        g, lo, hi = known_abs[key]
        got_g = s["abs_rank1_k562_condition"].replace("+ctrl", "")
        got_c = s["abs_rank1_cosine"]
        ok = (got_g == g) and (lo - 1e-9 <= got_c <= hi + 1e-9)
        log(f"  {'OK  ' if ok else '差异'} {s['line']} {s['query']}: 期望 |cos| rank1={g} "
            f"[{lo:+.3f},{hi:+.3f}]；实测 {got_g} {got_c:+.4f}")
        if not ok:
            diffs.append({"item": "abs_rank1", "line": s["line"], "query": s["query"],
                          "expected": f"{g} in [{lo},{hi}]", "observed": f"{got_g} {got_c:.4f}"})
    for k, exp in known_pearson.items():
        if k not in pearson:
            continue
        got = pearson[k]
        ok = abs(got - exp) <= 0.002
        log(f"  {'OK  ' if ok else '差异'} pearson CKI-vs-5FU {k}: 期望 {exp:+.3f}；实测 {got:+.4f}")
        if not ok:
            diffs.append({"item": "pearson", "key": k, "expected": exp, "observed": got})
    for gse, (nc, ng) in known_lib.items():
        lib = [x for x in libs if x["gse"].endswith(gse)][0]
        ok = (lib["n_conditions"], lib["n_genes"]) == (nc, ng)
        log(f"  {'OK  ' if ok else '差异'} 库大小 {gse}: 期望 {nc}×{ng}；实测 "
            f"{lib['n_conditions']}×{lib['n_genes']}")
        if not ok:
            diffs.append({"item": "library", "gse": gse, "expected": f"{nc}x{ng}",
                          "observed": f"{lib['n_conditions']}x{lib['n_genes']}"})
    # 逐 query 复核：obs_max_cos 必须等于有符号余弦向量的最大值
    for s in rec.summary:
        if abs(s["cos_max_minus_obs"]) > 1e-9:
            diffs.append({"item": "obs_vs_max_cos", "line": s["line"], "query": s["query"],
                          "observed": s["cos_max_minus_obs"]})
            log(f"  差异 {s['line']} {s['query']}: max(cos)-obs={s['cos_max_minus_obs']:.2e}")
    return diffs


def main():
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass
    t0 = time.time()
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    run_dir = OUT_ROOT / f"s28_t4_signed_{stamp}"
    n = 2
    while run_dir.exists():
        run_dir = OUT_ROOT / f"s28_t4_signed_{stamp}-{n}"
        n += 1
    run_dir.mkdir(parents=True)

    def log(msg):
        line = f"[{datetime.now().isoformat(timespec='seconds')}] {msg}"
        print(line, flush=True)
        with (run_dir / "log.txt").open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    log(f"s28_t4_signed_rerank.py 启动；SEED={SEED}，B={B}，h5ad={H5AD}")
    log("排序规则：有符号 cosine 降序取 top-10；同时给出每个条件在 |cos| 降序下的名次。")
    log("库构建：k562_deltas() 逐行拷贝自 run_t4_cki（仅 h5ad 路径改指 data_contracts/）；"
        "perm_null()/cpm_log1p() 直接 import 自 run_t4_cki。")

    rec = Recorder()
    lib1, pearson = run_124715(rec, log)
    lib2, _ = run_125933(rec, log)
    libs = [lib1, lib2]

    comp = compare_old_csv(log, rec, "124715") + compare_old_csv(log, rec, "125933")
    diffs = check_known(log, rec, pearson, libs)

    df_r = pd.DataFrame(rec.rows, columns=["line", "query", "rank", "k562_condition",
                                           "cosine_signed", "rank_by_abs_cos"])
    df_r.to_csv(run_dir / "t4_signed_retrieval.csv", index=False)
    pd.DataFrame(rec.nulls).to_csv(run_dir / "t4_signed_null.csv", index=False)

    elapsed = time.time() - t0
    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "script": "code/scripts/s28_t4_signed_rerank.py",
        "seed": SEED,
        "null": {"B": B, "statistic": "库内最大有符号余弦（gene-label 置换）",
                 "seed_rule": "default_rng(SEED*7919 + query_index)，query_index 在每个 GSE run 内从 0 起"},
        "ranking": "top-10 按有符号 cosine 降序；rank_by_abs_cos 为同一条件在 |cos| 降序下的名次",
        "library": libs,
        "n_queries": len(rec.summary),
        "queries": rec.summary,
        "pearson_cki_vs_5fu": pearson,
        "known_result_differences": diffs,
        "old_csv_comparison": comp,
        "elapsed_sec": round(elapsed, 1),
    }
    (run_dir / "s28_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    log(f"库大小：GSE124715 {lib1['n_conditions']} 条件 × {lib1['n_genes']} 基因；"
        f"GSE125933 {lib2['n_conditions']} 条件 × {lib2['n_genes']} 基因")
    log(f"query 数：{len(rec.summary)}（输出 {len(df_r)} 行 top-10）")
    for s in rec.summary:
        log(f"  有符号 rank1 {s['line']:6s} {s['query']:12s} -> "
            f"{s['signed_rank1_k562_condition']:14s} cos={s['signed_rank1_cosine']:+.4f} "
            f"(|cos| 名次 {s['signed_rank1_rank_by_abs_cos']})；正余弦 {s['n_pos_conditions']}/"
            f"{s['n_conditions']}，top10 正 {s['n_pos_in_top10']}/10，p={s['p_emp_exact']}")
    log(f"已知结果差异条数：{len(diffs)}（逐条见上方；0 表示全部复现）")
    log(f"运行时间：{elapsed:.1f} s")
    log(f"输出目录：{run_dir}")
    print("S28_DONE", flush=True)


if __name__ == "__main__":
    main()
