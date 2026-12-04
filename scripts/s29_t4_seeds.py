#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""s29_t4_seeds.py：T4 跨体系批量转移评测的三种子复算（149/150/151）。

目的
----
T4 既有结果只有单种子（149）。本脚本在同一套数据/协议/指标下把种子扩到 149/150/151，
逐种子重跑 GSE124715（HepG2 + MDA-MB-231）与 GSE125933（H1975），给出「指标×方法×GSE」的
三种子均值±样本标准差（ddof=1），并检查稿件 §3.7 依赖的两条定性结论是否随种子改变：
  1) GSE124715 四臂 CKI 单药是否仍以 TTK 为有符号 rank-1；
  2) H1975 CKI_1mg / CKI_2mg 的 rank-1 基因是否仍为 GBF1 / SMC2。

复用与改动边界
--------------
- import run_t4_cki：直接复用 perm_null()、cpm_log1p()、k562_deltas()（原脚本逐字未改）；
- 数据读取（Entrez→Symbol、groupby 去重、CPM+log1p）与 control 定义（{time}-VC / UT24 /
  G50 / G75）逐行对齐 run_124715() 与 run_125933()；不调用这两个函数本身（它们会 runlib.begin
  新建 run 目录并写 metrics，本脚本只写自己的 s29 目录）；
- 种子：先写模块级 run_t4_cki.SEED，再调 k562_deltas()（库内每条件 ≤200 细胞、ctrl ≤2000 细胞
  的抽样随种子变化）；置换零假设 rng = default_rng(SEED*7919 + 该 GSE 内 query 序号)，
  只由 (SEED, 序号) 决定；
- 检索排序：CSV 的 top-5 用「有符号 cosine 降序」（与 s28 口径一致）；脚本内部同时记录 |cos|
  名次，便于与既有 run 的 |cos| 排序对照；
- 复现闸门：seed=149 必须与既有 run 逐值一致（<1e-9）才继续 150/151，否则写 summary 后退出。

输出（results_runs/s29_t4_seeds_<timestamp>/）
    t4_seeds_metrics.csv      gse,metric,method,seed149,seed150,seed151,mean,sd
    t4_seeds_retrieval.csv    line,query,seed,rank,k562_condition,cosine（每 seed 每 query 有符号 top-5）
    s29_summary.json          逐 seed 聚合、复现闸门明细、rank-1 稳健性
    log.txt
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

import metrics as M  # noqa: E402
import run_t4_cki as T4  # noqa: E402  原脚本，仅 import 复用，不修改

PKG = Path(__file__).resolve().parents[2]           # 论文②投稿包
GEO = PKG / "data_raw" / "geo"
RUNS = PKG / "results_runs"
SEEDS = (149, 150, 151)
B = 1000
TOL = 1e-9
METRICS = ["pearson_deg", "mse_deg", "r2_deg", "jaccard_top20"]
METHODS = ["mean_passthrough", "linear_transfer"]

OLD_124715 = RUNS / "baselines_t4_gse124715_T4_s149_cpu20261102-233912-2dcc"
OLD_125933 = RUNS / "baselines_t4_gse125933_T4_s149_cpu20261102-234019-5f37"
S28_DIR = RUNS / "s28_t4_signed_20261130-215229"


# ---------------------------------------------------------------- 数据读取（与 run_t4_cki 逐行一致）
def load_124715(log):
    """GSE124715：Entrez 行 ID → Symbol，按 Symbol 取均值；返回 {tag: log-CPM DataFrame}。"""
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
    for tag in mats:
        mats[tag] = pd.DataFrame(T4.cpm_log1p(mats[tag].to_numpy(dtype=np.float64)),
                                 index=mats[tag].index, columns=mats[tag].columns)
    log("  CPM+log1p 完成")
    return mats


def load_125933(log):
    """GSE125933：符号直读；返回 log-CPM DataFrame。"""
    df = pd.read_csv(GEO / "GSE125933_refGenes_raw_count.txt.gz", sep="\t", index_col=0)
    df = df.groupby(level=0).mean()
    log(f"  矩阵 {df.shape}")
    df = pd.DataFrame(T4.cpm_log1p(df.to_numpy(dtype=np.float64)), index=df.index, columns=df.columns)
    return df


def build_library(gene_space, seed, log):
    """覆盖模块级 SEED 后调用原脚本 k562_deltas()；返回 (D, conds, ctrl_mean, keep)。"""
    T4.SEED = int(seed)
    D, conds_k, ctrl_k, keep = T4.k562_deltas(sorted(gene_space))
    log(f"  K562 delta 库（SEED={seed}）：{len(conds_k)} 条件 × {len(keep)} 公共基因")
    return D, conds_k, ctrl_k, keep


# ---------------------------------------------------------------- 评测（协议/对照与 run_t4_cki 一致）
def eval_124715(mats, D, conds_k, keep, seed):
    """返回 (per_condition 记录, 有符号 top-5 检索记录, 置换零假设记录, 全库余弦 {query: cos})。"""
    recs, retr, nulls, cosmap = [], [], [], {}
    sym_pos = {g: i for i, g in enumerate(keep)}
    global_delta = D.mean(axis=0)
    for tag in ["HEPG2", "MDA"]:
        df = mats[tag]
        common = [g for g in keep if g in df.index]
        pos = {g: i for i, g in enumerate(df.index)}
        cols = np.array([pos[g] for g in common], dtype=int)
        kcol = np.array([sym_pos[g] for g in common], dtype=int)
        X = df.to_numpy()[cols].T  # samples × common genes（log-CPM）
        samples = list(df.columns)

        def mean_of(pat):
            cs = [i for i, s in enumerate(samples) if s.startswith(pat)]
            return X[cs].mean(axis=0), len(cs)

        for time in ["24h", "48h"]:
            ctrl, n_c = mean_of(f"{time}-VC")
            for treat, label in [("CKI", "CKI"), ("5FU", "5FU")]:
                true, n_t = mean_of(f"{time}-{treat}")
                de = M.de_top_genes(X[[i for i, s in enumerate(samples) if s.startswith(f"{time}-VC")]],
                                    X[[i for i, s in enumerate(samples) if s.startswith(f"{time}-{treat}")]],
                                    n_top=20)
                preds = {"mean_passthrough": ctrl,
                         "linear_transfer": ctrl + global_delta[kcol]}
                for method, p in preds.items():
                    recs.append({"line": tag, "condition": f"{label}@{time}", "method": method,
                                 "pearson_deg": M.pearson_deg(p, true, de),
                                 "mse_deg": M.mse_top20(p, true, de),
                                 "r2_deg": M.r2_deg(p, true, de),
                                 "jaccard_top20": M.jaccard_topk(p - ctrl, true - ctrl, k=20)})
                d = true - ctrl
                Dk = D[:, kcol]
                cos = (Dk @ d) / (np.linalg.norm(Dk, axis=1) * np.linalg.norm(d) + 1e-12)
                cosmap[f"{tag}|{label}@{time}"] = cos
                abs_order = np.argsort(-np.abs(cos), kind="stable")
                rank_abs = np.empty(cos.shape[0], dtype=int)
                rank_abs[abs_order] = np.arange(1, cos.shape[0] + 1)
                signed_order = np.argsort(-cos, kind="stable")
                for r, ti in enumerate(signed_order[:5]):
                    retr.append({"line": tag, "query": f"{label}@{time}", "seed": int(seed),
                                 "rank": r + 1, "k562_condition": conds_k[ti],
                                 "cosine": float(cos[ti])})
                obs_m, nm, p95, pe = T4.perm_null(Dk, d, np.random.default_rng(seed * 7919 + len(nulls)), B=B)
                nulls.append({"line": tag, "query": f"{label}@{time}", "obs_max_cos": obs_m,
                              "null_max_mean": nm, "null_max_p95": p95, "p_emp": pe, "B": B,
                              "null_seed": int(seed * 7919 + len(nulls)),
                              "signed_rank1": conds_k[signed_order[0]],
                              "signed_rank1_cosine": float(cos[signed_order[0]]),
                              "signed_rank1_rank_by_abs_cos": int(rank_abs[signed_order[0]]),
                              "abs_rank1": conds_k[abs_order[0]],
                              "n_pos_conditions": int((cos > 0).sum())})
    return recs, retr, nulls, cosmap


def eval_125933(df, D, conds_k, keep, seed):
    """返回 (per_condition 记录, 有符号 top-5 检索记录, 置换零假设记录, 全库余弦 {query: cos})。"""
    recs, retr, nulls, cosmap = [], [], [], {}
    sym_pos = {g: i for i, g in enumerate(keep)}
    global_delta = D.mean(axis=0)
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
    ctrl_rows = X[[i for i, s in enumerate(samples) if s.startswith("UT24")]]
    for label, pat, ctrl_pat in [("CKI_1mg", "C1", None), ("CKI_2mg", "C2", None),
                                 ("CKI_1mg+G50", "C1_G50", "G50"), ("CKI_1mg+G75", "C1_G75", "G75"),
                                 ("CKI_2mg+G50", "C2_G50", "G50"), ("CKI_2mg+G75", "C2_G75", "G75")]:
        true, n_t = mean_of(pat)
        rows_true = X[[i for i, s in enumerate(samples) if s.startswith(pat + "_")]]
        base_ctrl = ctrl if ctrl_pat is None else mean_of(ctrl_pat)[0]
        base_rows = ctrl_rows if ctrl_pat is None else X[
            [i for i, s in enumerate(samples) if s.startswith(ctrl_pat + "_")]]
        de = M.de_top_genes(base_rows, rows_true, n_top=20)
        preds = {"mean_passthrough": base_ctrl,
                 "linear_transfer": base_ctrl + global_delta[kcol]}
        for method, p in preds.items():
            recs.append({"line": "H1975", "condition": label, "method": method,
                         "pearson_deg": M.pearson_deg(p, true, de),
                         "mse_deg": M.mse_top20(p, true, de),
                         "r2_deg": M.r2_deg(p, true, de),
                         "jaccard_top20": M.jaccard_topk(p - base_ctrl, true - base_ctrl, k=20)})
        d = true - base_ctrl
        Dk = D[:, kcol]
        cos = (Dk @ d) / (np.linalg.norm(Dk, axis=1) * np.linalg.norm(d) + 1e-12)
        cosmap[f"H1975|{label}"] = cos
        abs_order = np.argsort(-np.abs(cos), kind="stable")
        rank_abs = np.empty(cos.shape[0], dtype=int)
        rank_abs[abs_order] = np.arange(1, cos.shape[0] + 1)
        signed_order = np.argsort(-cos, kind="stable")
        for r, ti in enumerate(signed_order[:5]):
            retr.append({"line": "H1975", "query": label, "seed": int(seed), "rank": r + 1,
                         "k562_condition": conds_k[ti], "cosine": float(cos[ti])})
        obs_m, nm, p95, pe = T4.perm_null(Dk, d, np.random.default_rng(seed * 7919 + len(nulls)), B=B)
        nulls.append({"line": "H1975", "query": label, "obs_max_cos": obs_m,
                      "null_max_mean": nm, "null_max_p95": p95, "p_emp": pe, "B": B,
                      "null_seed": int(seed * 7919 + len(nulls)),
                      "signed_rank1": conds_k[signed_order[0]],
                      "signed_rank1_cosine": float(cos[signed_order[0]]),
                      "signed_rank1_rank_by_abs_cos": int(rank_abs[signed_order[0]]),
                      "abs_rank1": conds_k[abs_order[0]],
                      "n_pos_conditions": int((cos > 0).sum())})
    return recs, retr, nulls, cosmap


def aggregate(recs):
    """按方法对条件取均值/样本标准差，与 run_t4_cki 的 summary 口径一致。"""
    df = pd.DataFrame(recs)
    out = {}
    for method, g in df.groupby("method"):
        num = g.select_dtypes(include=[float])
        out[method] = {k: {"mean": float(num[k].mean()), "std": float(num[k].std(ddof=1))}
                       for k in num.columns}
        out[method]["n_conditions"] = int(len(g))
    return out


# ---------------------------------------------------------------- seed=149 复现闸门
def compare_seed149(res, log):
    """与既有 seed149 run 逐值对比；返回 (ok, details)。任何 >1e-9 的差异都记为失败。"""
    details = {"tolerance": TOL, "items": {}, "failures": []}
    for gse, old_dir in [("GSE124715", OLD_124715), ("GSE125933", OLD_125933)]:
        mine = res[gse]["per_condition"]
        # 1) per_condition 四个指标逐行
        csv = old_dir / "per_condition_t4.csv"
        if not csv.exists():
            details["failures"].append({"item": "per_condition", "gse": gse, "reason": "旧 CSV 缺失"})
            log(f"[闸门] {gse}: 旧 per_condition_t4.csv 缺失 -> 失败")
            continue
        old = pd.read_csv(csv)
        new = pd.DataFrame(mine)
        key = ["line", "condition", "method"]
        m = old.merge(new, on=key, suffixes=("_old", "_new"), how="outer", indicator=True)
        unmatched = int((m["_merge"] != "both").sum())
        per_metric = {}
        for k in METRICS:
            d = np.abs(m[f"{k}_old"].to_numpy(dtype=float) - m[f"{k}_new"].to_numpy(dtype=float))
            per_metric[k] = {"max_abs_diff": float(np.nanmax(d)) if len(d) else None,
                             "n_rows": int(len(m))}
            if len(d) and np.nanmax(d) > TOL:
                bad = m.loc[np.nan_to_num(d) > TOL, key + [f"{k}_old", f"{k}_new"]]
                details["failures"].append({"item": "per_condition", "gse": gse, "metric": k,
                                            "rows": bad.to_dict("records")})
        details["items"][f"per_condition|{gse}"] = {
            "old_run": old_dir.name, "n_rows_old": int(len(old)), "n_rows_new": int(len(new)),
            "n_unmatched": unmatched, "per_metric": per_metric}
        log(f"[闸门] {gse} per_condition: {len(m)} 行，未配对 {unmatched}；最大差异 " +
            ", ".join(f"{k}={v['max_abs_diff']:.3e}" for k, v in per_metric.items()))
        if unmatched:
            details["failures"].append({"item": "per_condition", "gse": gse, "n_unmatched": unmatched})
        # 2) 旧 run 的 summary 均值（metrics.json）与本次聚合
        mj = old_dir / "metrics.json"
        if mj.exists():
            old_sum = json.loads(mj.read_text(encoding="utf-8"))["summary"]
            new_sum = res[gse]["summary"]
            worst, where = 0.0, ""
            for meth, d in old_sum.items():
                for k in METRICS:
                    dv = abs(float(d[k]["mean"]) - new_sum[meth][k]["mean"])
                    if dv > worst:
                        worst, where = dv, f"{meth}.{k}.mean"
            details["items"][f"summary_mean|{gse}"] = {"old_run": old_dir.name,
                                                       "max_abs_diff": worst, "argmax": where}
            log(f"[闸门] {gse} 方法级均值：与旧 metrics.json 最大差异 {worst:.3e}（{where}）")
            if worst > TOL:
                details["failures"].append({"item": "summary_mean", "gse": gse,
                                            "max_abs_diff": worst, "argmax": where})
    # 3) 置换零假设：obs_max_cos / null_max_p95 / p_emp
    old_null_124715 = pd.read_csv(OLD_124715 / "t4_retrieval_null.csv")
    old_null_125933 = json.loads((OLD_125933 / "metrics.json").read_text(
        encoding="utf-8"))["meta"]["retrieval_null_CKI"]
    for gse, old_rows, mine in [("GSE124715", old_null_124715.to_dict("records"),
                                 res["GSE124715"]["null"]),
                                ("GSE125933", old_null_125933, res["GSE125933"]["null"])]:
        om = {(r["line"], r["query"]): r for r in old_rows}
        mm = {(r["line"], r["query"]): r for r in mine}
        missing = [k for k in om if k not in mm]
        worst = {"obs_max_cos": 0.0, "null_max_p95": 0.0}
        p_bad = []
        for k, o in om.items():
            if k not in mm:
                continue
            for f in ("obs_max_cos", "null_max_p95"):
                worst[f] = max(worst[f], abs(float(o[f]) - float(mm[k][f])))
            if abs(float(o["p_emp"]) - float(mm[k]["p_emp"])) > 1e-12:
                p_bad.append({"query": list(k), "old": o["p_emp"], "new": mm[k]["p_emp"]})
        details["items"][f"null|{gse}"] = {
            "n_queries_old": len(om), "n_queries_new": len(mm),
            "missing_in_new": [list(k) for k in missing],
            "max_abs_diff": worst, "p_emp_mismatch": p_bad,
            "source": "t4_retrieval_null.csv" if gse == "GSE124715"
            else "metrics.json meta.retrieval_null_CKI（该 run 无 null CSV）"}
        log(f"[闸门] {gse} 置换零假设 {len(om)} query：obs 最大差 {worst['obs_max_cos']:.3e}，"
            f"p95 最大差 {worst['null_max_p95']:.3e}，p_emp 不一致 {len(p_bad)} 条")
        if missing or max(worst.values()) > TOL or p_bad:
            details["failures"].append({"item": "null", "gse": gse,
                                        "missing": [list(k) for k in missing],
                                        "max_abs_diff": worst, "p_emp_mismatch": p_bad})
    # 4) 旧 run 的 |cos| top-10 检索表：同条件余弦逐值对照（全库余弦已缓存）
    for gse, old_dir in [("GSE124715", OLD_124715), ("GSE125933", OLD_125933)]:
        old = pd.read_csv(old_dir / "t4_signature_retrieval.csv")
        cosmap = res[gse]["cosmap"]
        conds = res[gse]["conds"]
        pos_of = {c: i for i, c in enumerate(conds)}
        worst, miss, rank1_bad = 0.0, 0, []
        for _, r in old.iterrows():
            ck = f"{r['line']}|{r['query']}"
            if ck not in cosmap or r["k562_condition"] not in pos_of:
                miss += 1
                continue
            worst = max(worst, abs(float(r["cosine"]) - float(cosmap[ck][pos_of[r["k562_condition"]]])))
        for ck, cos in cosmap.items():
            o1 = old[((old["line"].astype(str) + "|" + old["query"].astype(str)) == ck)
                     & (old["rank"] == 1)]
            if len(o1):
                my_abs1 = conds[int(np.argsort(-np.abs(cos), kind="stable")[0])]
                if str(o1.iloc[0]["k562_condition"]) != my_abs1:
                    rank1_bad.append({"query": ck, "old": o1.iloc[0]["k562_condition"], "new": my_abs1})
        details["items"][f"retrieval_cos|{gse}"] = {
            "old_run": old_dir.name, "n_old_rows": int(len(old)), "n_unresolved": miss,
            "max_abs_diff": worst, "abs_rank1_mismatch": rank1_bad}
        log(f"[闸门] {gse} 旧 |cos| top-10：{len(old)} 行全部可解析={miss == 0}；"
            f"余弦最大差 {worst:.3e}；|cos| rank1 不一致 {len(rank1_bad)} 条")
        if miss or worst > TOL or rank1_bad:
            details["failures"].append({"item": "retrieval_cos", "gse": gse, "n_unresolved": miss,
                                        "max_abs_diff": worst, "abs_rank1_mismatch": rank1_bad})
    details["passed"] = not details["failures"]
    return details["passed"], details


def compare_s28(retr, log):
    """与 s28 有符号重算（seed149）对照 top-5 顺序与余弦。"""
    csv = S28_DIR / "t4_signed_retrieval.csv"
    if not csv.exists():
        log("[闸门] 未找到 s28 t4_signed_retrieval.csv，跳过有符号对照")
        return {"skipped": True}
    old = pd.read_csv(csv)
    old = old[old["rank"] <= 5]
    mine = {(r["line"], r["query"], r["rank"]): r for r in retr}
    order_bad, worst = [], 0.0
    for _, r in old.iterrows():
        m = mine.get((r["line"], r["query"], int(r["rank"])))
        if m is None or m["k562_condition"] != r["k562_condition"]:
            order_bad.append({"line": r["line"], "query": r["query"], "rank": int(r["rank"]),
                              "s28": r["k562_condition"], "s29": None if m is None else m["k562_condition"]})
        else:
            worst = max(worst, abs(m["cosine"] - float(r["cosine_signed"])))
    log(f"[闸门] s28 有符号 top-5：{len(old)} 行，顺序不一致 {len(order_bad)} 条，"
        f"余弦最大差 {worst:.3e}")
    return {"n_rows": int(len(old)), "order_mismatch": order_bad,
            "max_abs_cosine_diff": worst, "ok": (not order_bad) and worst <= TOL}


# ---------------------------------------------------------------- 主流程
def main():
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass
    t0 = time.time()
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    run_dir = RUNS / f"s29_t4_seeds_{stamp}"
    n = 2
    while run_dir.exists():
        run_dir = RUNS / f"s29_t4_seeds_{stamp}-{n}"
        n += 1
    run_dir.mkdir(parents=True)

    def log(msg):
        line = f"[{datetime.now().isoformat(timespec='seconds')}] {msg}"
        print(line, flush=True)
        with (run_dir / "log.txt").open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    log(f"s29_t4_seeds.py 启动；seeds={SEEDS}，B={B}，tol={TOL:g}")
    log("复用：run_t4_cki.perm_null / cpm_log1p / k562_deltas 直接 import；原脚本未修改。")
    log("种子：写入模块级 run_t4_cki.SEED 后建库；置换 rng=default_rng(SEED*7919+该 GSE 内序号)。")
    log("排序：CSV top-5 按有符号 cosine 降序；同时记录 |cos| 名次用于与既有 run 对照。")

    log("读取 GSE124715（Entrez→Symbol，CPM+log1p）...")
    mats = load_124715(log)
    log("读取 GSE125933（符号直读，CPM+log1p）...")
    df1975 = load_125933(log)

    def run_seed(seed):
        log(f"===== SEED={seed} =====")
        D1, conds1, ctrl1, keep1 = build_library(set(mats["HEPG2"].index) | set(mats["MDA"].index),
                                                  seed, log)
        r1, t1, n1, c1 = eval_124715(mats, D1, conds1, keep1, seed)
        D2, conds2, ctrl2, keep2 = build_library(set(df1975.index), seed, log)
        r2, t2, n2, c2 = eval_125933(df1975, D2, conds2, keep2, seed)
        out = {"GSE124715": {"per_condition": r1, "retrieval": t1, "null": n1, "cosmap": c1,
                             "conds": conds1, "library": {"n_conditions": len(conds1), "n_genes": len(keep1)}},
               "GSE125933": {"per_condition": r2, "retrieval": t2, "null": n2, "cosmap": c2,
                             "conds": conds2, "library": {"n_conditions": len(conds2), "n_genes": len(keep2)}}}
        for gse in ("GSE124715", "GSE125933"):
            out[gse]["summary"] = aggregate(out[gse]["per_condition"])
            s = out[gse]["summary"]
            log(f"  {gse}: R²(DE) mean_passthrough={s['mean_passthrough']['r2_deg']['mean']:+.4f} "
                f"linear_transfer={s['linear_transfer']['r2_deg']['mean']:+.4f}")
        del D1, D2
        return out

    # ---------- 先跑 seed 149 并过闸门
    res149 = run_seed(149)
    ok, gate = compare_seed149(res149, log)
    gate["s28_signed_check"] = compare_s28(
        [r for g in ("GSE124715", "GSE125933") for r in res149[g]["retrieval"]], log)
    if not ok or not gate["s28_signed_check"].get("ok", True):
        summary = {"status": "ABORTED_SEED149_MISMATCH", "seed": 149,
                   "generated_at": datetime.now().isoformat(timespec="seconds"),
                   "script": "code/scripts/s29_t4_seeds.py",
                   "message": "seed=149 未能复现既有 run（差异 >1e-9），按要求停止，未运行 150/151，未调参。",
                   "reproduction_gate": gate,
                   "library": {k: res149[k]["library"] for k in ("GSE124715", "GSE125933")}}
        (run_dir / "s29_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        log("!!! seed=149 复现失败：已停止，未运行 seed 150/151。差异明细见 s29_summary.json !!!")
        print("S29_ABORT_SEED149_MISMATCH", flush=True)
        sys.exit(1)
    log("[闸门] seed=149 全部逐值一致（<1e-9），继续 seed 150/151。")

    per_seed = {149: res149}
    for seed in (150, 151):
        per_seed[seed] = run_seed(seed)

    retr_all = [r for s in SEEDS for g in ("GSE124715", "GSE125933")
                for r in per_seed[s][g]["retrieval"]]

    # ---------------- 三 seed 汇总表
    rows = []
    for gse in ["GSE124715", "GSE125933"]:
        for metric in METRICS:
            for method in METHODS:
                vals = [per_seed[s][gse]["summary"][method][metric]["mean"] for s in SEEDS]
                rows.append({"gse": gse, "metric": metric, "method": method,
                             "seed149": vals[0], "seed150": vals[1], "seed151": vals[2],
                             "mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1))})
    pd.DataFrame(rows).to_csv(run_dir / "t4_seeds_metrics.csv", index=False, float_format="%.12g")
    pd.DataFrame(retr_all, columns=["line", "query", "seed", "rank", "k562_condition", "cosine"]) \
        .to_csv(run_dir / "t4_seeds_retrieval.csv", index=False, float_format="%.15g")

    # ---------------- rank-1 稳健性
    def rk(gse, seed):
        return {(r["line"], r["query"]): r for r in per_seed[seed][gse]["null"]}

    cki_arms = [("HEPG2", "CKI@24h"), ("HEPG2", "CKI@48h"), ("MDA", "CKI@24h"), ("MDA", "CKI@48h")]
    cki_rows = []
    for seed in SEEDS:
        d = rk("GSE124715", seed)
        for line, q in cki_arms:
            r = d[(line, q)]
            g = r["signed_rank1"].replace("+ctrl", "")
            cki_rows.append({"seed": int(seed), "line": line, "query": q, "gene": g,
                             "signed_rank1": r["signed_rank1"], "cosine": r["signed_rank1_cosine"],
                             "rank_by_abs_cos": r["signed_rank1_rank_by_abs_cos"],
                             "is_TTK": bool(g == "TTK")})
    ttk_by_seed = {int(s): bool(all(r["is_TTK"] for r in cki_rows if r["seed"] == s)) for s in SEEDS}

    h1975, expected = {}, {"CKI_1mg": "GBF1", "CKI_2mg": "SMC2"}
    for q in ("CKI_1mg", "CKI_2mg"):
        h1975[q] = []
        for seed in SEEDS:
            r = rk("GSE125933", seed)[("H1975", q)]
            h1975[q].append({"seed": int(seed), "gene": r["signed_rank1"].replace("+ctrl", ""),
                             "signed_rank1": r["signed_rank1"], "cosine": r["signed_rank1_cosine"],
                             "rank_by_abs_cos": r["signed_rank1_rank_by_abs_cos"],
                             "obs_max_cos": r["obs_max_cos"], "p_emp": r["p_emp"]})
    h1975_stable = {q: len({r["gene"] for r in h1975[q]}) == 1 for q in h1975}
    h1975_match = {q: all(r["gene"] == expected[q] for r in h1975[q]) for q in h1975}

    top5_by_seed = {str(s): {} for s in SEEDS}
    for s in SEEDS:
        for g in ("GSE124715", "GSE125933"):
            for r in per_seed[s][g]["retrieval"]:
                top5_by_seed[str(s)].setdefault(f"{g}|{r['line']}|{r['query']}", []).append(
                    {"rank": r["rank"], "k562_condition": r["k562_condition"], "cosine": r["cosine"]})

    three_seed = {}
    for gse in ["GSE124715", "GSE125933"]:
        three_seed[gse] = {}
        for method in METHODS:
            three_seed[gse][method] = {}
            for metric in METRICS:
                vals = [per_seed[s][gse]["summary"][method][metric]["mean"] for s in SEEDS]
                three_seed[gse][method][metric] = {
                    "values": {str(s): float(v) for s, v in zip(SEEDS, vals)},
                    "mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1))}
    # 条件级均值±sd（跨 seed），用于核对 sd=0 的情形
    per_cond_seed = {}
    for gse in ["GSE124715", "GSE125933"]:
        df = pd.DataFrame([dict(r, seed=s) for s in SEEDS for r in per_seed[s][gse]["per_condition"]])
        agg = df.groupby(["line", "condition", "method"]).agg(
            **{f"{k}_mean": (k, "mean") for k in METRICS},
            **{f"{k}_sd": (k, lambda x: float(np.std(x, ddof=1))) for k in METRICS}).reset_index()
        per_cond_seed[gse] = agg.to_dict("records")

    summary = {
        "status": "OK",
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "script": "code/scripts/s29_t4_seeds.py",
        "seeds": list(SEEDS),
        "n_conditions": {"GSE124715": 8, "GSE125933": 6},
        "seed_control": {
            "library": "写模块级 run_t4_cki.SEED 后调用 k562_deltas()；每条件 ≤200 细胞、ctrl ≤2000 细胞抽样随种子变",
            "permutation": "default_rng(SEED*7919 + 该 GSE 内 query 序号)；序号在每个 GSE 从 0 起（与原脚本 len(null_rows) 一致）",
            "B": B, "ranking": "有符号 cosine 降序（CSV top-5）；rank_by_abs_cos 为 |cos| 序名次"},
        "library": {str(s): {g: per_seed[s][g]["library"] for g in ("GSE124715", "GSE125933")} for s in SEEDS},
        "reproduction_gate": gate,
        "per_seed_summary": {str(s): {g: per_seed[s][g]["summary"] for g in ("GSE124715", "GSE125933")}
                             for s in SEEDS},
        "three_seed": three_seed,
        "per_condition_three_seed": per_cond_seed,
        "rank1_stability": {
            "gse124715_CKI_arms": cki_rows,
            "ttk_all_four_arms_by_seed": {str(k): v for k, v in ttk_by_seed.items()},
            "ttk_stable_across_seeds": bool(all(ttk_by_seed.values())),
            "h1975_single_agent": h1975,
            "h1975_stable_across_seeds": {q: bool(h1975_stable[q]) for q in h1975},
            "h1975_matches_manuscript_GBF1_SMC2": {q: bool(h1975_match[q]) for q in h1975},
            "expected_manuscript": expected},
        "top5_by_seed": top5_by_seed,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (run_dir / "s29_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    log("三 seed 汇总（mean±sd，sd=样本标准差 ddof=1；每个 seed 的值为该 GSE 内条件均值）：")
    for gse in ["GSE124715", "GSE125933"]:
        for method in METHODS:
            for metric in METRICS:
                t = three_seed[gse][method][metric]
                log(f"  {gse:10s} {method:16s} {metric:14s} = {t['mean']:+.4f} ± {t['sd']:.4f} "
                    f"[{t['values']['149']:+.4f}, {t['values']['150']:+.4f}, {t['values']['151']:+.4f}]")
    log("rank-1 稳健性（有符号 cosine 降序）：")
    for seed in SEEDS:
        log(f"  SEED={seed} GSE124715 CKI 四臂 rank1 = "
            + "; ".join(f"{r['line']} {r['query']}->{r['gene']}({r['cosine']:+.4f})"
                        for r in cki_rows if r["seed"] == seed)
            + f"；全部 TTK={ttk_by_seed[seed]}")
    for q in h1975:
        log(f"  CKI {q}: " + "; ".join(f"seed{r['seed']}={r['gene']}({r['cosine']:+.4f})"
                                       for r in h1975[q])
            + f"；稳定={h1975_stable[q]}，与稿件 {expected[q]} 一致={h1975_match[q]}")
    log(f"运行时间：{time.time() - t0:.1f} s；输出目录：{run_dir}")
    print("S29_DONE", flush=True)


if __name__ == "__main__":
    main()
