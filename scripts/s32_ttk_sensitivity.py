#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""s32_ttk_sensitivity.py：§3.7「TTK 领先第 2 名 CNOT1 仅 0.002–0.004」的敏感性分析。

问题
----
稿件 §3.7 报告：GSE124715 四臂（HEPG2/MDA × 24h/48h）CKI delta 与 K562 CRISPR delta 库的
有符号余弦 rank-1 均为 TTK（12/12 seeds），但与第 2 名 CNOT1 的差值只有 0.002–0.004。
本脚本量化该 rank-1 结论对三个因素的稳健性：
  (a) 细胞抽样规模：(N_CTRL, CAP) ∈ {(500,100), (2000,200), (5000,500)}
  (b) 基因面板：全交集（4,699 / 4,819）、top-5000 方差基因（另加 top-4000 / top-2000 作为真实缩减档）
  (c) 种子：149/150/151，仅基线配置 (2000,200)+全交集

复用与改动边界
--------------
- `cpm_log1p()`、`perm_null()`、`k562_deltas()` 所在的原脚本 `run_t4_cki.py` **逐字未改**；
- `cpm_log1p()` 直接 import 复用；
- `k562_deltas()` 的两个常量（每条件 CAP=200、ctrl N_CTRL=2000）是函数内字面量，无法从外部传入，
  故本脚本按原函数逐行重写为 `build_atlas_means(..., n_ctrl, cap, seed)`（唯一改动：两个常量参数化），
  并在基线 (2000,200)+seed149 上与原 `T4.k562_deltas()` 逐值比对（阈值 1e-12），不一致即中止——
  这条闸门保证「参数化副本」与原实现等价，敏感性结论才成立；
- 基因面板只是已算出的条件均值矩阵的列子集，因此面板维度不增加库构建开销。

按原实现逐字保留的语义（勿改）
------------------------------
- 每条件抽样：`if len(idx) > CAP: rng.choice(idx, CAP, replace=False)`（严格大于；无最低细胞数过滤，
  故库含全部 1,092 个非 ctrl 条件）；
- ctrl 抽样：`if len(ctrl_idx) > N_CTRL: rng.choice(..., N_CTRL, replace=False)`；
- rng = `default_rng(SEED)`，条件按 `sorted()` 顺序遍历，**仅在 cap 生效时才消耗随机数**；
- atlas 侧 delta = 原始 counts 均值差（原脚本未做 CPM，本脚本不改）；
- query 侧：整个基因矩阵先 CPM+log1p，再取交集基因列（与原脚本顺序一致）。

输出（results_runs/s32_ttk_sensitivity_<timestamp>/）
    sensitivity.csv   config × query：rank1 基因/余弦、与 #2 的差值、TTK/CNOT1 名次
    s32_summary.json  配置清单、TTK rank-1 计数、失败配置、闸门明细、结论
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

import run_t4_cki as T4  # noqa: E402  原脚本，仅 import 复用，不修改

PKG = Path(__file__).resolve().parents[2]           # 论文②投稿包
GEO = PKG / "data_raw" / "geo"
H5AD = PKG / "data_contracts" / "replogle_k562_essential.h5ad"
RUNS = PKG / "results_runs"

SEEDS = (149, 150, 151)
GRID = [(500, 100), (2000, 200), (5000, 500)]        # (N_CTRL, CAP)，seed 固定 149
BASE_N_CTRL, BASE_CAP = 2000, 200
PANEL_FULL = "full_intersection"
PANEL_BRIEF = [PANEL_FULL, "top5000_var"]            # 简报要求的 (b) 两档
PANEL_EXTRA = ["top4000_var", "top2000_var"]         # 额外档：本 atlas 仅 5,000 基因，top5000 与全交集重合
VAR_REF_CELLS = 3000                                 # 方差面板的固定参照细胞（文件顺序前 N 个 ctrl）
TOL = 1e-12

QUERIES = [
    ("GSE124715", "HEPG2", "CKI@24h", "A"),
    ("GSE124715", "HEPG2", "CKI@48h", "A"),
    ("GSE124715", "MDA", "CKI@24h", "A"),
    ("GSE124715", "MDA", "CKI@48h", "A"),
    ("GSE125933", "H1975", "CKI_1mg", "B"),
    ("GSE125933", "H1975", "CKI_2mg", "B"),
]


# ---------------------------------------------------------------- 数据读取（与 run_t4_cki 逐行一致）
def load_124715(log):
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
    log("  CPM+log1p 完成（整矩阵归一化后再取交集列，与 run_t4_cki 一致）")
    return mats


def load_125933(log):
    df = pd.read_csv(GEO / "GSE125933_refGenes_raw_count.txt.gz", sep="\t", index_col=0)
    df = df.groupby(level=0).mean()
    log(f"  矩阵 {df.shape}")
    df = pd.DataFrame(T4.cpm_log1p(df.to_numpy(dtype=np.float64)), index=df.index, columns=df.columns)
    return df


# ---------------------------------------------------------------- 库构建：k562_deltas() 的参数化副本
def build_atlas_means(a, cond, keep_union, n_ctrl, cap, seed, log):
    """逐行对齐 run_t4_cki.k562_deltas()，仅把 CAP=200 与 N_CTRL=2000 变为参数。

    返回 (D [n_cond × G], conds, ctrl_mean [G])；D 已减去 ctrl 均值（ctrl 行不返回）。
    """
    gpos = {g: i for i, g in enumerate(a.var["gene_name"].astype(str))}
    cols = np.array([gpos[g] for g in keep_union], dtype=int)
    rng = np.random.default_rng(seed)
    conds = sorted(set(cond) - {"ctrl"})
    means = np.zeros((len(conds) + 1, len(cols)), dtype=np.float64)
    n_cells = 0
    for j, c in enumerate(conds):
        idx = np.where(cond == c)[0]
        if len(idx) > cap:
            idx = rng.choice(idx, cap, replace=False)
        n_cells += len(idx)
        s = a.X[idx][:, cols]
        m = s.toarray() if hasattr(s, "toarray") else np.asarray(s)
        means[j] = m.mean(axis=0)
    ctrl_idx = np.where(cond == "ctrl")[0]
    if len(ctrl_idx) > n_ctrl:
        ctrl_idx = rng.choice(ctrl_idx, n_ctrl, replace=False)
    n_cells += len(ctrl_idx)
    s = a.X[ctrl_idx][:, cols]
    m = s.toarray() if hasattr(s, "toarray") else np.asarray(s)
    means[-1] = m.mean(axis=0)
    log(f"  库构建完成 N_CTRL={n_ctrl} CAP={cap} seed={seed}：{len(conds)} 条件 × {len(cols)} 基因，"
        f"实际使用细胞 {n_cells}（含 ctrl {len(ctrl_idx)}）")
    return means[:-1] - means[-1][None, :], conds, means[-1].copy()


def variance_panels(a, cond, keep_space, log):
    """在固定参照 ctrl 细胞上按 log1p-CPM 方差排序；返回 {panel: 基因列表(保持 keep_space 顺序)}。

    参照细胞 = 文件顺序前 VAR_REF_CELLS 个 ctrl 细胞：不随 N_CTRL/CAP/seed 变化，
    以隔离「面板」这一因素。
    """
    gpos = {g: i for i, g in enumerate(a.var["gene_name"].astype(str))}
    ctrl_idx = np.where(cond == "ctrl")[0][:VAR_REF_CELLS]
    cols = np.array([gpos[g] for g in keep_space], dtype=int)
    s = a.X[ctrl_idx][:, :]          # cells × 全部 atlas 基因
    m = s.toarray() if hasattr(s, "toarray") else np.asarray(s)
    expr = T4.cpm_log1p(m.astype(np.float64).T)      # 基因 × 细胞（cpm_log1p 按列求和为文库）
    var_all = expr.var(axis=1)
    var = var_all[cols]                              # 与 keep_space 对齐
    order = np.argsort(-var, kind="stable")
    ranks = np.empty(len(keep_space), dtype=int)
    ranks[order] = np.arange(1, len(keep_space) + 1)
    panels = {PANEL_FULL: list(keep_space)}
    for name, k in [("top5000_var", 5000), ("top4000_var", 4000), ("top2000_var", 2000)]:
        kk = min(k, len(keep_space))
        panels[name] = [keep_space[i] for i in np.sort(order[:kk])]   # 保持 keep_space 顺序
    log(f"  面板：全交集 {len(keep_space)} 基因；" +
        "，".join(f"{k}={len(v)}" for k, v in panels.items() if k != PANEL_FULL) +
        f"（atlas var 共 {a.n_vars}，参照 ctrl 细胞 {len(ctrl_idx)}）")
    return panels, var, ranks


# ---------------------------------------------------------------- 单 query 的 rank-1 计算
def cos_rank(D, d):
    """有符号余弦：cos = D·d / (||D||·||d||)，与 run_t4_cki 及 s28/s29 同式。"""
    den = np.linalg.norm(D, axis=1) * (np.linalg.norm(d) + 1e-12) + 1e-12
    return (D @ d) / den


def eval_query(cos, conds, line, query):
    order = np.argsort(-cos, kind="stable")
    r1, r2, r3 = int(order[0]), int(order[1]), int(order[2])
    row = {
        "line": line, "query": query,
        "rank1_condition": conds[r1], "rank1_gene": conds[r1].replace("+ctrl", ""),
        "rank1_cosine": float(cos[r1]),
        "rank2_condition": conds[r2], "rank2_gene": conds[r2].replace("+ctrl", ""),
        "rank2_cosine": float(cos[r2]),
        "rank3_gene": conds[r3].replace("+ctrl", ""), "rank3_cosine": float(cos[r3]),
        "margin_r1_minus_r2": float(cos[r1] - cos[r2]),
        "n_conditions": int(len(conds)),
    }
    for g in ("TTK", "CNOT1"):
        hit = [i for i, c in enumerate(conds) if c.replace("+ctrl", "") == g]
        if hit:
            i = hit[0]
            rank = int(np.where(order == i)[0][0]) + 1
            row[f"{g.lower()}_rank"] = rank
            row[f"{g.lower()}_cosine"] = float(cos[i])
        else:
            row[f"{g.lower()}_rank"] = None
            row[f"{g.lower()}_cosine"] = None
    return row


# ---------------------------------------------------------------- 主流程
def main():
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass
    t0 = time.time()
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    run_dir = RUNS / f"s32_ttk_sensitivity_{stamp}"
    n = 2
    while run_dir.exists():
        run_dir = RUNS / f"s32_ttk_sensitivity_{stamp}-{n}"
        n += 1
    run_dir.mkdir(parents=True)

    def log(msg):
        line = f"[{datetime.now().isoformat(timespec='seconds')}] {msg}"
        print(line, flush=True)
        with (run_dir / "log.txt").open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    log(f"s32_ttk_sensitivity.py 启动；GRID={GRID}，SEEDS={SEEDS}，BRIEF_PANELS={PANEL_BRIEF}，"
        f"EXTRA_PANELS={PANEL_EXTRA}，tol={TOL:g}")
    log("复用：run_t4_cki.cpm_log1p 直接 import；k562_deltas() 逐行参数化副本（CAP/N_CTRL 变为参数），"
        "原脚本未修改。")

    log("读取 GSE124715（Entrez→Symbol，CPM+log1p）...")
    mats = load_124715(log)
    log("读取 GSE125933（符号直读，CPM+log1p）...")
    df1975 = load_125933(log)

    import anndata as ad
    a = ad.read_h5ad(H5AD, backed="r")
    cond = a.obs["condition"].astype(str).to_numpy()
    gpos = {g: i for i, g in enumerate(a.var["gene_name"].astype(str))}
    log(f"atlas：{a.n_vars} 基因 × {a.n_obs} 细胞，条件 {len(set(cond))}（含 ctrl）")

    space_genes = {
        "A": sorted(set(mats["HEPG2"].index) | set(mats["MDA"].index)),
        "B": sorted(set(df1975.index)),
    }
    keep_space = {k: [g for g in v if g in gpos] for k, v in space_genes.items()}
    for k in keep_space:
        log(f"基因空间 {k}：{len(space_genes[k])} 符号 → 与 atlas 交集 {len(keep_space[k])}")
    keep_union = [g for g in sorted(set(space_genes["A"]) | set(space_genes["B"])) if g in gpos]
    pos_union = {g: i for i, g in enumerate(keep_union)}
    sp_idx = {k: np.array([pos_union[g] for g in keep_space[k]], dtype=int) for k in keep_space}

    panels, var_A, _ = variance_panels(a, cond, keep_space["A"], log)
    panels_B, _, _ = variance_panels(a, cond, keep_space["B"], log)
    if len(panels["top5000_var"]) == len(panels[PANEL_FULL]):
        log("注：atlas 仅 5,000 基因，top-5000 方差面板等于全交集（预期内）——因此额外跑 "
            "top-4000 / top-2000 两档作为真实的基因面板缩减，见 brief 标记。")

    # query 侧：每个数据集按自己的交集列切片（与 run_t4_cki 的 common = [g for g in keep if g in df.index] 一致）
    qvec, qgenes = {}, {}
    for tag in ("HEPG2", "MDA"):
        df = mats[tag]
        pos = {g: i for i, g in enumerate(df.index)}
        common = [g for g in keep_space["A"] if g in pos]
        cols = np.array([pos[g] for g in common], dtype=int)
        X = df.to_numpy()[cols].T
        samples = list(df.columns)

        def mean_of(pat, X=X, samples=samples):
            cs = [i for i, s in enumerate(samples) if s.startswith(pat)]
            return X[cs].mean(axis=0), len(cs)

        for tp in ("24h", "48h"):
            ctrl, n_c = mean_of(f"{tp}-VC")
            true, n_t = mean_of(f"{tp}-CKI")
            qvec[f"{tag}|CKI@{tp}"] = (true - ctrl, n_t, n_c)
            qgenes[f"{tag}|CKI@{tp}"] = ("A", common)

    pos75 = {g: i for i, g in enumerate(df1975.index)}
    common75 = [g for g in keep_space["B"] if g in pos75]
    cols75 = np.array([pos75[g] for g in common75], dtype=int)
    X75 = df1975.to_numpy()[cols75].T
    s75 = list(df1975.columns)

    def mean75(pat):
        cs = [i for i, s in enumerate(s75) if s.startswith(pat + "_") or s == pat]
        return X75[cs].mean(axis=0), len(cs)

    ctrl75, n_c75 = mean75("UT24")
    for label, pat in [("CKI_1mg", "C1"), ("CKI_2mg", "C2")]:
        true, n_t = mean75(pat)
        qvec[f"H1975|{label}"] = (true - ctrl75, n_t, n_c75)
        qgenes[f"H1975|{label}"] = ("B", common75)
    log("query delta 就绪：" + "，".join(f"{k}(n_t={v[1]},n_c={v[2]},n_genes={len(qgenes[k][1])})"
                                    for k, v in qvec.items()))

    # ---------------- 基线复现闸门：参数化副本 vs 原 k562_deltas()
    log("[闸门] 基线 (2000,200)+seed149：参数化副本 vs 原 run_t4_cki.k562_deltas()")
    T4.SEED = 149
    m_base, conds, ctrl_base = build_atlas_means(a, cond, keep_union, BASE_N_CTRL, BASE_CAP, 149, log)
    gate = {"tolerance": TOL, "items": {}, "passed": True}
    for k in ("A", "B"):
        D_orig, conds_o, ctrl_o, keep_o = T4.k562_deltas(space_genes[k])
        assert conds_o == conds, "条件顺序与副本不一致"
        D_mine = m_base[:, sp_idx[k]]
        d_max = float(np.max(np.abs(D_mine - D_orig)))
        c_max = float(np.max(np.abs(ctrl_base[sp_idx[k]] - ctrl_o)))
        ok = d_max <= TOL and c_max <= TOL and keep_o == keep_space[k]
        gate["items"][k] = {"n_conditions": len(conds_o), "n_genes": len(keep_o),
                            "max_abs_delta_diff": d_max, "max_abs_ctrl_diff": c_max,
                            "gene_order_identical": bool(keep_o == keep_space[k]), "ok": bool(ok)}
        gate["passed"] = gate["passed"] and ok
        log(f"  空间 {k}：{len(conds_o)}×{len(keep_o)}；max|ΔD|={d_max:.3e}，"
            f"max|Δctrl|={c_max:.3e}，基因顺序一致={keep_o == keep_space[k]} -> {'OK' if ok else '失败'}")
    if not gate["passed"]:
        (run_dir / "s32_summary.json").write_text(json.dumps(
            {"status": "ABORTED_BASELINE_GATE_FAILED", "gate": gate,
             "generated_at": datetime.now().isoformat(timespec="seconds")},
            ensure_ascii=False, indent=2), encoding="utf-8")
        log("!!! 基线闸门失败：参数化副本与原实现不等价，已中止（未写 sensitivity.csv）!!!")
        print("S32_ABORT_GATE", flush=True)
        sys.exit(1)
    log("  闸门通过：副本与原实现逐值一致（≤1e-12）。")

    # ---------------- 配置清单
    configs = []
    for (n_ctrl, cap) in GRID:
        for p in PANEL_BRIEF:
            configs.append({"id": f"a{n_ctrl}_c{cap}_{p}_s149", "n_ctrl": n_ctrl, "cap": cap,
                            "panel": p, "seed": 149, "brief": True, "axis": "a×b"})
    for s in SEEDS:
        if s == 149:
            continue          # 与网格基线 (2000,200)+full+s149 完全同一配置，复用同一次库构建
        configs.append({"id": f"a2000_c200_{PANEL_FULL}_s{s}", "n_ctrl": 2000, "cap": 200,
                        "panel": PANEL_FULL, "seed": s, "brief": True, "axis": "c"})
    for p in PANEL_EXTRA:
        configs.append({"id": f"a2000_c200_{p}_s149", "n_ctrl": 2000, "cap": 200,
                        "panel": p, "seed": 149, "brief": False, "axis": "b-extra"})
    log(f"配置 {len(configs)} 个（brief {sum(c['brief'] for c in configs)} 个）："
        + "，".join(c["id"] for c in configs))

    # ---------------- 逐构建求值（同一 (N_CTRL,CAP,seed) 只建一次库，面板为列子集）
    rows = []
    cache = {(BASE_N_CTRL, BASE_CAP, 149): (m_base, conds, ctrl_base)}
    for cfg in configs:
        key = (cfg["n_ctrl"], cfg["cap"], cfg["seed"])
        if key not in cache:
            log(f"构建库 {key} ...")
            t_b = time.time()
            cache[key] = build_atlas_means(a, cond, keep_union, *key, log=log)
            log(f"  用时 {time.time() - t_b:.1f} s")
        means, conds_c, ctrl_c = cache[key]
        dbase = {}
        for gse, line, query, space in QUERIES:
            key_q = f"{line}|{query}" if line != "H1975" else f"H1975|{query}"
            space_q, common = qgenes[key_q]
            if space_q not in dbase:
                dbase[space_q] = means[:, sp_idx[space_q]]
            kp = {g: i for i, g in enumerate(keep_space[space_q])}
            idx_keep = np.array([kp[g] for g in common], dtype=int)
            pset = set((panels if space_q == "A" else panels_B)[cfg["panel"]])
            mask = np.array([g in pset for g in common], dtype=bool)
            D = dbase[space_q][:, idx_keep[mask]]
            d, n_t, n_c = qvec[key_q]
            cos = cos_rank(D, d[mask])
            row = eval_query(cos, conds_c, line, query)
            row.update({"config_id": cfg["id"], "n_ctrl": cfg["n_ctrl"], "cap": cfg["cap"],
                        "panel": cfg["panel"], "seed": cfg["seed"], "brief": cfg["brief"],
                        "axis": cfg["axis"], "gse": gse, "space": space_q,
                        "n_genes": int(mask.sum()), "n_treat_cells": int(n_t), "n_ctrl_cells": int(n_c)}
                       )
            rows.append(row)

    df = pd.DataFrame(rows)
    cols_order = ["config_id", "brief", "axis", "n_ctrl", "cap", "panel", "seed", "gse", "space",
                  "line", "query", "n_genes", "n_conditions", "rank1_condition", "rank1_gene",
                  "rank1_cosine", "rank2_gene", "rank2_cosine", "margin_r1_minus_r2",
                  "rank3_gene", "rank3_cosine", "ttk_rank", "ttk_cosine",
                  "cnot1_rank", "cnot1_cosine", "n_treat_cells", "n_ctrl_cells"]
    df = df[cols_order]
    df.to_csv(run_dir / "sensitivity.csv", index=False, float_format="%.12g")

    # ---------------- 汇总
    arms = [("HEPG2", "CKI@24h"), ("HEPG2", "CKI@48h"), ("MDA", "CKI@24h"), ("MDA", "CKI@48h")]
    brief = df[df["brief"]]
    brief_cfgs = [c["id"] for c in configs if c["brief"]]
    ttk_hits, fails = [], []
    per_cfg = []
    for cid in brief_cfgs:
        sub = brief[brief["config_id"] == cid]
        arms_ok = 0
        for line, q in arms:
            r = sub[(sub["line"] == line) & (sub["query"] == q)].iloc[0]
            ok = r["rank1_gene"] == "TTK"
            arms_ok += int(ok)
            ttk_hits.append({"config_id": cid, "line": line, "query": q, "is_TTK": bool(ok),
                             "rank1_gene": r["rank1_gene"], "rank1_cosine": float(r["rank1_cosine"]),
                             "margin": float(r["margin_r1_minus_r2"])})
            if not ok:
                fails.append({"config_id": cid, "line": line, "query": q,
                              "rank1_gene": r["rank1_gene"],
                              "rank1_cosine": float(r["rank1_cosine"]),
                              "rank2_gene": r["rank2_gene"],
                              "margin_r1_minus_r2": float(r["margin_r1_minus_r2"]),
                              "ttk_rank": None if pd.isna(r["ttk_rank"]) else int(r["ttk_rank"])})
        per_cfg.append({"config_id": cid, "gse124715_arms_TTK_rank1": f"{arms_ok}/4",
                        "margins": [float(sub[(sub['line'] == l) & (sub['query'] == q)]
                                          ['margin_r1_minus_r2'].iloc[0]) for l, q in arms]})
    n_arm_total = 4 * len(brief_cfgs)
    n_arm_ttk = sum(1 for h in ttk_hits if h["is_TTK"])

    h1975_ok = {}
    for q in ("CKI_1mg", "CKI_2mg"):
        sub = brief[(brief["line"] == "H1975") & (brief["query"] == q)]
        genes = list(sub.sort_values("config_id")["rank1_gene"])
        h1975_ok[q] = {"rank1_genes_by_config": genes,
                       "unique": sorted(set(genes)),
                       "stable_across_configs": len(set(genes)) == 1}

    extra = df[~df["brief"]]
    extra_summary = []
    for cid in extra["config_id"].unique():
        sub = extra[extra["config_id"] == cid]
        extra_summary.append({"config_id": cid,
                              "gse124715_arms_TTK_rank1": f"{int((sub[sub['line'] != 'H1975']['rank1_gene'] == 'TTK').sum())}/4",
                              "arm_details": [{"line": r["line"], "query": r["query"],
                                               "rank1_gene": r["rank1_gene"],
                                               "margin": float(r["margin_r1_minus_r2"]),
                                               "ttk_rank": None if pd.isna(r["ttk_rank"]) else int(r["ttk_rank"])}
                                              for _, r in sub.iterrows()]})

    margins_brief = brief[(brief["line"] != "H1975") & (brief["rank1_gene"] == "TTK")]["margin_r1_minus_r2"]

    wk = min(ttk_hits, key=lambda h: h["margin"])
    margin_stats = {
        "brief_TTK_arms": {"n": int(len(margins_brief)),
                           "min": float(margins_brief.min()), "max": float(margins_brief.max()),
                           "median": float(margins_brief.median())},
        "brief_worst_case": {"config_id": wk["config_id"], "line": wk["line"], "query": wk["query"],
                             "margin": wk["margin"]},
    }
    extra_arms = extra[extra["line"] != "H1975"]
    extras_ttk = {
        "arm_level": f"{int((extra_arms['rank1_gene'] == 'TTK').sum())}/{len(extra_arms)}",
        "ttk_rank_values": sorted(int(v) for v in extra_arms["ttk_rank"]),
        "rank1_genes_by_arm": [{"line": r["line"], "query": r["query"],
                                "rank1_gene": r["rank1_gene"], "ttk_rank": int(r["ttk_rank"])}
                               for _, r in extra_arms.iterrows()],
    }

    n_cfg_ttk_all = sum(1 for c in per_cfg if c["gse124715_arms_TTK_rank1"] == "4/4")
    verdict = ("TTK 的 rank-1 在 (a)(b)(c) 全部 " + f"{n_cfg_ttk_all}/{len(per_cfg)}" +
               " 个 brief 配置的 GSE124715 四臂上保持" if n_arm_ttk == n_arm_total else
               f"TTK 的 rank-1 在 {n_cfg_ttk_all}/{len(per_cfg)} 个 brief 配置的四臂全部保持；"
               f"另有 {n_arm_total - n_arm_ttk} 个 arm-配置格失败（见 failures）")

    summary = {
        "status": "OK",
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "script": "code/scripts/s32_ttk_sensitivity.py",
        "question": "§3.7 TTK 有符号余弦 rank-1（领先 CNOT1 仅 0.002–0.004）对 (a) 细胞抽样规模 "
                    "(b) 基因面板 (c) 种子 是否稳健",
        "design": {
            "grid_a_times_b": [f"N_CTRL={n},CAP={c}" for n, c in GRID],
            "panels_brief": PANEL_BRIEF,
            "panels_extra": PANEL_EXTRA,
            "seeds_c": list(SEEDS),
            "seed_for_grid": 149,
            "n_configs_brief": len(brief_cfgs),
            "note_baseline_overlap": "简报的 (2000,200)+全交集+seed149 同时属于 (a)×(b) 与 (c)，只建一次库，"
                                     "故去重后是 8 个配置（6+3-1），不是 9 个",
            "n_atlas_builds": len(cache) + 2,
            "atlas_builds_detail": "库构建：网格 3 次 + seed150/151 各 1 次 = 5 次；基线闸门另调原 "
                                   "k562_deltas() 2 次（两个基因空间）——合计 7 次 ≤ 9 次预算",
        },
        "panel_definition": f"log1p-CPM 方差（参照：文件顺序前 {VAR_REF_CELLS} 个 ctrl 细胞，"
                            "不随 N_CTRL/CAP/seed 变化）；top-k 在各自基因空间内取，保持 sorted 顺序",
        "atlas": {"n_genes": int(a.n_vars), "n_cells": int(a.n_obs),
                  "n_conditions": len(conds)},
        "gene_spaces": {k: {"symbols": len(space_genes[k]), "intersect_atlas": len(keep_space[k])}
                        for k in keep_space},
        "baseline_gate": gate,
        "ttk_rank1_brief": {
            "arm_level": f"{n_arm_ttk}/{n_arm_total}",
            "config_level_all_four_arms": f"{n_cfg_ttk_all}/{len(per_cfg)}",
            "per_config": per_cfg,
            "failures": fails,
        },
        "margin_r1_minus_r2": margin_stats,
        "panel_extras_ttk": extras_ttk,
        "h1975_single_agent": h1975_ok,
        "panel_extras": extra_summary,
        "all_configs": [c for c in configs],
        "conclusion": verdict,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (run_dir / "s32_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                               encoding="utf-8")
    a.file.close()

    log(f"brief 配置 {len(brief_cfgs)} 个；GSE124715 四臂 TTK rank-1 = {n_arm_ttk}/{n_arm_total}")
    for c in per_cfg:
        log(f"  {c['config_id']:34s} TTK rank1 {c['gse124715_arms_TTK_rank1']}  "
            f"margins={['%.4f' % m for m in c['margins']]}")
    if fails:
        for f in fails:
            log(f"  失败 {f['config_id']} {f['line']} {f['query']}: rank1={f['rank1_gene']} "
                f"cos={f['rank1_cosine']:.4f}（#2 {f['rank2_gene']}，差 {f['margin_r1_minus_r2']:+.4f}），"
                f"TTK 名次 {f['ttk_rank']}")
    else:
        log("  失败配置：无")
    for q, v in h1975_ok.items():
        log(f"  H1975 {q}: rank1 基因集合 {v['unique']}，跨配置稳定={v['stable_across_configs']}")
    log(f"margin(TTK 的 r1-r2)：brief {margin_stats['brief_TTK_arms']}；最差格 {margin_stats['brief_worst_case']}")
    log(f"面板额外档 top4000/top2000：TTK rank1 {extras_ttk['arm_level']}，TTK 名次 {extras_ttk['ttk_rank_values']}")
    log(f"运行时间：{time.time() - t0:.1f} s；输出目录：{run_dir}")
    print("S32_DONE", flush=True)


if __name__ == "__main__":
    main()
