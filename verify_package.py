#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_package.py：论文②投稿包三段校验。
A 结构：关键目录与文件在位；B 数字断言：正典 run 指标与 14 项冻结值一致；C 指纹：MANIFEST 全量 SHA256 复核。
exit 0=全通过。
"""
import hashlib
import json
import re
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parent
results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok), detail))


def canon_summary(prefix, level=None, seed=None, src=None, tgt=None, gse=None, method_model=None):
    """正典 run：同键取 metrics 最新。src 匹配 meta.source 或 meta.dataset（T3 用 dataset 键）；
    T4 用 meta.gse；T1 的基线在 scgen run 的 summary 方法键内（method_model 指定）。"""
    best = None
    for d in (PKG / "06_复现数据" / "results_runs").iterdir():
        mj = d / "metrics.json"
        if not (d.is_dir() and mj.exists() and d.name.startswith(prefix)):
            continue
        try:
            j = json.loads(mj.read_text(encoding="utf-8"))
        except Exception:
            continue
        meta = j.get("meta", {})
        lv = meta.get("level")
        if level is not None:
            if lv != level:
                continue
        elif lv in ("T1", "T2", "T4"):
            continue
        if src is not None and str(meta.get("source", meta.get("dataset", ""))) != src:
            continue
        if tgt is not None and str(meta.get("target", "")) != tgt:
            continue
        if gse is not None and str(meta.get("gse", "")).lower() != gse.lower():
            continue
        if seed is not None:
            m = re.search(r"_s(\d+)_", d.name)
            if not m or int(m.group(1)) != seed:
                continue
        if best is None or mj.stat().st_mtime > best[0]:
            best = (mj.stat().st_mtime, j["summary"])
    return best[1] if best else None


def get(summary, metric):
    v = summary.get(metric)
    return v.get("mean") if isinstance(v, dict) else None


def mean_metric(model, level, seeds, src=None, tgt=None, metric="r2_deg", method=None):
    vals = []
    for s in seeds:
        summ = canon_summary(model, level, s, src, tgt)
        if summ is None:
            continue
        if method is None:
            v = get(summ, metric)
        else:
            node = summ.get(method, {})
            v = node.get(metric, {}).get("mean") if isinstance(node, dict) else None
        if v is not None:
            vals.append(float(v))
    return float(sum(vals) / len(vals)) if vals else None


def sha256(path, buf=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    ok_all = True

    # ---- A 结构 ----
    ms = PKG / "00_投稿包" / "正本" / "02_正文"
    cl = PKG / "00_投稿包" / "正本" / "05_封面信"
    figs = PKG / "00_投稿包" / "正本" / "03_图"
    supp = PKG / "00_投稿包" / "正本" / "04_补充材料"
    SDATA = supp / "数据与结果"
    dc = PKG / "06_复现数据" / "data_contracts"
    drafts = PKG / "05_记录与存档" / "历史草稿" / "初稿_v0.3"
    check("A1 手稿（EN v1.1 md+docx；中文初稿已归档 04_记录与存档）",
          all((ms / f).exists() for f in ["论文②_EN_v1.1.md", "论文②_EN_v1.1.docx"])
          and (drafts / "论文②初稿_v0.3.md").exists())
    check("A2 封面信（md+docx，位于 00_投稿包/正本/05_封面信）", all((cl / f).exists() for f in ["cover_letter_Bioinformatics.md", "cover_letter_Bioinformatics.docx"]))
    png = len(list(figs.glob("P*.png"))); pdf = len(list(figs.glob("P*.pdf")))
    check("A3 图件 P1-P7（7 PNG + 7 PDF）", png == 7 and pdf == 7, f"png={png} pdf={pdf}")
    check("A4 补充表 ≥7", len(list(supp.glob("*.md"))) >= 7)
    h5 = list(dc.glob("*.h5ad"))
    js = list((dc / "splits").rglob("*.json"))
    check("A5 契约 5 h5ad + split JSON ≥12（按数据集子目录）", len(h5) == 5 and len(js) >= 12, f"h5ad={len(h5)} json={len(js)}")
    zips = list((PKG / "06_复现数据" / "data_raw" / "gears_pertdata").glob("*.zip"))
    check("A6 GEARS PertData zip ×4", len(zips) == 4, f"zips={len(zips)}")

    # ---- B 数字断言 ----
    t3 = {"norman": (0.60, 0.73, 0.667), "adamson": (0.66, 0.78, 0.718),
          "replogle_k562_essential": (0.62, 0.74, 0.683), "replogle_rpe1_essential": (0.47, 0.59, 0.53)}
    for ds, (lo, hi, ref) in t3.items():
        v = mean_metric("gears", None, [149, 150, 151], src=ds)
        check(f"B1 T3 GEARS {ds} ≈{ref}", v is not None and lo <= v <= hi, f"实际 {v}")

    r1 = mean_metric("scgen", "T1", [149, 150, 151], src="replogle_k562_essential", tgt="replogle_rpe1_essential", method="random", metric="r2_deg")
    r2v = mean_metric("scgen", "T1", [149, 150, 151], src="replogle_rpe1_essential", tgt="replogle_k562_essential", method="random", metric="r2_deg")
    check("B2 T1 random 0.481/0.637", r1 is not None and 0.45 <= r1 <= 0.51 and r2v is not None and 0.60 <= r2v <= 0.67, f"实际 {r1}/{r2v}")

    c1 = mean_metric("cpa", "T1", [149, 150, 151], src="replogle_rpe1_essential", tgt="replogle_k562_essential", metric="r2_deg")
    c2 = mean_metric("cpa", "T1", [149, 150, 151], src="replogle_k562_essential", tgt="replogle_rpe1_essential", metric="r2_deg")
    check("B3 T1 CPA 反向≈0.226 / 前向≈0.033", c1 is not None and 0.17 <= c1 <= 0.28 and c2 is not None and -0.10 <= c2 <= 0.17, f"实际 {c1}/{c2}")

    g1 = mean_metric("gears", "T2", [149, 150, 151], src="norman", tgt="adamson", metric="r2_deg")
    g2 = mean_metric("gears", "T2", [149, 150, 151], src="adamson", tgt="norman", metric="r2_deg")
    check("B4 T2 GEARS 前向∈[-1.20,-0.35] / 反向∈[-0.40,-0.10]",
          g1 is not None and -1.20 <= g1 <= -0.35 and g2 is not None and -0.40 <= g2 <= -0.10, f"实际 {g1}/{g2}")

    l1 = mean_metric("baselines", "T2", [149, 150, 151], src="norman", tgt="adamson", method="linear_transfer", metric="r2_deg")
    l2 = mean_metric("baselines", "T2", [149, 150, 151], src="adamson", tgt="norman", method="linear_transfer", metric="r2_deg")
    check("B5 T2 linear 0.399/0.404", l1 is not None and 0.37 <= l1 <= 0.43 and l2 is not None and 0.37 <= l2 <= 0.43, f"实际 {l1}/{l2}")

    csv = SDATA / "S3b_delta_appendix_full.csv"
    csv = SDATA / "S3b_delta_appendix_full.csv"
    import pandas as pd
    adf = pd.read_csv(csv)
    kk = adf[(adf.level == "T1") & (adf.direction.str.contains("k562→rpe1"))]["delta_pearson_random_split"].dropna()
    gg = adf[(adf.level == "T3") & (adf.dataset == "replogle_k562_essential")]["delta_pearson_GEARS_split"].dropna()
    check("B6 delta 拆分 random K→R≈0.660 / GEARS T3 K562≈0.591",
          len(kk) and 0.64 <= kk.mean() <= 0.68 and len(gg) and 0.56 <= gg.mean() <= 0.62,
          f"实际 {kk.mean() if len(kk) else None:.4f}/{gg.mean() if len(gg) else None:.4f}")

    t4a = canon_summary("baselines_t4_", "T4", 149, gse="gse124715") or {}
    t4b = canon_summary("baselines_t4_", "T4", 149, gse="gse125933") or {}
    la = t4a.get("linear_transfer", {}).get("r2_deg", {}).get("mean")
    lb = t4b.get("linear_transfer", {}).get("r2_deg", {}).get("mean")
    check("B7 T4 linear -0.323/-0.200", la is not None and -0.37 <= la <= -0.28 and lb is not None and -0.25 <= lb <= -0.15, f"实际 {la}/{lb}")

    frames = []
    for d in (PKG / "06_复现数据" / "results_runs").iterdir():
        mj = d / "t4_retrieval_null.csv"
        if d.is_dir() and mj.exists():
            try:
                frames.append(pd.read_csv(mj))
            except Exception:
                pass
    # 兜底：部分历史 T4 run 的 null 仅落 metrics.meta.retrieval_null_CKI（未落 CSV），一并并入
    meta_rows = []
    for d in (PKG / "06_复现数据" / "results_runs").iterdir():
        mj = d / "metrics.json"
        if not (d.is_dir() and mj.exists()):
            continue
        try:
            j = json.loads(mj.read_text(encoding="utf-8"))
        except Exception:
            continue
        meta = j.get("meta", {})
        if meta.get("level") == "T4" and meta.get("gse"):
            for r in meta.get("retrieval_null_CKI", []):
                meta_rows.append(r)
    if meta_rows:
        frames.append(pd.DataFrame(meta_rows))
    if frames:
        ndf = pd.concat(frames, ignore_index=True)
        cols = [c for c in ("line", "query") if c in ndf.columns]
        if cols:
            ndf = ndf.drop_duplicates(subset=cols, keep="last")
        n_ok = int((ndf["p_emp"] <= 0.001).sum())
        check("B8 T4 置换零假设 ≥10 查询 P≤0.001", n_ok >= 10, f"p≤0.001 查询 {n_ok}/{len(ndf)}（CSV+meta 合并去重）")
    else:
        check("B8 T4 置换零假设文件缺失", False)

    grid = PKG / "00_投稿包" / "正本" / "04_补充材料" / "S2_BH_significance_grid.md"
    gtxt = grid.read_text(encoding="utf-8") if grid.exists() else ""
    sig12 = len(re.findall(r"\| yes\s+\|", gtxt))
    check("B9 BH 校正 norman+K562 显著 12/18", sig12 == 12, f"sig_BH=yes 行 {sig12}")

    # ---- B10-B12 四系扩展（Section 3.8 / Tables S6-S8） ----
    fl = supp / "four_line"
    gate = json.loads((fl / "gate_report.json").read_text(encoding="utf-8")) if (fl / "gate_report.json").exists() else {}
    check("B10 四系缓存闸门 60/60 PASS",
          gate.get("status") == "PASS" and gate.get("n_checks") == 60 and gate.get("n_fail") == 0,
          f'status={gate.get("status")} checks={gate.get("n_checks")}')
    s7t = (supp / "S7_four_line_results.md").read_text(encoding="utf-8") if (supp / "S7_four_line_results.md").exists() else ""
    check("B11 Table S7 四系主表 0.820/0.858/0.900/0.577", "0.820 | 0.858 | 0.900 | 0.577" in s7t)
    s8t = (supp / "S8_state_cross_reference.md").read_text(encoding="utf-8") if (supp / "S8_state_cross_reference.md").exists() else ""
    check("B12 Table S8 State 交叉参考（0.394/0.489 与表征说明）",
          "0.394" in s8t and "0.489" in s8t and "X_hvg" in s8t)

    # ---- A7-A8 上传件与合并补充材料 ----
    need = [ms / "论文②_EN_v1.1.docx", ms / "论文②_EN_v1.1.pdf", cl / "cover_letter_Bioinformatics.docx",
            supp / "Supplementary_Tables_S1-S14_v1.1.docx", SDATA / "S3b_delta_appendix_full.csv"]
    figp = sorted((figs).glob("P*.png")) if (figs).exists() else []
    figpdf = sorted((figs).glob("P*.pdf")) if (figs).exists() else []
    check("A7 投稿件齐备（正文 docx+pdf、封面信、7 图 png+pdf、S1-S14 合并本、S3b）",
          all(p.exists() for p in need) and len(figp) == 7 and len(figpdf) == 7,
          f"png={len(figp)} pdf={len(figpdf)}")
    comp = supp / "Supplementary_Tables_S1-S14_v1.1.docx"
    ct = ""
    if comp.exists():
        import zipfile as _zf
        with _zf.ZipFile(comp) as z:
            ct = z.read("word/document.xml").decode("utf-8")
    check("A8 合并补充材料 docx（S1-S14 齐全）", comp.exists() and "S14" in ct and "S9" in ct and "Table S10" in ct)

    # ---- D 2026-11-30 审查修正项锁死 ----
    ms_txt = (PKG / "00_投稿包" / "正本" / "02_正文" / "论文②_EN_v1.1.md").read_text(encoding="utf-8")
    cl_txt = (cl / "cover_letter_Bioinformatics.md").read_text(encoding="utf-8")
    body_txt, _tail = ms_txt.split("## References", 1)
    refs_txt = _tail.split("\n## ")[0]

    s28 = sorted((PKG / "06_复现数据" / "results_runs").glob("s28_t4_signed_*"))
    check("D1 T4 有符号重算产物存在", len(s28) == 1 and (s28[0] / "t4_signed_retrieval.csv").exists(),
          f"目录={[x.name for x in s28]}")
    check("D2 3.7 不再把 CHEK1 作为检索命中", "CHEK1" not in body_txt)
    check("D3 3.7 显式报告 5FU 负对照同等显著", "5FU" in body_txt and "equally significant" in body_txt)
    check("D4 3.7 P 值按零假设分辨率报告", "1/1001" in body_txt)
    check("D5 交集口径修正 105 vs 86", "105 vs 86" in body_txt and "106∩87" not in ms_txt)
    check("D6 封面信 run 数一致", "130 runs" not in cl_txt and "98 complete run records" in cl_txt)
    front = body_txt.split("## Figure legends")[0]
    check("D7 正文无 Figure N 写法（图题除外）且 Figure legends 在 References 之后",
          "Figure 1" not in front and "Figure 2" not in front
          and 0 < ms_txt.find("## References") < ms_txt.find("## Figure legends"))
    n_ref = len([l for l in refs_txt.strip().splitlines() if l.strip()])
    check("D8 参考文献 38 条且字母序首末正确",
          n_ref == 38 and refs_txt.strip().startswith("Adamson B") and refs_txt.strip().endswith("."),
          f"条数={n_ref}")
    check("D9 文献作者字段已修正",
          "Li L, You Y" in refs_txt and "Verma R" in refs_txt
          and "Cui J, Qu Z" in refs_txt and "Zhang J, Ubas AA" in refs_txt)
    state_files = ["context_metrics.csv", "dataset_metrics.csv", "matched_context_metrics.csv", "model_index.json"]
    check("D10 State 评估四文件确在包内", all((supp / "four_line" / f).exists() for f in state_files))
    import re as _re2
    hard, outside = [], []
    pkg_fwd = str(PKG).replace("\\", "/")
    # 豁免：环境/下载/排版类工具脚本，不参与结果复现；其外部引用已记入 RUNBOOK 已知项
    EXEMPT = {"prefetch_wheels.py", "chunked_pip_fetch.py", "chunked_dl.py", "gpu_guard.py",
              "md2docx.py", "_dl10_模板_curl.py"}
    for sp in (PKG / "04_代码与复现" / "scripts").glob("*.py"):
        if sp.name in EXEMPT or sp.name.startswith("_probe") or sp.name.startswith("_tahoe"):
            continue
        txt = sp.read_text(encoding="utf-8", errors="ignore")
        if "资料/课题/虚拟细胞/论文②" in txt:
            hard.append(sp.name + "(旧项目根)")
        for ln in txt.splitlines():
            if "os.environ" in ln:
                continue
            probe = _re2.sub(r"https?://\S+", " ", ln)
            for m in _re2.findall(r"(?<![A-Za-z0-9])[A-Za-z]:[/\\][^\s\"']+", probe):
                if not m.replace("\\", "/").startswith(pkg_fwd):
                    outside.append(f"{sp.name}: {m[:60]}")
    check("D11 脚本无失效硬编码 ROOT（旧项目根）", len(hard) == 0, f"残留={hard}")
    check("D11b 分析管线脚本无包外硬编码路径", len(outside) == 0, f"残留={outside[:5]}")
    need_json = ["multiline_models.json", "srcweight_results.json", "loo4_results.json", "scgen_multiline.json"]
    miss_json = [j for j in need_json if not (supp / "four_line" / j).exists()]
    check("D16 四系闸门所需 JSON 均在包内（s25 可离线运行）", not miss_json, f"缺={miss_json}")
    s7t = (supp / "S7_four_line_results.md").read_text(encoding="utf-8")
    check("D17 S7C 含 srcw_K10 分解（0.610 包内可复现）",
          "srcw_K10" in s7t and "0.610" in s7t and "0.638" in s7t)
    check("D18 3.2 基线数值与 S2 一致（0.718±0.037 / 0.493）",
          "0.718±0.037" in ms_txt and "0.257/0.319/0.493" in ms_txt)
    check("D19 3.6 用 split 口径 0.289（非 0.291）",
          "0.289 R→K" in ms_txt and "0.291 R→K" not in ms_txt)
    check("D20 2.5 地板偏差方向为 upward-biased",
          "biased upward" in ms_txt and "negatively biased" not in ms_txt)

    pf = PKG / "04_代码与复现" / "pfloors"
    pf_files = ["__init__.py", "core.py", "cli.py", "smoke.py", "README.md", "tests/test_pfloors.py"]
    check("D21 pfloors 独立模块齐备（含 README 与测试）",
          all((pf / f).exists() for f in pf_files),
          f"缺={[f for f in pf_files if not (pf / f).exists()]}")
    pf_readme = (pf / "README.md").read_text(encoding="utf-8")
    check("D22 README 给出 space=absolute 的复现配方",
          "space=\"absolute\"" in pf_readme and "0.440" in pf_readme)
    _pp = (PKG / "04_代码与复现" / "pyproject.toml")
    _ppt = _pp.read_text(encoding="utf-8") if _pp.exists() else ""
    check("D44 pfloors 可安装包（pyproject + console script + 版本一致）",
          _pp.exists() and "pfloors.cli:main" in _ppt and 'version = "1.0.0"' in _ppt
          and '__version__ = "1.0.0"' in (pf / "__init__.py").read_text(encoding="utf-8"))
    check("D23 T4 三种子与 TTK 12/12 已写入正文",
          "12/12" in ms_txt and "seeds 149/150/151" in ms_txt and "−0.324±0.001" in ms_txt)
    check("D24 3.8 已改为 held-out 口径（不再称 upper bound）",
          "held-out estimate averaged over five draws" in ms_txt
          and "upper bound on target-informed calibration" not in ms_txt)
    check("D25 S9 真 held-out 复算件在包内",
          (supp / "four_line" / "S9_holdout.md").exists()
          and (supp / "four_line" / "holdout_results.json").exists())

    check("D26 TTK 敏感性口径已写入（32/32 + 面板依赖 + 余量区间）",
          "32 of 32" in ms_txt and "rank 2–9" in ms_txt and "0.0004–0.0107" in ms_txt)
    fc = supp / "four_line" / "fit_conditions.json"
    check("D27 拟合条件已具名可追溯（fit_conditions.json + S9.9）",
          fc.exists() and "S9.9" in (supp / "four_line" / "S9_holdout.md").read_text(encoding="utf-8")
          and "fit_conditions.json" in ms_txt,
          f"size={fc.stat().st_size if fc.exists() else 0}")
    check("D28 State 试点入包且口径写明（S10 + 预算 + GEARS 复现零差）",
          (supp / "S10_state_pilot.md").exists() and (SDATA / "state_pilot_results.json").exists()
          and "budget-limited pilot" in ms_txt and "Table S10" in ms_txt)
    check("D29 PIE 三种子入包且 delta 反转已写明",
          (supp / "S11_pie_pilot.md").exists() and (SDATA / "pie_pilot_results.json").exists()
          and "0.663±0.021" in ms_txt and "0.199±0.061" in ms_txt and "Table S11" in ms_txt)
    check("D30 3.9 反转小节与 Table 1 三 seed 表在位、旧表已改为 Table 2",
          "### 3.9 The metric decides the ranking" in ms_txt
          and "**Table 1. The same engine ranks differently" in ms_txt
          and "**Table 2. Relation to existing benchmark efforts.**" in ms_txt
          and "after our Table 2 snapshot" in ms_txt)
    check("D31 Figure 7 已接入（文件 + 正文引用 + 图注）",
          (figs / "P7_metric_reversal.png").exists()
          and (figs / "P7_metric_reversal.pdf").exists()
          and "Fig. 7 shows the same reversal" in ms_txt
          and "**Figure 7. The metric decides the ranking" in ms_txt)
    check("D32 PIE T2 锚点效应入包并写明",
          (supp / "S12_pie_T2_anchor.md").exists() and (SDATA / "pie_t2_results.json").exists()
          and "+0.375" in ms_txt and "−1.11" in ms_txt and "Table S12" in ms_txt)
    check("D33 PIE T2 反向入包且方向不对称已写明",
          (supp / "S13_pie_T2_reverse.md").exists() and (SDATA / "pie_t2_reverse_results.json").exists()
          and "+0.387" in ms_txt and "0.026 margin" in ms_txt and "Table S13" in ms_txt)
    check("D34 State 在 RPE1 跑满 2000 步并写明（0.425 vs GEARS 0.496）",
          (SDATA / "state_rpe1_results.json").exists()
          and "against GEARS' 0.496 on the identical split" in ms_txt and "1,400" in ms_txt
          and json.loads((SDATA / "state_rpe1_results.json").read_text(encoding="utf-8"))["headline"]["r2_deg"] == 0.4254
          and json.loads((SDATA / "state_rpe1_results.json").read_text(encoding="utf-8"))["checkpoint_step"] == 2000)
    check("D35 State 的 adamson 面板与三数据集梯度已写明",
          (SDATA / "state_adamson_results.json").exists()
          and "0.704±0.027" in ms_txt and "21 evaluable conditions" in ms_txt\
          and json.loads((SDATA / "state_adamson_three_seeds.json").read_text(encoding="utf-8"))["sd"] == 0.027)
    check("D36 PIE 在 T1 已测且判定为未打破地板",
          (SDATA / "pie_t1_results.json").exists()
          and "PIE therefore does not break the T1 floor" in ms_txt
          and "0.0e+00" in (supp / "S11_pie_pilot.md").read_text(encoding="utf-8"))
    check("D37 PIE 的 T1 反向已测且绝对/Delta 双空间并列",
          (SDATA / "pie_t1_reverse_results.json").exists()
          and "0.692 and 0.704 at the two training seeds" in ms_txt
          and "R² = −0.871" in ms_txt
          and json.loads((SDATA / "pie_t1_reverse_results.json").read_text(encoding="utf-8"))["delta_space"]["r2_deg"] < -0.5)
    check("D38 State 的 K562 面板已写入（0.584 vs GEARS 0.659）",
          (SDATA / "state_k562_results.json").exists()
          and "0.571±0.014 over three training seeds against GEARS' 0.659" in ms_txt
          and json.loads((SDATA / "state_k562_results.json").read_text(encoding="utf-8"))["actual_steps"] == 2000)
    check("D39 跨机 CPU 复现已写入且 S14 在包",
          (supp / "S14_cross_machine_CI.md").exists()
          and "GitHub-hosted Ubuntu runner" in ms_txt
          and json.loads((SDATA / "cross_machine_ci_results.json").read_text(encoding="utf-8"))["job_status"] == "success")
    check("D40 State 的 RPE1 三 seed 已写入（0.441±0.013）",
          (SDATA / "state_rpe1_three_seeds.json").exists()
          and "0.441±0.013" in ms_txt
          and json.loads((SDATA / "state_rpe1_three_seeds.json").read_text(encoding="utf-8"))["mean_r2_deg"] == 0.4406)
    check("D43 词表图谱在包（S1 子节 + 冻结 JSON）",
          (SDATA / "vocab_atlas.json").exists()
          and json.loads((SDATA / "vocab_atlas.json").read_text(encoding="utf-8"))["summary"]["disjoint"] == 1
          and "Cross-contract perturbation-vocabulary atlas" in (supp / "S1_transfer_details_T1T2T4.md").read_text(encoding="utf-8")
          and "Table S1" in ms_txt)
    check("D41 无出处的 3.3 B / 1,600x 已从正文移除",
          "3.3 B" not in ms_txt and "1,600×" not in ms_txt and "1,600x" not in ms_txt
          and "over 100 million chemically or genetically perturbed cells" in ms_txt
          and (SDATA / "state_recipe_audit.json").exists())
    check("D42 PIE 两个方向都已有第二个 seed",
          (SDATA / "pie_t1_two_seeds.json").exists()
          and "0.692 and 0.704 at the two training seeds" in ms_txt
          and json.loads((SDATA / "pie_t1_two_seeds.json").read_text(encoding="utf-8"))["reverse_R2K"]["both_above_permutation"] is True)
    check("D43 State 的 K562 三 seed 已写入（0.571±0.014）",
          (SDATA / "state_k562_three_seeds.json").exists()
          and "0.571±0.014 over three training seeds" in ms_txt
          and json.loads((SDATA / "state_k562_three_seeds.json").read_text(encoding="utf-8"))["mean_r2_deg"] == 0.5713)
    check("D44 预训练 ckpt 的否定结果已如实写入",
          (SDATA / "pretrained_ckpt_audit.json").exists()
          and "closed-vocabulary per-dataset fine-tunes with no norman representation" in ms_txt
          and json.loads((SDATA / "pretrained_ckpt_audit.json").read_text(encoding="utf-8"))["only_executable_subset"]["arc_pretrained_r2_deg"] < 0.5)
    check("D45 norman 预算曲线（2k→20k）已写且末点低于地板",
          (SDATA / "state_norman_budget_curve.json").exists()
          and "best of the 27 grid points is 0.322" in ms_txt and "0.082±0.014 over five independent inferences" in ms_txt
          and len(json.loads((SDATA / "state_norman_budget_curve.json").read_text(encoding="utf-8"))["points"]) >= 10
          and json.loads((SDATA / "state_norman_budget_curve_3seeds.json").read_text(encoding="utf-8"))["best_in_grid"] == 0.3219)
    import csv as _csv2
    cs_rows = list(_csv2.DictReader(open(PKG / "04_代码与复现" / "checksums.csv", encoding="utf-8")))
    bad_path = [r["path"] for r in cs_rows
                if r["path"].startswith("D:") or r["path"].startswith("/") or not (PKG / r["path"]).exists()]
    no_note = [r["path"] for r in cs_rows if not r["note"].strip()]
    check("D12 数据指纹清单为包内相对路径且每行有 provenance note",
          len(cs_rows) >= 55 and not bad_path and not no_note,
          f"行数={len(cs_rows)} 坏路径={len(bad_path)} 无note={len(no_note)}")

    import re as _re
    mf = (PKG / "04_代码与复现" / "scripts" / "make_figures.py").read_text(encoding="utf-8")
    script_figs = sorted(set(_re.findall(r"(P[1-7]_[a-z0-9_]+)\.\{ext\}", mf)))
    pkg_figs = sorted(x.stem for x in (PKG / "00_投稿包" / "正本" / "03_图").glob("P*.png"))
    check("D13 make_figures 产出名与 figures/ 一致", script_figs == pkg_figs,
          f"脚本={script_figs} 包内={pkg_figs}")

    check("D14 不再声称词表重叠从未被量化", "never been quantified" not in ms_txt)
    check("D15 已引 CASTER 并行工作并修正 Table 1 Mao 行",
          "Kawsar et al. 2026" in body_txt and "Kawsar M, Dip SA" in refs_txt
          and "Jaccard overlap of measured genes" in ms_txt
          and "| 3 seeds (mean ± s.d. reported) |" in ms_txt)
    # ---- C 指纹 ----
    man = PKG / "MANIFEST.csv"
    check("C1 MANIFEST 存在", man.exists())
    if man.exists():
        import csv as _csv
        bad = 0
        n = 0
        with open(man, encoding="utf-8") as f:
            for row in _csv.DictReader(f):
                fp = PKG / row["file"]
                n += 1
                if not fp.exists() or sha256(fp) != row["sha256"]:
                    bad += 1
        check("C2 MANIFEST 全量 SHA256 一致", bad == 0 and n > 700, f"复核 {n} 文件，不符 {bad}")
        ok_all = ok_all and bad == 0

    print("=" * 60)
    fails = 0
    for name, ok, detail in results:
        mark = "PASS" if ok else "FAIL"
        if not ok:
            fails += 1
            ok_all = False
        print(f"[{mark}] {name}" + (f"  ({detail})" if detail else ""))
    print("=" * 60)
    print(f"{len(results) - fails}/{len(results)} PASS" + ("" if fails == 0 else f"  FAIL={fails}"))
    sys.exit(0 if fails == 0 else 1)


if __name__ == "__main__":
    main()
