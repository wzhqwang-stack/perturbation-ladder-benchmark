#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_vocab_atlas.py — 跨契约扰动词表精确交集图谱（社区资源，S2 子节）。

对包内五个数据契约（norman / adamson / replogle-K562 / replogle-RPE1 / tahoe-CRC）
提取扰动词汇（遗传扰动 = condition 串中非 ctrl 的基因符号；化学扰动 = 药物名），
两两计算精确交集、Jaccard、并按良定义性分级：
  disjoint        交集为 0 —— 跨研究"共享条件"评测在词表上不适定，必须改零重叠协议
  partial         0 < 交集 < min(|A|,|B|) —— 共享条件评测限于交集条件
  same-family     同研究家族（Replogle 两系）—— 词汇高度重叠，属族内转移
  cross-class     遗传 × 化学 —— 扰动类不同，交集按定义不适用
确定性输出（排序集合，无 RNG）；仅读 obs 列，backed 模式，内存友好。
产物：results/vocab_atlas.json（仓库）与补充材料 数据与结果/vocab_atlas.json（冻结副本）。
"""
import json
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import anndata as ad

REPO = Path(__file__).resolve().parents[2]          # 01_在投_Bioinformatics_v1
CONTRACTS = REPO / "06_复现数据" / "data_contracts"
GENETIC = {
    "norman":   ("norman.h5ad", "genetic", "CRISPRa single+combinatorial (K562)"),
    "adamson":  ("adamson.h5ad", "genetic", "CRISPRi UPR panel (K562)"),
    "replogle_k562": ("replogle_k562_essential.h5ad", "genetic", "CRISPRi essential (K562)"),
    "replogle_rpe1": ("replogle_rpe1_essential.h5ad", "genetic", "CRISPRi essential (RPE1)"),
}
CHEMICAL = {
    "tahoe_crc": ("tahoe_crc.h5ad", "chemical", "Tahoe-100M CRC drug-dose (5 lines)"),
}


def genetic_vocab(conds):
    genes = set()
    for c in conds:
        toks = [t for t in str(c).split("+") if t and t != "ctrl"]
        genes.update(toks)
    return genes


def main():
    voc = {}
    meta = {}
    for name, (fn, cls, desc) in {**GENETIC, **CHEMICAL}.items():
        a = ad.read_h5ad(CONTRACTS / fn, backed="r")
        conds = sorted(set(a.obs["condition"].astype(str)))
        lines = sorted(set(a.obs["cell_type"].astype(str)))
        note = None
        if name == "norman" and lines == ["A549"]:
            # GEARS PertData norman h5ad stores cell_type "A549"; the source publication
            # (Norman et al. 2019) is K562, which is what the manuscript states.
            note = "contract obs cell_type reads A549; source publication (Norman et al. 2019) is K562"
            lines = ["K562"]
        if cls == "genetic":
            v = genetic_vocab(conds)
        else:
            v = set(conds)  # drug names as-is
        voc[name] = v
        meta[name] = {"file": fn, "class": cls, "description": desc,
                      "n_conditions": len(conds), "n_perturbations": len(v),
                      "cell_lines": lines}
        if note:
            meta[name]["cell_line_note"] = note
        a.file.close()

    pairs = []
    names = list(GENETIC) + list(CHEMICAL)
    for x, y in combinations(names, 2):
        cx, cy = meta[x]["class"], meta[y]["class"]
        if cx != cy:
            pairs.append({"a": x, "b": y, "pair_class": "cross-class",
                          "n_a": len(voc[x]), "n_b": len(voc[y]), "intersect": 0,
                          "jaccard": 0.0,
                          "verdict": "different perturbation classes; exact intersection not applicable by construction"})
            continue
        inter = voc[x] & voc[y]
        union = voc[x] | voc[y]
        jac = len(inter) / len(union) if union else 0.0
        same_family = {x, y} == {"replogle_k562", "replogle_rpe1"}
        if same_family:
            verdict = "same-family"
        elif not inter:
            verdict = "disjoint"
        else:
            verdict = "partial"
        pairs.append({"a": x, "b": y, "pair_class": "genetic-genetic",
                      "n_a": len(voc[x]), "n_b": len(voc[y]),
                      "intersect": len(inter), "jaccard": round(jac, 4),
                      "verdict": verdict,
                      "feasible_shared_conditions": len(inter)})
        if verdict == "partial":
            pairs[-1]["shared_examples"] = sorted(inter)[:10]

    out = {
        "protocol": "exact perturbation-vocabulary intersection across package contracts; genetic vocab = non-ctrl tokens of condition strings; chemical vocab = drug names; deterministic (sorted sets, no RNG)",
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "contracts": meta,
        "pairs": pairs,
        "summary": {
            "genetic_pairs": sum(1 for p in pairs if p["pair_class"] == "genetic-genetic"),
            "disjoint": sum(1 for p in pairs if p.get("verdict") == "disjoint"),
            "partial": sum(1 for p in pairs if p.get("verdict") == "partial"),
            "same_family": sum(1 for p in pairs if p.get("verdict") == "same-family"),
            "cross_class": sum(1 for p in pairs if p["pair_class"] == "cross-class"),
        },
    }
    repo_out = REPO / "04_代码与复现" / "results"
    repo_out.mkdir(parents=True, exist_ok=True)
    (repo_out / "vocab_atlas.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    supp = REPO / "00_投稿包" / "正本" / "04_补充材料" / "数据与结果"
    (supp / "vocab_atlas.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("atlas written:", out["summary"])
    for p in pairs:
        print(f"  {p['a']:14s} x {p['b']:14s} {p['pair_class']:16s} {p['verdict']:12s} |A|={p['n_a']:5d} |B|={p['n_b']:5d} inter={p['intersect']}")


if __name__ == "__main__":
    main()
