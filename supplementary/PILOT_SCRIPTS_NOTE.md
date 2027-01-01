# Supplementary scripts for the State and PIE pilots (S10–S13)

The main pipeline lives in `scripts/` (see RUNBOOK.md). The **State and PIE pilot
analyses** (Tables S10–S13 and the PIE T1 reports) were run with a separate set of
staged scripts, kept in two working directories during the study:

| Directory (study workspace) | Contents |
|---|---|
| `_pie_ladder/code/` | `s03`–`s21`, `s24`–`s26` PIE build/eval scripts (`s08_pie_eval.py`, `s11_delta_r2.py`, `s15_build_adamson.py`, `s17_pie_t2_eval.py`, `s19_build_t2_sources.py`, `s25_build_adamson2norman.py`, `s26_rev_eval.py`, ...), the T1 evaluation frame (`t1_eval_lib.py`, `t1f_run_s150.ps1`, `t1f_ckpt_digest.py`) |
| `_state_ladder/code/` | `s33_state_predict.py`, `s90`–`s105` State/Arc inference and benchmark scripts (`s98_arc_infer.py`, `s99_gpu_run.py`, `s100b_eval_arc_subset.py`, `s101_pert_repr_sensitivity.py`, ...) |

References of the form `code/...` in Tables S10–S13 and in the technical reports
point to these directories (relative to the respective ladder workspace), **not**
to the repository-root `scripts/`. The frozen outputs they produced are archived
in `supplementary/数据与结果/` (JSON/CSV) and `results/runs/`; every headline number
in S10–S13 can be re-checked against those artefacts without re-running the pilots.

The four-line scripts (`s25_gate_loo4.py`, `s26_ruler_bridge.py`, `s30_holdout_fold.py`,
`s32_fit_conditions.py`, `metrics.py`) **are** in repository-root `scripts/`
(`gate_report.json` is their output, archived in `supplementary/four_line/`); references to them as `code/scripts/...` in S9 are legacy notation for
`scripts/...`.
