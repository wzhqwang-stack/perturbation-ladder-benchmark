# Benchmarking single-cell perturbation-response prediction against permutation baselines across four levels of generalization

Code, run-level evidence and verification for the manuscript
*"Benchmarking single-cell perturbation-response prediction against permutation baselines across four levels of generalization"*.

The ladder changes one factor at a time — combinatorial hold-out within a study (T3), cross-cell-line transfer (T1), cross-study transfer (T2), a dose dimension, and cross-system/cross-modality transfer anchored on a real drug formulation (T4, Compound Kushen Injection) — and arms every level with permutation, control-passthrough and linear baselines, three seeds, and delta-centred diagnostics.

## Repository layout

```
scripts/            full pipeline (contracts, splits, level runs, aggregation, figures, T4 retrieval)
pfloors/            standalone diagnostic instruments (permutation floor, control-split delta-Pearson,
                    vocabulary audit) with 19 unit tests and a CLI; NumPy/SciPy only; installable
                    (pyproject.toml, `pip install -e .`, console script: pfloors)
supplementary/      Tables S1-S14 as Markdown, plus the four_line/ JSON artifacts
manuscript/         manuscript and cover letter (Markdown + docx)
scripts/patches/    upstream compatibility patches (GEARS x scipy)
results/runs/       per-run evidence: metrics.json + per-condition CSVs for all runs (models/predictions excluded; regenerable per RUNBOOK)
results/            aggregated artifacts referenced by the manuscript (delta-Pearson appendix, retrieval null)
docs/               grid summary (BH-corrected significance table)
figures/            P1–P7 (PNG 350 dpi + PDF vector)
RUNBOOK.md          one-page reproduction guide (data download → runs → aggregation → figures)
verify_repo.py      numeric self-check over the artifacts included in this repository (12 checks, exit 0 = pass)
verify_package.py   the 71-assertion check used for submission; it also inspects the data contracts and the
                    submission directory, so it runs in the full submission package, not in this clone
checksums.csv       SHA-256 fingerprints of every source data file, with origin URLs
requirements.txt    frozen environment (main); requirements_cpa.txt (CPA subsystem)
pyproject.toml      package metadata for the installable pfloors module (console script: pfloors)
```

## Quickstart

```powershell
python -m venv venv && venv\Scripts\activate
pip install -r requirements.txt
python verify_repo.py            # 12/12 PASS in this clone, no GPU needed
pip install -e .                 # optional: installs the `pfloors` package + console script
pfloors --help
# verify_package.py (71 assertions) runs in the full submission package, which also contains data_contracts/
```

Full reproduction (data download → five levels → aggregation → figures) follows `RUNBOOK.md`; raw data are public (figshare / GEO / HuggingFace CC0 / NCBI) and every source file is fingerprinted in `checksums.csv`.

## Data access

| Dataset | Source |
|---|---|
| norman / adamson / replogle-K562 / replogle-RPE1 (GEARS PertData) | figshare (GEARS distribution zips; see checksums.csv) |
| GO essential / gene2go | GEARS distribution |
| GSE124715, GSE125933 (bulk drug-response) | GEO |
| Tahoe-100M (CRC contract source) | HuggingFace `tahoebio/Tahoe-100M` (CC0) |
| NCBI gene_info | NCBI |

## Verification

`python verify_repo.py` re-derives every headline number in the manuscript from the included run-level artifacts: T3 GEARS on four datasets, T1 permutation/CPA, T2 GEARS/linear, control-split delta-Pearson, T4 linear baselines, the 14-query retrieval permutation null, and the BH-corrected grid counts.

## License

Code: MIT (see `LICENSE`). Data sources follow their original licenses (CC0 / public accessions).

## Citation

Manuscript under submission; citation block to be added upon acceptance.

## Update — 5 December 2026

This snapshot adds the revisions made during the submission-preparation review:

- **Supplementary tables S6-S13** (four-line leave-one-line-out panel, held-out recomputation, the State and PIE
  pilots, anchor comparison). `deltas_4lines.npz` (115 MB) is **not** included here because it exceeds GitHub's
  per-file limit; it ships with the submission package and can be regenerated with `scripts/s26_ruler_bridge.py`.
- **`pfloors/`**: the three diagnostic instruments released as a dependency-light module with unit tests.
- **New run records**: `results/runs/s28_*` (signed-cosine re-ranking of the T4 retrieval), `s29_*` (T4 three-seed
  replication), `s32_*` (TTK sampling/panel sensitivity), `s33_*` (panel x seed interaction).
- **verify_package.py** complements the 12-check verify_repo.py: 71 assertions over run artifacts,
  supplementary tables, figures and the data fingerprint list.

Headline corrections relative to the November snapshot: reference style and table numbering were fixed, four
literature entries carried wrong author fields and are corrected, the intersection figure is 105 vs 86 perturbed
genes (not 106 vs 87), and the T4 retrieval is reported by signed cosine (an earlier `|cos|` ranking surfaced
negative correlations as hits, which is retracted).
