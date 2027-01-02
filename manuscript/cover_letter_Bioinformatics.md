# Cover Letter — Bioinformatics (Oxford Academic)

2 January 2027

Dear Editors,

We submit our manuscript **"Benchmarking single-cell perturbation-response prediction against permutation baselines across four levels of generalization"** for consideration as an Original Paper in *Bioinformatics*.

Perturbation-response engines are almost always evaluated inside the distribution of their training data. Whether they
survive a change of cell line, of study, of gene vocabulary or of measurement modality is exactly the question a
"virtual cell" has to answer, and it has not been measured under baseline discipline. This manuscript supplies that
measurement.

We built a ladder in which transfer distance increases monotonically across four levels — combinatorial hold-out
within a study (T3), cross-cell-line transfer (T1), cross-study transfer (T2) and cross-system/cross-modality transfer
(T4) — and gave every level permutation, control-passthrough and linear baselines, three seeds, both absolute- and
delta-centered metrics, and a full reproducibility chain (98 complete run records with seed, library and input
fingerprints; a same-seed rerun reproduced 12/12 stored statistics bit-identically). The cross-study level is disjoint by construction: its two source studies share zero perturbed genes (105 vs 86 measured), so T2 tests transfer across a fully disconnected vocabulary.

Three results we think will interest your readers:

1. **In-distribution advantage does not travel.** GEARS beats linear baselines on T3 (P_BH<0.001 on norman and on
   K562), yet at T1/T2 no engine beats a perturbation-permutation baseline that simply borrows another real
   condition's profile on perturbation-specific (delta-centered) signal.

2. **The reason is geometric, not a metric artifact.** Under delta-centered evaluation, borrowing any real
   perturbation already yields moderate response-direction agreement (delta-Pearson up to 0.66), and this survives
   the control-splitting correction proposed for exactly this class of metrics (Nicol et al., bioRxiv 2026).

3. **A zero-training retrieval route works where transfer fails.** Direct transfer of the CKI formulation fails
   (R² = −0.20 to −0.41), but signature retrieval aligns it with mitotic-checkpoint perturbations (TTK/MPS1 rank 1 in
   both cell lines and all time points; P_perm = 1/1001), reproducing the published cell-cycle-arrest mechanism while
   staying near-orthogonal to 5FU.

We believe this diagnostic, baseline-disciplined style — rather than another census of methods — fits the journal's
methodological scope, and the CKI anchor shows a concrete route for real-world pharmacology.

The manuscript is not under consideration elsewhere; the authors have approved this submission; all analysed
data are public (GEO, figshare, HuggingFace CC0, NCBI); the full run-level evidence chain and a one-command
reproduction path are at https://github.com/wzhqwang-stack/perturbation-ladder-benchmark.

Sincerely,

Zhiqiang Wang (corresponding author)
Department of General Surgery, Tongren Hospital, Shanghai Jiao Tong University School of Medicine, Shanghai, China
Email: wzhqwang@qq.com | ORCID: 0000-0001-9783-9766
