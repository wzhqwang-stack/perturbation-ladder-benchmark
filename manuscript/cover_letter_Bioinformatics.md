# Cover Letter — Bioinformatics (Oxford Academic)

30 November 2026

Dear Editors,

We submit our manuscript "Baseline-disciplined stress-testing of perturbation-response engines: a four-level generalization ladder from combinatorial CRISPR screens to a cross-system drug anchor" for consideration as an original paper in Bioinformatics.

Single-cell perturbation-response engines are routinely evaluated within the distribution of their training data. What happens when they are asked to cross a cell line, a study, a vocabulary, or a measurement modality is precisely the question a "virtual cell" must answer, and it has not been measured under baseline discipline. Our manuscript supplies that measurement.

We built a ladder in which transfer distance increases monotonically across four levels—combinatorial hold-out within a study (T3), cross-cell-line transfer (T1), cross-study transfer (T2), and cross-system/cross-modality transfer (T4)—and armed every level with permutation, control-passthrough and linear baselines, three seeds, absolute- and delta-centred metrics, and full reproducibility instrumentation (98 complete run records, each with seed/library/input-fingerprint configs; a same-seed rerun reproduced 12/12 stored statistics bit-identically).

Three findings we believe are of direct interest to Bioinformatics readers:

1. In-distribution advantage does not travel. GEARS beats linear baselines significantly on two of four T3 datasets (P_BH<0.001 on norman; P_BH<0.001 on K562; not significant on adamson), yet at T1/T2 no engine beats a random-permutation baseline that merely borrows another real condition's profile.

2. The reason is geometric, not a metric artifact. Delta-centred evaluation shows that borrowing any real perturbation already yields moderate response-direction correlation (delta-Pearson up to 0.66) that survives the control-splitting correction recently proposed for exactly this class of metrics (Nicol et al., bioRxiv 2026.05.07.723486): perturbation deltas share a dominant response axis, and the condition-specific component engines learn in-distribution does not transfer.

3. A zero-training retrieval route works where transfer fails. Anchoring on the TCM formulation CKI, direct transfer fails (R²=-0.20 to -0.41), but signature retrieval aligns CKI responses with mitotic-checkpoint perturbations (TTK/MPS1 top-1 across both cell lines and time points; gene-label permutation P_perm = 1/1001, B=1000), independently reproducing the published cell-cycle-arrest mechanism while remaining near-orthogonal to 5FU.

We believe this diagnostic, baseline-disciplined style—rather than another census of methods—fits Bioinformatics' methodological scope, and the CKI anchor demonstrates a concrete route for real-world pharmacology that the virtual-cell community is actively pursuing.

The manuscript has since been strengthened by an independent four-line leave-one-line-out replication on a harmonized panel (HepG2, Jurkat, K562 and RPE1; 643,413 cells; 638 shared conditions): multi-source identity remains the strongest zero-information baseline in three of four folds, a four-parameter calibration fitted on ten target conditions recovers the weakest line (+0.246 R²(DE)), and the released State evaluations on the same four lines fall in the same delta-correlation band (new Section 3.8; Tables S6–S8).

This manuscript is not under consideration elsewhere; the sole author has approved the submission; all data analyzed are public (GEO, figshare, HuggingFace CC0, NCBI), and the complete run-level evidence chain (98 complete run records with input fingerprints) and a one-click reproduction path are publicly available at https://github.com/wzhqwang-stack/perturbation-ladder-benchmark.

Sincerely,

Zhiqiang Wang
Department of General Surgery, Tongren Hospital, Shanghai Jiao Tong University School of Medicine, Shanghai, China
Email: wzhqwang@qq.com | ORCID: 0000-0001-9783-9766