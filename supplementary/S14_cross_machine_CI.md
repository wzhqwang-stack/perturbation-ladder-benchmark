# Table S14. Cross-machine CPU reproduction (GitHub Actions) – 2026-12-05

## Conclusion

**Success.** On GitHub-hosted `ubuntu-latest` (Linux x86-64, glibc 2.43, Python 3.12.16,
numpy 2.5.5, scipy-openblas 0.3.34.237.2, SkylakeX dispatch), the three numerical-kernel fingerprints are
**bit-identical** to the local Windows machine (Python 3.12.10, numpy 2.5.4, OpenBLAS 0.3.34.106.0, Haswell).

- run: <https://github.com/wzhqwang-stack/perturbation-ladder-benchmark/actions/runs/47557837966>
- commit: `fe1dbe0` (main), job `cpu-repro` = success, job wall time 35 s (19:08:34→19:09:09 UTC)

## Measured numbers

| Fingerprint | local Windows (1 thread) | ubuntu-latest (1 thread, default dispatch) | Difference |
|---|---|---|---|
| `permutation_floor` mean | `0.6441342473548326` / `0x1.49cbf6cd3ec2ep-1` | same | 0 bit |
| `split_delta_pearson` | `0.9930880602670296` / `0x1.fc7609c9ca396p-1` | same | 0 bit |
| 1092-dimensional cosine SHA-256 | `e59b2f6a7530abdcabb587f36d0963eb61e4c12f9f50b6157f0ff4b08b9412cb` | same | 0 bit |

Diagnostic matrix (same run, ubuntu):

| Variant | floor | split | cos SHA-256 |
|---|---|---|---|
| default threads (4 vCPU) | same | `...396` (`...397` in another run) | `b9c1e93b...5928ec` |
| default threads + Haswell kernel | same | `...396` | `b9c1e93b...5928ec` |
| 1 thread | same | `...396` | `e59b2f6a...b9412cb` |
| 1 thread + Haswell kernel | same | `...396` | `e59b2f6a...b9412cb` |

Interpretation: **thread count is the only variable that flips bits** (multi-threaded gemv blocks by row, changing the summation order); the CPU kernel
Haswell vs SkylakeX/AVX-512 does not change any bit in this case. Local multi-threading likewise yields a different cos SHA.

## Assertions / unit tests

- `pytest pfloors/tests -q` → **19 passed in 2.24s** (verbatim from the ubuntu log)
- `python verify_repo.py` → **12/12 PASS** (verbatim from the ubuntu log, last line `12/12 PASS`)
- `ci/fingerprints.py --expect` → **3/3 bit-identical**

## Artefacts

| Path | Description |
|---|---|
| `.github/workflows/cpu-repro.yml` | workflow (checkout→py3.12→pip→pytest→verify→fingerprint gate→diagnostic matrix→publish) |
| `ci/fingerprints.py` | fingerprint computation/recording/comparison; `--expect` exits 1 on mismatch |
| `ci/expected_fingerprints.json` | locally recorded values (hex + SHA) |
| `ci/publish_run.py` | aggregates the runner-measured values of this run |
| `ci/README.md` | protocol, measured matrix, boundaries |
| branch `ci-fingerprints` : `ci/last_ubuntu_run.json` | the run's self-published public record (anonymously readable) |

Viewing command:

```
git -C "<local clone of gh_paper2>" show origin/ci-fingerprints:ci/last_ubuntu_run.json
```

## Relation to the two historical constants (important, not covered)

`0.4457374676648502` and `9bfa712adb212276743c710789ffe37f` come from real data matrices
(the K562 delta library, 1092 × 5000), which are excluded from the repository by `.gitignore`. CI recomputes with deterministic fixtures using the **same functions, same shapes,
and same BLAS paths**, yielding the new values tabulated above; **the two historical constants themselves were not recomputed in CI**,
and their scripts and inputs no longer exist on disk (they appear only in the project-internal `note 00` on the reverse-T2 round and the three verdicts, dated 2026-12-04).
To bring them into CI, the 1092×5000 float64 matrix (approximately 44 MB) would have to be attached as a release asset and downloaded by the workflow.

## What is not covered

1. **GPU training cannot be reproduced in CI**: hosted runners have no GPU, nor the 1.6 GB of raw data or the 42 GEARS checkpoints;
   the T3 training chain still relies on same-machine same-seed replay plus archived checkpoints.
2. The 12 assertions of `verify_repo.py` check the **archived run records**, not a re-run of training.
3. The Actions log API requires authentication (anonymous requests receive 403), so the numbers are taken from the job's self-published `ci/last_ubuntu_run.json`;
   the verbatim pytest/verify lines (`19 passed`, `12/12 PASS`) are also inside that JSON.
4. This run used no GPU, took no `_gpu.lock`, queued for 0 minutes, and has no training-step/seed counts to report (pure CPU job).

## S14.1 What this means for the paper's reproducibility claims

- **What can be claimed**: the deterministic computation path is **bit-identical** across three mutually isolated environments (local numpy 2.5.4/OpenBLAS 0.3.34.106, a second local environment numpy 2.5.5/0.3.34.237, GitHub-hosted Ubuntu / glibc 2.43 / 0.3.34.237.2 SkylakeX) (0-bit difference, including SHA-256). This is evidence at the level of "different machine, different operating system, different BLAS build", no longer two venvs on the same machine.
- **What cannot be claimed**: there is no cross-machine evidence for GPU training or GPU inference (free CI has no GPU runners); the 7.28 GB of data contracts are not in the repository, and CI runs only the pure numerical kernels.
- **One incidental lesson**: **thread count is the only variable that flips bits** (multi-threaded gemv blocks by row, changing the summation order); the CPU kernel Haswell vs SkylakeX/AVX-512 does not change any bit under this workload. Reproduction instructions must therefore state the thread count explicitly, otherwise "the same code" will produce different hashes.

## S14.2 How to verify this yourself

```bash
git clone https://github.com/wzhqwang-stack/perturbation-ladder-benchmark
cd perturbation-ladder-benchmark
python -m pytest pfloors/tests -q          # 19 passed
python verify_repo.py                      # 12/12 PASS
python ci/fingerprints.py --threads 1      # print the three fingerprints, compare against this table
```

Public run records on GitHub Actions: `Actions → cpu-repro` (most recent commit `fe1dbe0`, 35 s).
