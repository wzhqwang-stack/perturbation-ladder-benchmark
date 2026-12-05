# ci/ — CPU 数值内核的跨机指纹

本目录只有一件事：把论文的**纯 CPU** 数值内核固化成可以在任意机器上逐位比对的指纹，
供 `.github/workflows/cpu-repro.yml` 在 GitHub 托管的 `ubuntu-latest` 上复算。
不依赖 GPU、大数据或网络（除 pip）。

## 指纹覆盖的两条代码路径

| 字段 | 代码路径 | 规模 | 比对方式 |
|---|---|---|---|
| `floor_mean` | `pfloors.permutation_floor`（`r2_de`，top-20 DE） | 96 条件 × 1024 基因，10 draws | `float.hex()` 逐位 |
| `split_pearson` | `pfloors.split_delta_pearson` | 128 细胞 × 5000 基因 | `float.hex()` 逐位 |
| `cos_sha256` | `D @ d` gemv + 行范数（T4 检索几何） | 1092 × 5000 | 整个余弦向量 float64 字节的 SHA-256 |

夹具由 NumPy PCG64 固定种子在内存中生成，取值是 `整数 / 2**30` 的二进制精确小数，
因此输入在 Windows / Linux 上逐位相同；跨平台差异只可能来自归约顺序、BLAS 内核和线程数。

## 运行

```bash
python ci/fingerprints.py                            # 只打印
python ci/fingerprints.py --write ci/expected_fingerprints.json   # 记录本机值
python ci/fingerprints.py --expect ci/expected_fingerprints.json  # 不一致则 exit 1
```

门禁步骤固定 `OPENBLAS_CORETYPE=Haswell` + `OPENBLAS_NUM_THREADS=1`：这两个变量会改变
gemv 的分块与求和顺序，**不固定就无法比较**（实测同一台机器 1 线程与多线程的
`cos_sha256` 不同，而 floor / split 不受影响）。workflow 里另有一步不设防的
`Diagnostic` 跑默认分发，只记录、不门禁。

## 本机基线（2026-12-05，Windows 11，Python 3.12.10）

| 环境 | numpy | OpenBLAS | 三个指纹 |
|---|---|---|---|
| 论文冻结 venv | 2.5.4 | 0.3.34.106.0 | `0x1.49cbf6cd3ec2ep-1` / `0x1.fc7609c9ca396p-1` / `e59b2f6a…b9412cb` |
| venv_state | 2.5.5 | 0.3.34.237.2 | 同上，3/3 逐位一致 |

## 与论文里那两个历史常量的关系（重要）

`0.4457374676648502`（permutation floor）与 `9bfa712adb212276743c710789ffe37f`
（5000 维余弦 SHA-256）来自**真实数据矩阵**（K562 delta 库 1092 × 5000），这些矩阵
按 `.gitignore` 不入库，因此本 workflow **不能**复算这两个历史值；它复算的是同一函数、
同一形状、同一条 BLAS 路径上的确定性夹具。要把历史常量本身纳入 CI，需要把对应的
float64 矩阵（约 44 MB）作为 release 资产挂出并在 workflow 里下载，目前未做。
