# ci/ — CPU 数值内核的跨机指纹

本目录把论文的**纯 CPU** 数值内核固化成可在任意机器上逐位比对的指纹，供
`.github/workflows/cpu-repro.yml` 在 GitHub 托管的 `ubuntu-latest` 上复算。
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

门禁步骤**只固定线程数**（`OPENBLAS_NUM_THREADS=1`），CPU 分发保持 runner 默认：
线程数会改变 gemv 的行分块与求和顺序，是实测唯一会翻转比特的变量；CPU 内核不是。

## 实测：2026-12-05，ubuntu-latest（run 47555790026，commit 42bcd49）

Runner：`Linux-7.0.0-1020-azure-x86_64-with-glibc2.43`，Python 3.12.16，numpy 2.5.5，
scipy-openblas 0.3.34.237.2（DYNAMIC_ARCH，构建标注 SkylakeX MAX_THREADS=64）。
本机记录：Windows 11，Python 3.12.10，numpy 2.5.4，scipy-openblas 0.3.34.106.0（Haswell）。

| 变体 | floor (`hex`) | split (`hex`) | cos SHA-256 |
|---|---|---|---|
| **本机 Windows，1 线程** | `0x1.49cbf6cd3ec2ep-1` | `0x1.fc7609c9ca396p-1` | `e59b2f6a…b9412cb` |
| **ubuntu 门禁，1 线程，默认分发** | `0x1.49cbf6cd3ec2ep-1` | `0x1.fc7609c9ca396p-1` | `e59b2f6a…b9412cb` |
| ubuntu，1 线程，Haswell 内核 | 同上 | 同上 | 同上 |
| ubuntu，默认线程（4 vCPU） | 同上 | 同上（另一次运行为 `…397`，1 ulp 漂移） | `b9c1e93b…5928ec` |
| ubuntu，默认线程 + Haswell 内核 | 同上 | 同上 | `b9c1e93b…5928ec` |

结论：

- 三个指纹在 **Windows/Haswell 与 Linux/SkylakeX** 之间逐位一致（1 线程下），
  差异变量只有 OS、glibc、Python 构建、numpy 补丁版与 OpenBLAS 构建。
- `cos_sha256` 对**线程数**敏感：多线程 gemv 按行分块，求和顺序变化即换哈希；
  同一台 Windows 上多线程也与单线程不同。CPU 内核（Haswell vs SkylakeX/AVX-512）
  在本例中**不改变任何比特**。
- `floor_mean` 在全部变体下恒定；`split_pearson` 多线程下偶尔末位漂移 1 ulp。

## 与论文里那两个历史常量的关系（重要）

`0.4457374676648502`（permutation floor）与 `9bfa712adb212276743c710789ffe37f`
（5000 维余弦 SHA-256）来自**真实数据矩阵**（K562 delta 库 1092 × 5000），这些矩阵
按 `.gitignore` 不入库，因此本 workflow **不能**复算这两个历史值；它复算的是同一函数、
同一形状、同一条 BLAS 路径上的确定性夹具。要把历史常量本身纳入 CI，需要把对应的
float64 矩阵（约 44 MB）作为 release 资产挂出并在 workflow 里下载，目前未做。

## 边界

- 只覆盖 CPU 数值内核（归约 + gemv）。**GPU 训练不可在 GitHub 托管 runner 上复现**：
  没有 GPU，也没有 1.6 GB 的原始数据与 42 个 GEARS checkpoint。T3 训练链的复现仍靠
  同机同 seed + 归档 checkpoint 回放（论文 §2.6）。
- `verify_repo.py` 的 12 条断言是对**已归档 run 记录**的核对，不是重跑训练。
