# 转移层结果汇总（T1 跨细胞系 / T2 跨研究 / T4 跨体系 CKI）

- 生成时间：2026-11-02T22:16:23
- 口径：每条件先算再平均（mean-of-conds），再跨 seed 平均±std；n=每 seed 条件数（跨 seed 均值，四舍五入）。
- 正典 run：同 (模型,层级,方向,seed) 取 metrics 最新；转移层 run 按 meta.level 与 T3 网格隔离。
- T1 协议：源系全条件训练 → 目标系 ctrl 施加源机制；上下文细胞型=源系（无目标上下文，诚实标注）。
- T2 协议：零公共条件全未见扰动跨研究转移（norman∩adamson 扰动基因宇宙=∅）；scGen/CPA 机制性 N/A。
- T4 协议：跨体系 sc→bulk 演示；GEARS/scGen/CPA 机制性 N/A；签名检索见 run 目录 t4_signature_retrieval.csv。
- random=目标真值置换基线；mean=目标 ctrl 直通；linear_transfer=源系全局平均 delta 线性迁移。

## T1

| 方向 | 方法 | R²_deg (mean±std) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| replogle_k562_essential → replogle_rpe1_essential | cpa | 0.0333±0.279 | 0.5927±0.113 | 0.0306±0.006 | 0.7616±0.179 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | gears | -0.1816±0.033 | 0.6027±0.011 | 0.0242±0.001 | 0.9192±0.024 | 3 | 672 |
| replogle_k562_essential → replogle_rpe1_essential | linear_transfer | -0.0233±0.092 | 0.5322±0.055 | 0.0254±0.000 | 0.8369±0.058 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | mean_passthrough | -0.1798±0.034 | 0.7320±0.002 | 0.0000 | 0.9232±0.010 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | random | 0.4806±0.006 | 0.8574±0.001 | 0.2546±0.004 | 0.4059±0.002 | 3 | 848 |
| replogle_k562_essential → replogle_rpe1_essential | scgen | -0.0061±0.084 | 0.5506±0.044 | 0.0274±0.001 | 0.8088±0.051 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | cpa | 0.2258±0.050 | 0.7229±0.014 | 0.0442±0.004 | 0.4943±0.019 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | gears | -0.0611±0.041 | 0.7064±0.009 | 0.0428±0.003 | 0.6146±0.018 | 3 | 843 |
| replogle_rpe1_essential → replogle_k562_essential | linear_transfer | -0.0553±0.043 | 0.7692±0.004 | 0.0498±0.002 | 0.6122±0.029 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | mean_passthrough | 0.6071±0.001 | 0.8769±0.001 | 0.0000 | 0.2537±0.001 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | random | 0.6372±0.010 | 0.8805±0.003 | 0.0662±0.003 | 0.2330±0.004 | 3 | 848 |
| replogle_rpe1_essential → replogle_k562_essential | scgen | 0.0052±0.048 | 0.7750±0.002 | 0.0534±0.003 | 0.5852±0.033 | 3 | 848 |

## T2

| 方向 | 方法 | R²_deg (mean±std) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| adamson → norman | gears | -0.2379±0.095 | 0.6772±0.004 | 0.0823±0.006 | 0.9002±0.066 | 3 | 276 |
| adamson → norman | linear_transfer | 0.4040±0.011 | 0.7947±0.003 | 0.0747±0.001 | 0.5117±0.003 | 3 | 283 |
| adamson → norman | mean_passthrough | 0.3893±0.010 | 0.8110±0.002 | 0.0000 | 0.5153±0.001 | 3 | 283 |
| adamson → norman | random | 0.3187±0.020 | 0.8072±0.009 | 0.1512±0.006 | 0.5205±0.015 | 3 | 283 |
| norman → adamson | gears | -0.7794±0.374 | 0.6005±0.015 | 0.1131±0.007 | 1.2861±0.083 | 3 | 56 |
| norman → adamson | linear_transfer | 0.3989±0.013 | 0.8478±0.006 | 0.0963±0.002 | 0.4073±0.006 | 3 | 86 |
| norman → adamson | mean_passthrough | 0.4132±0.017 | 0.8429±0.006 | 0.0000 | 0.3989±0.002 | 3 | 86 |
| norman → adamson | random | 0.6307±0.027 | 0.8908±0.007 | 0.2628±0.003 | 0.2638±0.005 | 3 | 86 |

## T4

| 方向 | 方法 | R²_deg (mean±std) | pearson_deg | Jaccard@20 | MSE_deg | seeds | n |
|---|---|---|---|---|---|---|---|
| K562-CRISPR → GSE124715 | linear_transfer | -0.3230 | 0.4721 | 0.0162 | 0.7371 | 1 | 8 |
| K562-CRISPR → GSE124715 | mean_passthrough | -0.4090 | 0.4571 | 0.0000 | 0.7932 | 1 | 8 |
| K562-CRISPR → GSE125933 | linear_transfer | -0.2001 | 0.5376 | 0.0043 | 0.6131 | 1 | 6 |
| K562-CRISPR → GSE125933 | mean_passthrough | -0.2430 | 0.5311 | 0.0000 | 0.6417 | 1 | 6 |

## T3-dose（Tahoe-CRC 剂量维度，seed 149）

单种子演示（非三 seed 统计），因该层是契约级可行性验证而非引擎对比。基线条件集 1,082 是 CPA 条件集 1,135 的**严格子集**（交集 1,082、CPA 独有 53、基线独有 0），故同时列 full 与 matched-subset 两行；正文 §3.5 引用的是 matched-subset 值（like-for-like）。

| 协议 | 方法 | R²_deg | Jaccard@20 | n | 说明 |
|---|---|---|---|---|---|
| 外推 | CPA（log 空间流） | −4.285 | 0.076 | 1,135 | full set |
| 外推 | CPA（log 空间流） | **−4.225** | 0.075 | 1,082 | **matched subset** |
| 内插 | CPA（log 空间流） | −4.301 | 0.086 | 395 | — |
| 外推 | CPA（raw counts） | −0.277 | 0.350 | 1,135 | full set |
| 外推 | CPA（raw counts） | **−0.276** | 0.351 | 1,082 | **matched subset** |
| 外推 | linear_transfer | 0.838 | 0.075 | 1,082 | — |
| 外推 | mean_passthrough | 0.809 | 0.000 | 1,082 | — |
| 外推 | random（permutation） | 0.754 | 0.039 | 1,082 | — |

来源：
esults_runs/cpa_tahoe_crc_T3-dose_s149_cpu20261031-162126-1ef8/metrics.json、cpa_tahoe_crc_T3-dose-interp_s149_cpu20261031-163250-a962/metrics.json、cpa_tahoe_crc_T3-dose-counts_s149_cpu20261031-182225-1404/metrics.json、aselines_tahoe_crc_T3-dose_s149_cpu20261031-130917-571c/metrics.json；matched-subset 值由各 run 的 per_condition_*.csv 按交集条件重算（逐条件均值）。

插补与外推同时失败，排除「CPA 不会外推」这一解释，指向 setup–data-form 交互；raw-count 流把方向信息恢复（Jaccard 0.350）但量级仍不可用。
