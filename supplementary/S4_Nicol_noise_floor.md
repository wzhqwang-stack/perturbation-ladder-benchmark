# Table S4. Explicit treatment of the Nicol bias: bias magnitude, noise floor, above-floor signal

Source: Nicol PB, Shivakumar S, Irizarry RA. Spurious correlation inflates performance in single-cell perturbation prediction. bioRxiv 2026.05.07.723486 (doi:10.64898/2026.05.07.723486).
Method: control split (ctrl_A = center for true deltas, ctrl_B = center for predicted deltas; 1,000 cells each, split evenly from the source's 2,000 control cells); floor = the delta-Pearson, under the split protocol, between the true delta and the control-noise difference of "control passthrough" (the expected level of an uninformative prediction).

## 1. Bias magnitude (shared controls − control split, paired per condition)

| Level | Direction | n | GEARS median bias [5%,95%] | random median bias [5%,95%] |
|---|---|---|---|---|
| T1 | k562→rpe1 | 2016 | 0.0036 [-0.013,0.018] | 0.0013 [-0.018,0.028] |
| T1 | rpe1→k562 | 2529 | 0.0004 [-0.015,0.014] | 0.0012 [-0.034,0.041] |
| T2 | adamson→norman | 828 | 0.0003 [-0.015,0.016] | 0.0005 [-0.031,0.035] |
| T2 | norman→adamson | 169 | 0.0031 [-0.012,0.018] | 0.0016 [-0.022,0.026] |
| T3 | adamson | 63 | 0.0012 [-0.011,0.025] | 0.0003 [-0.012,0.030] |
| T3 | norman | 353 | 0.0007 [-0.028,0.042] | -0.0001 [-0.033,0.031] |
| T3 | replogle_k562_essential | 816 | 0.0012 [-0.044,0.062] | 0.0001 [-0.034,0.033] |

Conclusion: under this benchmark (2,000 control cells per level, ≤500 perturbed cells per condition), the median magnitude of the control-reuse bias is 0.0001–0.0036 (90% intervals roughly ±0.02–0.06), practically negligible. This is consistent with the "bias becomes severe when control cells are limited" regime reported by Nicol et al.; this dataset does not fall in that high-risk interval.

## 2. Noise floor and above-floor signal (split protocol)

| Level | Direction | Floor mean±s.d. | GEARS split | Above floor | Per-condition win rate | random split | Above floor | Per-condition win rate |
|---|---|---|---|---|---|---|---|---|
| T1 | k562→rpe1 | 0.145±0.389 | 0.149 | 0.004 | 52% | 0.660 | 0.515 | 91% |
| T1 | rpe1→k562 | 0.008±0.269 | 0.289 | 0.281 | 82% | 0.289 | 0.281 | 77% |
| T2 | adamson→norman | -0.003±0.343 | 0.218 | 0.220 | 80% | 0.310 | 0.312 | 74% |
| T2 | norman→adamson | -0.071±0.308 | 0.254 | 0.324 | 89% | 0.599 | 0.670 | 91% |
| T3 | adamson | 0.080±0.386 | 0.812 | 0.732 | 95% | 0.743 | 0.662 | 94% |
| T3 | norman | -0.020±0.334 | 0.701 | 0.721 | 95% | 0.301 | 0.321 | 74% |
| T3 | replogle_k562_essential | -0.003±0.280 | 0.591 | 0.594 | 92% | 0.222 | 0.225 | 71% |

## 3. Interpretation

1. **T1 K→R: the delta signal of GEARS is indistinguishable from the noise floor** (0.149 vs floor 0.145, +0.004 above floor, per-condition win rate 52%); in the cross-line forward direction GEARS carries no transferable directional information at all, and the strong performance of random (0.660, +0.515 above floor, win rate 91%) is a genuine borrowing effect.
2. **T1 R→K / both T2 directions: both methods exceed the floor** (GEARS +0.22 to +0.32, random +0.28 to +0.67); borrowing effects outweigh model transfer, but GEARS is not at zero signal either (win rate 77–89%), and the negative result is "not strong enough" rather than "completely absent".
3. **T3: GEARS exceeds the floor by +0.59 to +0.73, with win rates of 92–95%**; the in-distribution condition-specific signal is real and robust (random is also high on adamson, consistent with the condition homogeneity of that panel; see Section 2.2 of the main text).
4. The floor itself varies strongly across levels (−0.07 to +0.145): the RPE1 control structure contributes the high floor of T1 K→R; reporting the "above-floor margin" is more stringent than reporting the raw delta-Pearson, and this paper adopts the latter as the primary protocol.
