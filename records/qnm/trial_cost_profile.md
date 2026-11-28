# E0 phase profile of the larger trial spaces

_GRASS `9189557` for (a–d). Row (e) replays `16162dd` plus the archived weighted-basis patch. One serial Release process per build and trial set._

Process wall in seconds. Phase cells are percentages of timed process wall. Cert and polish include child phases already counted in other columns. The TSV contains individual phases, call/RHS counts and per-pass events.

| Case | Trials | Base / timed s | Timer Δ % | Covered % | BG / setup | LU / condition | V / H1 / H2 solves | Jets / weak | AAA / spectrum | Cowling / zggev | Cert / polish | Neutral / band / Dirac |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a-old | 8,1 | 33.58 / 33.28 | -0.87 | 99.05 | 0.4/7.7 | 26.3/10.5 | –/–/16.5 | 9.0/5.7 | 0.6/4.6 | 6.6/0.3 | 49.2/5.6 | –/–/– |
| a-new | 12,3 | 124.45 / 112.72 | -9.42 | 99.88 | 0.1/2.4 | 11.0/5.6 | –/–/12.8 | 10.5/7.9 | 1.7/15.3 | 23.5/2.7 | 41.7/22.8 | –/–/– |
| b-old | 5,2 | 34.78 / 34.29 | -1.43 | 99.15 | 0.4/3.7 | 46.3/16.9 | 12.9/–/– | 0.0/2.4 | 0.0/1.6 | –/0.5 | 58.3/0.3 | –/–/– |
| b-new | 12,2 | 57.17 / 49.28 | -13.80 | 99.61 | 0.2/2.9 | 37.7/15.7 | 17.3/–/– | 0.0/4.5 | 0.0/5.5 | –/3.0 | 60.6/2.1 | –/–/– |
| c-old | 8,0 + 8,2 | 15.27 / 13.71 | -10.17 | 98.16 | 1.9/13.2 | 2.0/– | 1.4/–/– | –/– | –/– | –/– | –/– | –/–/76.8 |
| c-new | 12,0 + 12,2 | 18.82 / 16.79 | -10.78 | 99.09 | 1.5/11.5 | 1.7/– | 1.5/–/– | –/– | –/– | –/– | –/– | –/–/80.3 |
| d-old | 3,1 | 13.46 / 13.69 | +1.74 | 99.35 | 9.9/0.1 | –/– | –/–/– | –/– | –/– | –/– | –/– | 64.5/8.2/– |
| d-new | 5,2 | 22.97 / 23.75 | +3.38 | 99.18 | 5.7/0.1 | –/– | –/–/– | –/– | –/– | –/– | –/– | 75.6/7.0/– |
| e-il | 12,3 | 226.89 / 222.55 | -1.91 | 99.90 | 2.3/4.3 | 11.3/6.8 | –/–/13.3 | 11.5/8.2 | 0.4/3.5 | 31.4/0.9 | 44.4/28.9 | –/–/– |
| e-displacement | 12,2 | 188.64 / 187.46 | -0.63 | 99.92 | 2.7/2.7 | 23.1/14.4 | 7.4/–/10.2 | 8.2/5.0 | 0.4/12.8 | –/4.0 | 58.9/4.0 | –/–/– |

V/H1/H2 are block solve batches in value-only, first-jet and second-jet evaluations. Condition includes its single-RHS sweeps. BG includes equilibrium. QNM jets include nested field derivatives. Neutral is response/jets/interp. Band includes driver and condition. Dirac includes exclusive profiles/RHS/diagnostics/pencil/QZ/jets/interp. Other timed phases are in the TSV.

Survey roots and pass counts per branch (IL +2 then −2 where paired). a-old 11/11 roots in 2/2 · a-new 20/19 roots in 2/2 · b-old 26 roots in 1 · b-new 35 roots in 1 · e-il 20 roots in 2 · e-displacement 41 roots in 2.

| Pair | nt | Wall | Setup | LU | Condition | V / H1 / H2 | Jets | Weak | AAA | Spectrum | Cert / polish | Neutral / band / Dirac |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a | 18→52 | 1.15 | 0.06 | 0.33 | 0.55 | –/–/0.91 | 1.30 | 1.46 | 2.11 | 2.30 | 0.99/2.47 | –/–/– |
| b | 32→67 | 0.49 | 0.15 | 0.21 | 0.39 | 0.89/–/– | 0.01 | 1.35 | 0.66 | 2.16 | 0.54/2.95 | –/–/– |
| c | 47→67 | 0.57 | 0.18 | 0.06 | – | 0.89/–/– | – | – | – | – | –/– | –/–/0.70 |
| d | 8→18 | 0.68 | 0.15 | – | – | –/–/– | – | – | – | – | –/– | 0.87/0.48/– |

Effective exponent `log(t_new/t_old)/log(nt_new/nt_old)`. Dirac includes the monopole (9→13) and three meridional solves (47→67). Counts, support sizes, multiplicity and phase mixes can change with trials. Row (e) has no paired exponent.

## Neon E0 criteria

- (a) **failed**. 39.87% (44.947/112.725 s) vs 45% for confluent spectrum + AAA + all polishing.
- (b) **failed**. 41.76% (6.261/14.994 s) vs 75% for increase in barycentric spectrum + block solves.
- (c) **held**. 91.05% (2.801/3.076 s) vs 80% for increase in isolated linear Dirac loop regions and RHS solves.
- (d) **held**. 75.57% (17.946/23.748 s) vs 65% for stationary response + field jets + interpolation.
- Dirac's broader named regions account for 95.08% including quadratic contractions and residual setup. The isolated measurement includes per-mode local diagnostics, fixed-width projection, RHS, interpolation and block solves.
- Using baseline walls for the denominators gives (a) 36.1%, (b) 28.0%, (c) 78.8%, (d) 78.1%. Baseline and timed runs sampled different host activity.
- Displacement certification LUs rose from 39 to 52. LU and condition estimation together added 4.67 s.

## Proposal order by addressable wall
Each ceiling uses one timed process per new-set workload (612.55 s total). Target shares are percentages of the named process. Ceilings overlap. P3's Hermite ceiling is zero for value-only (b). P3 and P5 partly target some counted phases. P6 covers one solve.

- **P5** 294.11 s / 48.0% pooled for block LU, solves, condition and metric jets (a-new 39.9%, b-new 70.7%, e-il 43.0%, e-displacement 63.3%).
- **P4** 96.32 s / 15.7% pooled for Cowling pencil evaluations (a-new 23.5%, e-il 31.4%).
- **P3** 95.65 s / 15.6% pooled for Hermite certification solves, jets and weak work (a-new 21.3%, b-new 0.0%, e-il 22.8%, e-displacement 11.2%).
- **P1** 55.49 s / 9.1% pooled for AAA and dense spectrum (a-new 17.1%, b-new 5.5%, e-il 4.0%, e-displacement 13.2%).
- **P2** 29.89 s / 4.9% pooled for neutral kernels, Dirac target regions and IL RHS (d-new 75.6%, c-new 61.6%, a-new 0.4%, e-il 0.5%).
- **P6** 1.40 s / 0.2% pooled for stationary band LU and backsolves (d-new 5.9%).

The P3 and P4 ceilings differ by 0.66 s across the pooled workload.

Coverage minimum 98.16%, all ≥95%. Maximum absolute paired wall shift 13.80%, outside 5% in a-new, b-new, c-old, c-new. Peak RSS 2.390 GiB. Swapouts 0.
Knot-lane artifact writes overlapped base a-new, base b-new, base c-old, base c-new. The shared build lock was held during base e-displacement, timed e-displacement. Host PID enumeration was unavailable under sandboxing. Per-run UTC and artifact changes are in the evidence.
Both rotating new-set reference comparators and both Dirac test configurations passed. The neutral runs each completed one factorization at the frozen axis. Archived MPA1 root counts are checked against the study.
Repeat-run variance, proposal speedups and full neutral shooting/enrichment were unmeasured. Regeneration from saved logs was checked. [Phase data](trial_cost_profile.tsv), [evidence](trial_cost_profile_evidence.tar.zst), [MD5](trial_cost_profile_evidence.tar.zst.md5).
