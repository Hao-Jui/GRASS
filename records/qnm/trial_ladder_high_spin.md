# MPA1 displacement trial ladder at χ = 0.55

[M] GRASS `3177136`, MPA1_SR, 801 × 41 v3 equilibrium and 801 × 8 QNM grid. All three donor hashes matched. The archived (5,2) and (8,3) Müller anchors reproduced all printed Re and Im digits.
[M] Twelve sets, one fixed-seed solve and one production band survey per set. The Bernstein ellipse covered Re [2.25, 2.36] and Im [−0.05, 0.02]. The survey reported one root inside the rectangle per set and one overhang. [Survey body](../../src/qnm/qnm_mode_mod.f90#L1872)
[M] Each fixed-seed root matched an in-window survey root. All 13 survey roots passed the direct certificate. Maximum relative step 4.99e−11, reduced residual 2.74e−15 and direct-to-survey distance 7.01e−13. [Direct solver](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1511)

[M] F ladder in code units. A dash marks a set that returned only ℓ=2 inside the rectangle.

| j | Re F, k=2 | TT × 10⁴, k=2 | Re F, k=3 | TT × 10⁴, k=3 |
|---:|---:|---:|---:|---:|
| 5 | 2.3064836005 | 1.58036752 | 2.3064703594 | 1.58032757 |
| 6 | 2.3064619891 | 1.58039805 | 2.3064402857 | 1.58019002 |
| 7 | 2.3064597100 | 1.58037588 | 2.3064443374 | 1.57950860 |
| 8 | 2.3064632010 | 1.58017610 | 2.3065059752 | 1.57636730 |
| 10 | — | — | — | — |
| 12 | — | — | — | — |

[M] Across the eight F measurements, relative Re spread 2.85e−5 and relative TT spread 0.256%. The k=3 step from j=7 to j=8 increased Re by 6.16e−5 and decreased TT by 3.14e−7.
[M] The in-window ℓ=2-led roots at (10,2), (10,3), (12,2), (12,3) were 2.306641329−2.001e−4i, 2.309444316−5.081e−3i, 2.304896866+2.995e−3i, and 2.308732824+7.626e−4i.
[M] The (10,3) overhang at 2.240604064+2.852e−3i was ℓ=2-led and had three equatorial nodes. Its direct certificate is in the TSV.

[D] **C applies to the returned roots.** At (7,3) and (8,3) the survey returned F alone, with Im +1.238e−4 and −7.984e−6 and Im–TT errors 21.63% and 105.06%. All eight sets with an F root returned zero partners, leaving A and B without a qualifying case.
[D] The two C surveys reported zero incomplete windows and 611 and 702 model-polish refusals. The direct certificates establish the reported poles. The root count in the rectangle remains unverified, so C gives a conditional grid/formulation diagnosis.

[M] Ladder jobs took 622.8 s wall and 620.8 s CPU, with 3.213 GiB peak RSS and zero swapouts. Reused the archived driver and the production survey, direct solve and TT routines.

[Root TSV](trial_ladder_high_spin.tsv) · [Replay and logs](trial_ladder_high_spin_evidence.tar.zst) · [MD5](trial_ladder_high_spin_evidence.md5)
