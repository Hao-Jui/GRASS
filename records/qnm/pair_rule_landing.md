# Hermite pole-zero pair and fit stop landing

_2026-11-28 · Base `4063b25` · [Design](query_noise_design.md)_

**Status 2026-11-29: not landed.** Owner: "don't land the pair-rule". The commits below are no longer reachable. The pair-rule patch is in the evidence at `harvest/pair-rule-9be58fa.patch`, and the fit-stop patch at `harvest/fit-only.patch`. The fit stop has no ruling yet.

- Pair rule `9be58fa`, +163/−37, net +126 lines in `src/qnm/qnm_mode_mod.f90` (line numbers at that commit). `qnm_mode_mod.f90:1479` takes ε = machine epsilon / min positive finite cached certificate rcond, with the existing 128ε fallback before certificates. `qnm_mode_mod.f90:1586` and `qnm_mode_mod.f90:999` pass it through both Hermite orders and both shifts.
- `qnm_mode_mod.f90:2270` takes optional `eps` and retains the 128ε denominator filter. `qnm_mode_mod.f90:2345` reuses its pencil with unit scalar data to obtain denominator zeros. It drops exactly n_t finite eigenvalues inside the Rouché disk, with the starting pole inside. The strict count excludes empty, partial, boundary and overlapping groups at any ε, including the 128ε fallback. The radius includes the analytic second-order remainder and the noise bound over the disk.
- `qnm_mode_mod.f90:2532` adds only `pencil_parts`. Search `rg -n -i 'pencil_parts|hermite_matrix_value|barycentric.*(derivative|numerator)|zgetri|zgetrs' src tests wolfram` found `hermite_matrix_value` at `qnm_mode_mod.f90:2240`, which divides by d and supplies no slope. The scalar denominator and matrix numerator use the same confluent eigensolve.
- Fit stop `2fd5ae3`, +5/−4, net +1 line. `qnm_mode_mod.f90:1538,:1552` pass ε to both fits. `qnm_mode_mod.f90:1568` replaces 1e-13 with ε in `aaa_fit`.

**K1.** Same-probe base certificate estimate and complex |ω|, floor 1e-12 (O(1) for ambiguous scaling). Root and node counts match. Pair prints differed at all probes. Largest gap/allowance by row below. † Fit disp-mpa x3 survey 1 root 2 is a rounding-level miss at 1.06132× with certificate 4.2592e-13. Both parts pass.

| Row | Roots | Pair x1 / x3 / x7 | Fit x1 / x3 / x7 |
|---|---:|---|---|
| disp-ci | 35 | 0.0897 / 0.0895 / 0.0451 | 0.0897 / 0.0895 / 0.0451 |
| il-ci | 39 | 0.0396 / 0.0104 / 0.0182 | 0.0396 / 0.0104 / 0.0182 |
| disp-mpa | 41 | 0.0439 / 0.439 / 0.502 | 0.0439 / 1.0613† / 0.161 |
| il-mpa | 20 | 0.128 / 0.294 / 0.363 | 0.301 / 0.321 / 0.267 |

**K2.** Model queries at x1 / x3 / x7, with max−min in parentheses.

| Row | Base | Pair | Fit |
|---|---|---|---|
| disp-ci | 757/762/762 (5) | 756/756/761 (5) | 756/756/761 (5) |
| il-ci | 2478/2536/2824 (346) | 1819/2593/2507 (774) | 1133/1133/1132 (1) |
| disp-mpa | 3202/3374/3415 (213) | 1631/1635/1681 (50) | 1072/1070/1076 (6) |
| il-mpa | 938/1302/1719 (781) | 2394/1302/2030 (1092) | 574/575/575 (1) |

**K3.** Quiet x1 pairs. Each cell gives wall s / queries / true evaluations / peak RSS GiB for repetitions one and two. Suite lock held per row. All 24 runs reproduced their x1 probe certificate lines. Zero new swapouts.

| Row | Base | Pair | Fit |
|---|---|---|---|
| disp-ci | 18.34/757/85/0.465<br>18.54/757/85/0.465 | 18.50/756/85/0.465<br>18.35/756/85/0.465 | 18.56/756/85/0.465<br>18.67/756/85/0.465 |
| il-ci | 49.65/2478/57/0.808<br>49.15/2478/57/0.808 | 48.86/1819/57/0.808<br>48.70/1819/57/0.808 | 41.12/1133/57/0.664<br>40.80/1133/57/0.664 |
| disp-mpa | 85.90/3202/50/2.219<br>85.52/3202/50/2.219 | 84.20/1631/50/2.220<br>83.90/1631/50/2.219 | 76.64/1072/57/2.219<br>76.56/1072/57/2.220 |
| il-mpa | 90.14/938/29/2.351<br>92.14/938/29/2.351 | 93.93/2394/29/2.352<br>93.39/2394/29/2.352 | 86.51/574/29/2.348<br>86.91/574/29/2.348 |

**K4.** `ctest --preset release --parallel 2` on each commit passed 75/75 (265.16 s pair, 243.23 s fit). All reference pins passed as written. `test_displacement_survey_loewner`, `test_potential_qnm_survey`, `test_nonradial_block` and `test_nonradial_block_rotating` reach the Hermite bodies. `test_qnm_band_survey` also calls the spectrum directly without ε. `test_dirac_qnm_loose`, `test_dirac_qnm_unstable` and `test_dirac_qnm_spectrum` cover Dirac's independent path.

Callers are the displacement survey (`displacement_qnm_mod.f90:173`) and potential surveys (`potential_qnm_mod.f90:171,:238`) via `survey_qnm_band` → `sampled_qnm_roots` → `hermite_band`. The rational route uses the simple spectrum. Spherical displacement and potential are covered by the Loewner survey tests above.

Symbolic quadratic remainder and adversarial pair controls passed. Unchecked items include other BLAS and survey resolutions, use of the `zggev` fallback, production disk radii, an independent eigen-solver error estimate and a quad-precision root reference. The cause of the printed-bit drift was not isolated.

[Evidence and replay recipes](pair_rule_landing_evidence.tar.zst) · [MD5](pair_rule_landing_evidence.tar.zst.md5)

## Harvest review · 2026-11-29

**A. Land fit stop only.** Detached commit `0e604b8` on `4063b25` in `/tmp/GRASS-pair-harvest.hH72RB/fit-only-tree`, with its exact patch in the evidence. Keep the three `9be58fa` hunks starting at base lines 1483, 1493 and 1522, plus the two calls and the fit-body hunk of `2fd5ae3`. Only `qnm_mode_mod.f90` changes (+11/−5, net +6). The existing `aaa_fit` serves both Hermite fits. No new helper or option.

**K1–K3.** One-to-one roots with equal node counts at every same-probe comparison, using the allowance above. No rounding-level misses.
Other jobs interrupted timing and the final quiet slot was too short for the MPA pairs. Rows without a quiet ×1 pair use the independent ×1 root and query checks. Their wall times remain pending. The retained quiet pairs held the lock per row and agreed on prints, queries and true evaluations. Zero new swapouts.

| Row | Roots | Largest gap / allowance ×1/×3/×7 | Queries ×1/×3/×7 (spread) | True evaluations ×1/×3/×7 | Quiet ×1 seconds twice | Peak RSS GiB | Combined groups dropped ×1/×3/×7 |
|---|---:|---|---|---|---|---:|---|
| disp-ci | 35 | 0/0/0 | 757/762/762 (5) | 85/85/85 | 18.26/18.25 | 0.465 | 0/0/0 |
| il-ci | 39 | 0.007025/0.006794/0.006532 | 1133/1132/1133 (1) | 57/57/57 | 40.21/40.33 | 0.664 | 0/0/0 |
| disp-mpa | 41 | 0.05263/0.8415/0.6998 | 1073/1069/1075 (6) | 57/57/57 | pending | — | 0/0/0 |
| il-mpa | 20 | 0.1643/0.1937/0.1865 | 574/576/576 (2) | 29/29/29 | pending | — | 0/0/0 |

**Discriminator.** On one il-mpa ×1 trace, production vs the v5 shadow on the same fitted spectra gave found/dropped/kept by enumeration **0/0/0 : 0/0/0**, **0/0/0 : 0/0/0**, **33/0/33 : 33/2/31**, **26/0/26 : 26/0/26**. In enumeration 3 both prototype groups had all 52 members and their starting poles inside ρ₀ (2.80e-3 and 6.37e-5). The corrected radii 2.27e3 and 1.42 exceeded 2ρ₀, so the remainder check at `qnm_mode_mod.f90:2508–2520` retained them before the association and count checks. The trace matched base prints and 938 queries. It did not reproduce the uninstrumented pair binary's 2,394 queries. The archived binary's own baseline was 1,301 queries and its scale hook predates the current cached factor.
- V5 used a first-order disk and allowed outside members among the nearest n_t if their pencils passed an inverse-norm test. Production bounds the remainder and noise on the disk, requires the starting pole and exactly n_t unused finite eigenvalues strictly inside, and rejects boundary ties and overlaps. Production also checks finite Newton/slope data. V5 floors ε at 128u over all positive cached rconds. Production uses only checked positive finite rconds and applies 128u before the first certificate. V5 also used fixed 1e-13 when its fit-stop switch was off, global prototype switches and a different reciprocal evaluation for its group distances.
- `polish_all` at `qnm_mode_mod.f90:1131` starts Muller from each candidate and keeps the first successful duplicate. `hermite_band` at `qnm_mode_mod.f90:1390–1444` uses the surviving proposals for certificate seeds and subsequent training. Printed drift on the rational control confirms that the candidate filter cannot explain all observed drift.
- Combined state dropped zero groups at every survey row/probe. Its Loewner defect test found 13/12/12 (il-ci), 35/35/35 (disp-mpa) and 10/10/10 (il-mpa), all retained. Trace query counts differed from the earlier combined build by at most six. The original synthetic sweep used fixed 1e-13. With its noise stop enabled at δ=1e-12, five n=6 fits all reached support cap 16 at mean gap 2.85ε. The pair rule dropped 161 groups, cut in-window candidates per fit from 133 to 11, and kept all 30 planted roots.

**K4.** `ctest --preset release --parallel 2` on `0e604b8` passed 75/75 in 368.92 s. All reference pins passed as written. The previous three commits are intact.
- Pair removal saved no groups on the survey rows with the fit stop. On the Loewner rows, fit-only differs from the earlier combined build by at most one query at any probe. Reopen for a cap-limited survey that shows remaining pairs affecting candidates or queries. Other survey resolutions and BLAS backends were outside this check.
