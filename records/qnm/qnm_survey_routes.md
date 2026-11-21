# QNM survey selection and Loewner costs

2026-11-21. Detached `99b34d4` rebased onto panel schema `b312a18`
without conflicts. Both panel defaults are owner-controlled.

## Wolfram identity

The Fortran support equation has `[J−tI,+B]` with the chain forcing
in the last slot. Its inverse gives the high-to-low powers in the
columns occupied by reversed residues. Multiplying those chain rows
by −1 gives the old script's `[tI−J,−B]`. Its two-dimensional fixtures
made the determinant sign invisible. The correct factor for the
literal Fortran pencil is `prod_j (z_j−t)^(p*d)`. The residue indices and
affine tail match Fortran, including the `w1(D1+(t+z_j)D2)+w2 D2` terms.
Row scaling and the inverse spectral coordinate preserve finite zeros.

The v1 script passes symbolic `Sum` iterators into list indices and
into derivative orders. V2 builds finite terms with `Table` before
adding them and computes exact matrix jets entry by entry with integer
orders. It matches the Fortran chain signs and adds an odd-dimensional
scalar fixture to check the determinant sign. The dispatcher isolated
the remaining failure to the final comparison. The determinant ratio
simplified to 1, but `Cancel` did not combine the polynomial and rational
terms in their difference. The single tracked script uses `Together`.
The dispatcher ran it in 2.0 s with all five checks true. Changing the
quadratic tail to use `t - z_j` made all five checks false.

## Route selection

`rg -n -i '\b(survey_potential_band|survey_potential_background|survey_displacement_background|survey_qnm_band)\b' src tests wolfram`
enumerates the callers. `qnm_survey_route_mod.f90:11` gives the three
production wrappers one mapping and one output line per survey. The
nearest dispatch, `qnm_mode_mod.f90:1652`, previously used callback
presence alone. The wrapper sets `use_split` before entering the shared
numerics. A disabled split uses the callback-free context and native
rational/window logic.

- `potential_qnm_mod.f90:107,135` read the panel choice. The in-tree
  callers are the four calls in `test_potential_qnm.f90:344–364`.
  The two CI survey rows select the opposite routes in their namelists.
- `displacement_qnm_mod.f90:124` reads the panel choice. Production uses
  it through `analysis_mod.f90:362`. `test_quasiradial_block` reaches
  that call through model initialisation and selects Rational. The
  Loewner CI row calls the wrapper from `test_qnm_band_survey.f90:364`.
  `check_displacement_background` exercises production grid, root and
  node reporting. `check_displacement_split` already tests the engine
  directly and lacks the production panel dispatch and output path.
- The direct engine calls in `test_qnm_band_survey.f90` and
  `test_qnm_sampled_roots.f90:70,76` explicitly request their test route.
  Their namelists enable the split probes. Native calls omit the callback.

The production model analysis and both public IL wrappers follow the
panel default. Changing it switches the route echo, proposals, work
counters, wall time and potentially the last digits of certified roots.
The model report prints formatted frequencies, node counts, root counts
and survey status (`miscellaneous_mod.f90:225–252`). Every active survey
CTest selects its route independently of the default.

## IL known answers and stop

Scratch builds and logs are in `/tmp/grass-surrogate.wxDAdJ`.
The base is a `git archive 214a538` export with its CI panel copied to
`src/para_panel.f90`. Both builds use GNU Fortran 15.2, Release `-O3`,
`-march=native` and Accelerate. The IL fixture is the 201×6 spherical
`neutral_N1_K100` survey on [1.2,5.2]. `bash compare-known.sh
logs/knob-final.out` strips CTest prefixes and keeps `PQNM_SURVEY_ROOT`
and `COST` for Rational. `diff -u logs/expected-loewner.rows
logs/actual-loewner.rows` checks the extracted `BAND`, `TRIAL`, `COST`,
`FALLBACK`, `LOEWNER`, `ROOT` and `REFERENCE` rows against the Turn 6
final CTest log. Timing rows are excluded. Both surveys completed every
window and certified all four roots at `1e-10`.

| Route | Reference | Roots and nodes | Sample / certify / floor / total LUs | Byte comparison |
| --- | --- | --- | --- | --- |
| Rational | `214a538` | 4/4, same two node counts, max relative gap 7.89e-15 | 33 / 7 / 0 / 40 | Four root rows differ |
| Loewner | Turn 6 | 4/4, all fields identical | 9 / 4 / 0 / 13 | Pass |

Pencil probes distinguish native search changes from evaluation
changes. `bash diagnose/run-pencil.sh` found exact Gram and real pencil
entries at two real frequencies and at the complex F root. Imaginary
pencil entries changed in 324, 320 and 314 of 324 entries. Diagnostic
stage traces found identical metric rows, solutions, projection maps
and unphased stencil values. `bash diagnose/run-dumps.sh` exposes the
contraction at `214a538:src/qnm/potential/potential_qnm_mod.f90:1324`
and `potential_qnm_mod.f90:1490`. The old product feeds the metric term
first to `fcmla`. The newer assignment accumulates into the fluid term
and feeds the outgoing factor first. The imaginary cross products round
in opposite order.

1. Restoring the staged metric product for the no-derivative branch
   matched `214a538` at all three direct probes and on all four IL root
   rows, including estimates (`logs/knob-parity.out`). Loewner changed
   by up to 4.29e-15 relative with identical counts and nodes. Direct
   jets show that S, S′ and all Cowling outputs match, while S″ changes.
   The assembly shows scalar contractions replaced by vector complex
   multiplication in the mixed second-derivative projection.
2. Nesting the second-derivative projection inside the derivative
   branch to keep the native expression in a separate branch still
   changed both routes' pencils (`logs/knob-nested-phase.out`).

Both trial arithmetic changes were discarded. The wiring commit keeps
the Turn 6 evaluation body. The dispatcher accepted the Rational
roundoff gap of 7.89e-15 on 2026-11-21 with all nodes and LUs matched.

## Final targeted tests

`bash locked-run.sh knob-final 3.0 bash run-knob-final.sh` built the
staged source export and ran the targeted CTest batch once in 222.25 s.
All 13 rows passed including the two fixtures. The batch covered
displacement, m0 rotating, the two displacement survey routes, the
shared band and sampled-root surveys, surface moments, tensor grid,
block sweep, and the two IL survey routes. The sampled-root `SAMPLED_`
rows matched Turn 6 byte for byte. Zero reference lines were re-pinned.
Peak aggregate RSS for the build and test batch was 2,049,776 KiB.
System swapouts were 164360 before and after.

## Turn 7 survey cost

`bash locked-run.sh cost-build 3.0 bash build.sh` and
`bash run-cost.sh` at `/tmp/grass-qnm-cost.oQnE3u` built and ran the
legacy equilibrium fixtures against both routes in one Release build.
These comparisons use the Turn 6 equilibrium settings, including MDIV
21. The MDIV migration has its own record. All windows, including the
unstable star's real band and both native imaginary rays, completed.

`rg -n -i '\b(barycentric_spectrum|hermite_band|sample_survey_pencil|survey_displacement_background)\b' src tests`
located all callers. No public procedure was added. The displacement
wrapper now keeps the real-band result of `survey_qnm_band`. Its existing
callback-free ray loop already supplies the ray certificates. The
confluent branch of `barycentric_spectrum` reuses the shifted standard
solve formerly used after QZ failure. QZ is still available at a singular
shift or on an eigensolver error. Native barycentric enumeration is
unchanged. `hermite_band` and `sample_survey_pencil` carry the training
request independently of the split callback. A stable quadratic-split
proposal set with a matching guard can use pencil-only certificates.
The last pass also skips derivatives it cannot train on.

| Fixture | Matched/missed/extra | Max gap to Rational / Turn 6 | Largest estimate |
| --- | ---: | ---: | ---: |
| SLy_SRq | 6/0/0 | 7.320e-11 / 2.569e-12 | 1.588e-11 |
| N1_K100 axis 0.80 | 32/0/0 | 9.804e-11 / 6.640e-11 | 6.621e-11 |
| N1_K100 unstable | 7/0/0 | 8.919e-11 / 8.922e-11 | 8.920e-11 |

The two imaginary-ray roots of the unstable star have identical binary
frequencies and node counts in both routes. The five real-band
certificates come from Loewner. The Turn 6 wrapper's two survey calls
took 96 LUs and 89.94 s. The combined route now takes 35 LUs and
38.72 s.

Wall is the survey only. The LU order is sampling, certification,
fallback, floor, then imaginary-ray sampling. Ray wall is reported
separately from sampling wall in the driver logs.

| Fixture | Rational → Loewner LUs | Rational / Turn 6 / Loewner wall s |
| --- | ---: | ---: |
| SLy_SRq | 43/10/0/0/0 → 9/14/0/5/0 | 47.159 / 37.972 / 39.168 |
| Axis 0.80 | 49/55/0/0/0 → 9/49/0/0/0 | 106.989 / 107.110 / 84.520 |
| Unstable | 33/14/0/0/14 → 9/12/0/0/14 | 56.055 / 89.942 / 38.718 |

For SLy the setup/sampling/certification/floor wall was
4.876/31.207/11.022/0.000 s Rational and 5.056/10.745/19.497/3.655 s
Loewner. For axis 0.80 it was 5.103/38.656/61.692/0.000 and
5.128/11.322/63.162/0.000 s.

The first spectrum variant passed all seven cases.
SLy took 0.019/0.008/0.087/0.031 s per scan, total 0.145 s. Axis
0.80 took 0.410/0.163/2.013/0.742 s, total 3.328 s or 4.32 LUs at
0.77 s/LU. Turn 6's reported QZ wall was 12.707 s or 16.50 such
LUs. The new timer includes shifted-system copies and factorization and any QZ
retry after the shift. The scan wall is 14.8% of the measured
22.469 s gain against Rational on axis 0.80.

| IL band | Matched/missed/extra | Max gap Rational / Turn 6 | Largest estimate | Sampling/cert/floor LUs Rational → Loewner | Wall s Rational / Turn 6 / Loewner | Near poles / polish / cert refusals |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sphere | 11/0/0 | 8.603e-11 / 0 | 8.926e-12 | 33/21/0 → 9/18/0 | 67.150 / 49.055 / 50.885 | 0/90/0 |
| Axis 0.88 direct | 15/0/0 | 9.987e-11 / 7.338e-11 | 7.271e-11 | 43/24/0 → 9/24/0 | 82.794 / 57.993 / 63.985 | 4/54/0 |
| Axis 0.88 reflected | 12/0/0 | 9.038e-11 / 8.212e-12 | 7.343e-11 | 41/20/0 → 9/19/0 | 69.174 / 47.631 / 49.653 | 4/135/0 |
| Axis 0.80 direct | 17/0/0 | 9.353e-11 / 2.829e-11 | 4.422e-11 | 43/23/0 → 9/27/0 | 81.496 / 62.912 / 65.302 | 8/55/0 |

IL Rational sampling includes one native window fallback in each
rotating band. The IL work tally groups its LUs with other sampling.
Loewner had no window fallback. Both node counts matched in every
comparison. Every root passed the `1e-10` certificate. Loewner was faster
than Rational in all seven measured cases. The spectrum reuse and
selective-refit alternatives were unnecessary.

The axis 0.80 attribution overlays (`bash run-attribution.sh`, then
one locked run each) reproduced the corresponding root bits. Checked
derivative wall fell 21.191 → 6.887 s, including 98 → 32 backsolves at
9.995 → 3.257 s. Certification wall fell 74.584 → 59.769 s. Checked
cache work was 1.98 → 0.94 ms. The refit, including its spectra, is
outside certification and fell 13.799 → 3.758 s. No QZ recovery ran.

The guard detected withheld SLy and axis 0.80 proposals in windows 3
and 7. Both were recovered with 6/0/0 and 32/0/0, zero incomplete
windows and estimates up to 1.588e-11 and 9.410e-11. The K=3 fit
refused at 0.477602 and returned all six Rational root words and
node counts, with 56 LUs and 50.392 s.

Eight targeted CTests passed in 176.21 s. H1/H2 Fortran gaps were 2.281e-15/9.774e-16. Sampled sentinels matched byte for byte. No re-pins. Peak RSS was 3.637 GiB. System swapouts stayed at 164360.
