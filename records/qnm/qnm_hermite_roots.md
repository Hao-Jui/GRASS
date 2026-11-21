# Confluent Hermite QNM survey

2026-11-21. Turn 6 rebased detached `2327e94` onto `35e0414` without
conflicts. The neutral changes since `3d3d6b3` are outside the QNM paths.
Scratch exports used the CI panel, GNU Fortran 15.2 Release, Accelerate
and FFTW. The suite lock serialized runs. Raw evidence and commands are
in `/tmp/grass-hermite-complete.07wY4Z`.

## Step 0. Discriminate the recorded misses

`bash locked-run.sh replay-sphere 2.9 bash replay/run.sh sphere` and the
same command for `rotating` replayed `2327e94` with nine training points
each. The probe branches ran before any certificates. H2 and H1 shared
each replay's nine metric LUs. Model evaluation and seeded Muller added
zero metric LUs. The snapshots are `replay/{sphere,rotating}.training`.
Both runs exited 0 with zero swapouts. Peak RSS was 2.48 GiB.

| Case | Native frequency | H2 \(\lvert\mu\rvert\) | H2 relative model-root gap | H1 \(\lvert\mu\rvert\) | H1 relative model-root gap | Verdict |
|---|---:|---:|---:|---:|---:|---|
| SLy | 3.512256538 − 0.039543710i | 1.248e-4 | 4.294e-5 | 6.895e-4 | 2.362e-4 | Finder |
| Axis 0.80 | 0.481642464 − 9.036e-10i | 4.387e-6 | 9.970e-6 | 5.438e-5 | 1.236e-4 | Finder |
| Axis 0.80 | 0.568711150 − 3.016e-7i | 6.307e-6 | 1.011e-5 | 2.286e-5 | 3.665e-5 | Finder |
| Axis 0.80 | 0.599844964 − 2.674e-6i | 3.513e-6 | 7.160e-6 | 4.232e-5 | 8.624e-5 | Finder |
| Axis 0.80 | 0.627645801 − 5.215e-7i | 1.422e-6 | 1.967e-6 | 1.961e-5 | 2.712e-5 | Finder |
| Axis 0.80 | 0.748387888 + 1.749e-7i | 2.846e-6 | 2.663e-6 | 4.343e-5 | 4.062e-5 | Finder |
| Axis 0.80 | 0.779290589 − 1.427e-7i | 1.816e-5 | 1.511e-5 | 1.133e-4 | 9.428e-5 | Finder |
| Axis 0.80 | 0.815903472 + 4.033e-8i | 1.325e-5 | 1.024e-5 | 1.473e-4 | 1.138e-4 | Finder |
| Axis 0.80 | 1.324294625 − 1.540e-10i | 1.717e-6 | 4.917e-7 | 1.433e-5 | 4.103e-6 | Finder |

Muller returned status 0 in both models at each miss. For the other SLy
pair member, the H2/H1 relative gaps were 3.568e-5 / 1.822e-4 and the
residuals at the native root were 1.172e-4 / 6.044e-4. Both fits already
contained both pair members. The rotating model roots remained separate
from neighbouring roots under Muller; their gaps were at most 1.511e-5
in H2. The rotating fit error still matters for certification cost.

## Changes

The determinant of the confluent numerator is obtained from the Schur
complement of Jordan chains of length three (H2) and two (H1). The
displacement split adds its exact quadratic to the residues and an
affine tail. IL takes candidates from a full-pencil fit on the same
jets and polishes on its split model. Rule 4 applies the existing
finite-frequency window ellipses before polishing. LAPACK computes
eigenvalues only.

The Hermite branch allows four passes, including the initial fit. Each
fit retains an off-support datum and caps the support at 16. Checked
certificate evaluations add their jets with the same metric LU. Guard
or certificate discrepancies allow up to two extra samples per window.
Exhausted windows are marked incomplete. A refused fit retries the
callback-free rational stage and its existing window rules. Confirmed
imaginary-ray displacement results replay the native survey.

The estimated QZ order is `(p*m+1)*n`, for multiplicity `p`, support `m`
and trial dimension `n`. The full assembly uses dense BLAS and the
existing finite-node, scalar-denominator and locality checks. An
independent algebra review checked the Jordan signs and quadratic tail.
The dispatcher-side identity is `wolfram/run_qnm_hermite_spectrum.sh`,
which uses the suite lock and Formosa's RSS watchdog.

## First execution and diagnosis

The initial candidate returned 6/0/0 and 32/0/0 through native retry on
SLy and axis 0.80, at 62 and 179 metric LUs and 55.104344 and 218.108815 s.
SLy refused before certification. Replay of the saved jets ruled out a
training refusal (H2 gap `1.189712e-6`) and reproduced a QZ nonconvergence
(`INFO=218`; shifted QZ `225`). At a regular shift the ordinary matrix
`(A-shift*B)^(-1)*B` has the same reciprocal eigenvalues. The saved-data
check then returned status 0 for both H2 and H1 with zero metric LUs
(`logs/diagnose-regular.out`). On axis 0.80 the initial spectrum solved.
The first all-certificate refit refused at gap `1.447834e-5`, condition
`2.687648e13`. The closest-node reciprocal powers dominate the derivative
rows. The revised pass starts with one certificate per occupied window
and scales groups at added nodes by their nearest support separation.
The held-out threshold is unchanged.

## Same-build native references

LU split is sample / certification / fallback / floor (ray LUs shown
separately). Wall split is setup / sampling / certification in seconds.

| Case | Native roots | Native LUs | Wall split | Survey wall |
|---|---:|---:|---:|---:|
| SLy | 6 | 43/10/0/0 | 4.754/30.708/10.684 | 46.204 |
| Axis 0.80 | 32 | 49/54/0/0 | 4.824/37.767/58.954 | 103.074 |
| Unstable | 7 | 33/14/0/0 + 14 ray | see `logs/base-unstable.out` | 53.178 |
| IL A | 11 | 33/21/0/0 | see `logs/base-il.out` | 63.639 |
| IL B | 15 | 43/24/0/0 | same log | 78.503 |
| IL C | 12 | 41/20/0/0 | same log | 67.645 |
| IL D | 17 | 43/23/0/0 | same log | 76.798 |

The shifted solve recovered both initial SLy proposals; the saved-data
trace excludes ellipse admission or model polishing as the loss point
(`logs/diagnose-sphere-pair.out`). The first refit version returned
5/1/0 at 26 LUs and 33.854 s. It certified only one proposal per window
on pass one, so both models could drop the second proposal before its
check. The rotating case returned 32/0/0 at 58 LUs and 139.670 s, with
one incomplete window `[0.3,1.7045669924578564]`. Its full spectrum
solves took 45.287 s including the ordinary-eigenvalue retry, 58.8
native 0.77-s sample-LU equivalents. Its H2 training residual was
`6.092301e-11`, condition `7.550211e11`, and checked S gap `1.756791e-5`.
`711180f` retains deferred and refused proposals through refits and
uses each distinct unmatched guard point for enrichment.

The unstable replay returned 7/0/0 and zero incomplete windows. All
seven frequencies and both node counts matched bitwise (maximum
certified estimate `6.878e-11`). The native replay took 61 LUs and
52.130 s, preceded by the initial Hermite/ray check at 35 LUs and
37.812 s. The original reference took 61 LUs and 53.178 s.

## Code search and reuse

`rg -n 'barycentric_spectrum|model_roots|polish_all|polish\(' src tests`
identified the native barycentric reduction and its ellipse and polish
callers. `barycentric_spectrum` retains the native reduction and extends
it with `confluent_spectrum` for the repeated poles and affine tail.
`model_roots` and `polish_all` reuse the native admission and Muller.

`rg -n 'hermite_band|scan_hermite_model|roots_match|aaa_fit|confluent_loewner_rows' src tests`
identified the prior split fit and scan in `d264be7:src/qnm/qnm_mode_mod.f90`
lines 1099 and 1165. `solve_hermite_models` and `fit_hermite` reuse that
construction on the widened node type. `enumerate_hermite_model` replaces
the mesh seeds with linearized zeros. `match_hermite_roots` extends
`roots_match`'s whole-set check to one-to-one, per-proposal matches.
`aaa_fit` and `confluent_loewner_rows` retain the shared Loewner SVD.

`rg -n 'survey_qnm_band|sample_survey_pencil|evaluate_.*_survey_split' src tests`
found the shared cache, both potential entry points and the displacement
entry point. The cache obtains extra jets on the checked solve and uses
the existing certifier. `evaluate_displacement_survey_split`,
`evaluate_potential_survey_split` and the test's `known_split` extend
that callback. `survey_displacement_background` retains the native ray
criterion and replays the native caller if it detects imaginary roots.

`rg -n 'SURVEY_SPECTRUM|check_displacement_split' tests/qnm`
found the native arrowhead comparison in `test_qnm_band_survey.f90`
(near line 268). `check_confluent_spectrum` adds a manufactured two-root
H1/H2 check with quadratic D. `check_displacement_split` exercises a
split-model comparison and callback-free refusal.

## Retained-proposal displacement gates

| Case | Found / missed / extra | Incomplete | Max gap / certified estimate | Hermite LUs | Hermite wall phases, total s |
|---|---:|---:|---:|---:|---:|
| SLy | 6/0/0 | 0 | 7.322e-11 / 1.586e-11 | 9/15/0/5 | 4.677/9.087/20.211, 37.972 |
| Axis 0.80 | 32/0/0 | 0 | 9.903e-11 / 9.019e-11 | 9/49/0/0 | 4.804/11.086/74.398, 107.110 |

Both node counts matched. SLy includes `3.512256538403114−0.039543710276585i`
and `3.550732085490033+0.020627949668047i`. Nominal incomplete windows
cleared in two passes for both cases. Rotating H2 condition was
`1.414594e13`, training gap `8.203265e-12`, checked S gap `1.756791e-5`.
SLy QZ per scan was 0.024/0.012/0.153/0.072 s (total 0.261 s, 0.34 sample-LU
equivalents). Axis 0.80 was 1.680/0.530/8.154/2.344 s (total 12.707 s,
16.50 equivalents at 0.77 s per native sample LU). These times exclude
ordinary-eigenvalue recovery, which is included in the survey wall.
SLy saves 8.232 s, axis 0.80 adds 4.036 s, and the combined wall saves
4.196 s. Removing QZ alone would save 8.672 s on axis 0.80; QZ exceeds
one quarter of that amount.

K=3 on SLy refused at a training gap of 0.477602. The callback-free route
returned the six native roots and both node counts bitwise with zero
incomplete windows, 56 LUs and 48.566 s including the three refused samples.

## IL gates and cost

Full-S proposal and split-model polish passed the four bands without
native retry or incomplete windows. Counts are cumulative raw proposals
from primary and guard scans, with multiplicities across passes.

| Band | Found / missed / extra | Max relative gap | Native → model LUs | Native → model wall s | Near D poles / polish / certificate refusals |
|---|---:|---:|---:|---:|---:|
| A | 11/0/0 | 8.603e-11 | 33/21/0/0 → 9/18/0/0 | 63.639 → 49.055 | 0/90/0 |
| B | 15/0/0 | 9.999e-11 | 43/24/0/0 → 9/23/0/0 | 78.503 → 57.993 | 4/54/0 |
| C | 12/0/0 | 9.038e-11 | 41/20/0/0 → 9/19/0/0 | 67.645 → 47.631 | 4/72/0 |
| D | 17/0/0 | 9.318e-11 | 43/23/0/0 → 9/26/0/0 | 76.798 → 62.912 | 8/72/0 |

Every retained root passed the unchanged `1e-10` certificate with both
node counts matching native. The largest estimate was `7.346e-11`.
The full-S polish and legacy IL alternatives were unnecessary.

## Withheld proposals and targeted tests

The scratch attack removed only the first-pass H2 proposal. H1 flagged SLy
window 3 and axis 0.80 window 7 before enrichment, and each returned all
native roots with both node counts and no incomplete windows. The removed
roots were `3.512293610−0.039689917i` and `9.347417516+0.000000863i`.
SLy used 28 LUs and 35.642 s, rotating 65 LUs and 144.237 s. Relative gaps
were `7.322e-11` and `1.065e-10`; maximum estimates `1.586e-11` and `8.294e-11`.

The peak measured process RSS was 3.870 GiB. The macOS cumulative swapout
counter was 164360 throughout the measured jobs.

Targeted CTests passed 6/6 in 153.60 s (`logs/final-ctest.out`). H1/H2
manufactured close-pair gaps were `1.629e-15` and `3.271e-16`. The dispatcher
passed the Wolfram identity in its canonical script. The sampled and displacement root rows
matched their prior prints. The IL sentinel's maximum relative root gap
was `3.696e-15`. The only count re-pin is `SURVEY_DISPLACEMENT_SPLIT 2`,
`0 3 1` → `0 10 1`; `PQNM_SURVEY_COST` stays `9 4 0 13 0`.
