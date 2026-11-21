<!-- Dispatcher header, 2026-11-21. Diagnosis by measurement (Codex sol high, brief
~/.celephais/briefs/brief_il_rotating_im_gap_sol_20261121.md), scratch exports OLD 86a47a3 / NEW 214a538, no
tracked edit, no fix. Relative links (logs/, *.sh) pointed into session scratch and are not preserved. -->

# Rotating IL damping-gap diagnosis
2026-11-21. `git rev-parse HEAD` on `dev` gave `4098e39f5d8a4906146bd9a4dc49beb34a7c933f` at dispatch and `444b9521105a1ef805c7dd344e5bcfd798e68052` at the post-run checkout check. Other work advanced `dev` during the runs. Scratch exports OLD `86a47a3`, NEW `214a538`.
N1_K100, central energy `2e15 g cm⁻³`, MDIV 21, m = +2, trials (8,1). D1/D2 used pointwise search and certification at step tolerance `1e-12`. Pairs below are Re and Im in code units.

| Rule | Re / Im relative CI gaps vs fresh anchor | Signed 201×6 minus 401×8 (Re, Im) |
|---|---|---|
| OLD | 3.56713e-4 / 3.61073e-4 | −5.05564e-4, +1.24812e-7 |
| NEW | 3.19014e-4 / 8.38924e-4 | −4.52134e-4, +2.90024e-7 |

`bash known.sh` reproduced both gaps before the ladder. The 201×6 reproduction used CI's form search and `1e-10` step tolerance. The fresh anchors are D1's 401×8 rows. The fixed-donor source swap accounts for the entire `+1.65212e-7` increase in signed Im gap. The radial ladder supports C2.
Richardson uses `p = log₂((w201−w401)/(w401−w801))` by component at eight rays and `L = w801−(w401−w801)/(2^p−1)`. † denotes a forced p=2 diagnostic on the 401–801 pair where no positive real fitted order exists. Corrections show extrapolation scale. Three grids give no independent fit-error estimate.

## D1. Rotating, axis 0.99

| Rule | Observed p (Re, Im) | 8-ray extrapolates (Re, Im) | Magnitude of 801 correction (Re, Im) |
|---|---|---|---|
| OLD | sign reversal, -0.322 | 1.4172739040393 †, 3.454670984320e-4 † | 2.250e-6, 5.065e-8 |
| NEW | sign reversal, 0.623 | 1.4172728462623 †, 3.451771039587e-4 | 3.940e-6, 3.455e-7 |

| Rule | SDIV × rays | Re ω, Im ω | Abs. distance to own estimate | Abs. distance to other estimate |
|---|---|---|---|---|
| OLD | 201×6 | 1.4167773413677, 3.457944910893e-4 | 4.966e-4, 3.274e-7 | 4.955e-4, 6.174e-7 |
| OLD | 401×6 | 1.4172831056958, 3.456715067801e-4 | 9.202e-6, 2.044e-7 | 1.026e-5, 4.944e-7 |
| OLD | 201×8 | 1.4167770033575, 3.457912515541e-4 | 4.969e-4, 3.242e-7 | 4.958e-4, 6.141e-7 |
| OLD | 401×8 | 1.4172829050075, 3.456696790107e-4 | 9.001e-6, 2.026e-7 | 1.006e-5, 4.926e-7 |
| OLD | 801×8 | 1.4172761542813, 3.455177435767e-4 | 2.250e-6, 5.065e-8 | 3.308e-6, 3.406e-7 |
| NEW | 201×6 | 1.4168364706292, 3.459993372478e-4 | 4.364e-4, 8.222e-7 | 4.374e-4, 5.322e-7 |
| NEW | 401×6 | 1.4172887938413, 3.457111356580e-4 | 1.595e-5, 5.340e-7 | 1.489e-5, 2.440e-7 |
| NEW | 201×8 | 1.4168362453048, 3.459968612240e-4 | 4.366e-4, 8.198e-7 | 4.377e-4, 5.298e-7 |
| NEW | 401×8 | 1.4172886048919, 3.457093132886e-4 | 1.576e-5, 5.322e-7 | 1.470e-5, 2.422e-7 |
| NEW | 801×8 | 1.4172767859197, 3.455226291316e-4 | 3.940e-6, 3.455e-7 | 2.882e-6, 5.553e-8 |

At eight rays, signed 201 minus 401 (Re, Im) is `(−5.05902e-4, +1.21573e-7)` OLD and `(−4.52360e-4, +2.87548e-7)` NEW. At six rays the pairs are `(−5.05764e-4, +1.22984e-7)` and `(−4.52323e-4, +2.88202e-7)`. Signed six minus eight at 201 is `(+3.38010e-7, +3.23954e-9)` OLD and `(+2.25324e-7, +2.47602e-9)` NEW. At 401 it is `(+2.00688e-7, +1.82777e-9)` and `(+1.88949e-7, +1.82237e-9)`.
At eight rays, NEW minus OLD Im shrinks `2.05610e-7 → 3.96343e-8 → 4.88555e-9`. Fitting the matched-rule differences gives p `(3.401, 2.256)`, extrapolates `(+1.01721e-7, −4.31588e-9)` and 801 corrections `(5.29917e-7, 9.20144e-9)`, compatible with a common limit. From 201×6 to each rule's 801×8 value, absolute Im moves `2.76748e-7` OLD and `4.76708e-7` NEW. The rotating ladders do not establish asymptotic pointwise accuracy. Across D1/D2 all 20 roots had status 0, zero radial nodes, final steps ≤`9.662e-13` and reduced residuals ≤`2.554e-16`.

## D2. Spherical, zero spin

| Rule | Observed p (Re, Im) | 8-ray extrapolates (Re, Im) | Magnitude of 801 correction (Re, Im) |
|---|---|---|---|
| OLD | 2.013, 1.952 | 1.6614326212409, 8.193768693098e-4 | 1.720e-5, 1.890e-7 |
| NEW | 2.010, 1.968 | 1.6614325805657, 8.193785796976e-4 | 1.723e-5, 1.882e-7 |

| Rule | SDIV × rays | Re ω, Im ω | Abs. distance to own estimate | Abs. distance to other estimate | Abs. distance to Wolfram |
|---|---|---|---|---|---|
| OLD | 201×6 | 1.6617129003082, 8.222057289753e-4 | 2.803e-4, 2.829e-6 | 2.803e-4, 2.827e-6 | 2.661e-4, 2.864e-6 |
| OLD | 401×6 | 1.6615020571037, 8.201080770037e-4 | 6.944e-5, 7.312e-7 | 6.948e-5, 7.295e-7 | 5.528e-5, 7.664e-7 |
| OLD | 201×8 | 1.6617129003081, 8.222057289738e-4 | 2.803e-4, 2.829e-6 | 2.803e-4, 2.827e-6 | 2.661e-4, 2.864e-6 |
| OLD | 401×8 | 1.6615020571036, 8.201080769975e-4 | 6.944e-5, 7.312e-7 | 6.948e-5, 7.295e-7 | 5.528e-5, 7.664e-7 |
| OLD | 801×8 | 1.6614498231642, 8.195658729176e-4 | 1.720e-5, 1.890e-7 | 1.724e-5, 1.873e-7 | 3.049e-6, 2.242e-7 |
| NEW | 201×6 | 1.6617120384892, 8.222600375966e-4 | 2.795e-4, 2.881e-6 | 2.794e-4, 2.883e-6 | 2.653e-4, 2.918e-6 |
| NEW | 401×6 | 1.6615019766348, 8.201149637567e-4 | 6.940e-5, 7.364e-7 | 6.936e-5, 7.381e-7 | 5.520e-5, 7.733e-7 |
| NEW | 201×8 | 1.6617120384892, 8.222600376010e-4 | 2.795e-4, 2.881e-6 | 2.794e-4, 2.883e-6 | 2.653e-4, 2.918e-6 |
| NEW | 401×8 | 1.6615019766348, 8.201149637542e-4 | 6.940e-5, 7.364e-7 | 6.936e-5, 7.381e-7 | 5.520e-5, 7.733e-7 |
| NEW | 801×8 | 1.6614498132652, 8.195667696684e-4 | 1.723e-5, 1.882e-7 | 1.719e-5, 1.899e-7 | 3.039e-6, 2.251e-7 |

OLD is closer in Im to the Wolfram reference at each grid. NEW is closer in Re at each grid. The fitted Im limits both agree with the reference at the scale of their 801 corrections. Relative Im offsets are `+4.30e-5` OLD and `+4.51e-5` NEW. The Wolfram comparator is the independent spherical Detweiler–Lindblom interior and outgoing Zerilli match on the analytic N1 barotrope. Its four contour/precision configurations move Im by `7.01e-15` absolute (`8.55e-12` relative), a stability measurement. See `records/qnm/fullgr_reference1d_4.md:93–116` and `fullgr_reference1d_evidence/roots.tsv:3–6`.

## D3. Fixed-donor density-source swap

At each rotating grid we replaced only the unphased `density_rhs` in the NEW setup with the OLD two-node rule and recertified the root pointwise at `1e-12`. The disposable harness calls the existing geometry and stress routines. It copies the OLD weight bodies verbatim, found with `git show 86a47a3:src/qnm/potential/potential_qnm_mod.f90 | rg -n 'subroutine surface_(cell|density)_weights'` (lines 1455 and 1478). No new mathematical functions.

| Grid | Legacy-source root (Re, Im) | Moment minus legacy source (Re, Im) | Legacy-source root minus OLD (Re, Im) |
|---|---|---|---|
| 201×6 | 1.4167773413677, 3.457944910914e-4 | +5.91293e-5, +2.04846e-7 | -5.77316e-15, +2.10433e-15 |
| 401×8 | 1.4172829050076, 3.456696790118e-4 | +5.69988e-6, +3.96343e-8 | +3.08642e-14, +1.11044e-15 |

The source change adds `+5.34294e-5, +1.65212e-7` to the signed 201×6 minus 401×8 gap. The legacy-source gap is `-5.05564e-4, +1.24812e-7` against OLD's `-5.05564e-4, +1.24812e-7`.

| Ray | 201×6 μ, cut, fraction | 401×8 μ, cut, fraction |
|---:|---|---|
| 1 | 0.125233, 100, 0.992057 | 0.095013, 200, 0.990856 |
| 2 | 0.367831, 100, 0.931578 | 0.281604, 200, 0.919745 |
| 3 | 0.587318, 100, 0.825977 | 0.458017, 200, 0.788016 |
| 4 | 0.769903, 100, 0.701706 | 0.617876, 200, 0.614950 |
| 5 | 0.904117, 100, 0.589333 | 0.755404, 200, 0.425546 |
| 6 | 0.981561, 100, 0.516039 | 0.865631, 200, 0.246774 |
| 7 | — | 0.944575, 200, 0.103747 |
| 8 | — | 0.989401, 200, 0.016420 |

Fraction is `(s_cut−s_i)/(s_{i+1}−s_i)` for enclosing cell i. Each cut node is last fluid. The next, dry node carries nonzero moment source on every ray. Nearest native node distances are `7.943e-3, 9.144e-3 h`. The unshifted rays do not cross under ±1e-5 h. IL has no frozen-surface override in setup (NEW `src/qnm/potential/potential_qnm_mod.f90:457–476`). A forced crossing was skipped under the fallback.

## D4. Root tolerance and adapters

| Grid | Step tol. | Form-search Re ω, Im ω | Form μ (Re, Im) | Pointwise μ (Re, Im) |
|---|---:|---|---|---|
| 201×6 | 1e-10 | 1.4168364706292, 3.459993372483e-4 | +1.53799e-14, -7.51227e-17 | -9.94151e-14, +8.02728e-14 |
| 201×6 | 1e-12 | 1.4168364706292, 3.459993372483e-4 | +1.53799e-14, -7.51227e-17 | -9.94151e-14, +8.02728e-14 |
| 401×8 | 1e-10 | 1.4172886048920, 3.457093132890e-4 | -1.31563e-12, +1.40608e-14 | +1.64081e-13, -1.30379e-14 |
| 401×8 | 1e-12 | 1.4172886048920, 3.457093132890e-4 | -1.31563e-12, +1.40608e-14 | +1.64081e-13, -1.30379e-14 |

Tight minus loose (Re, Im) is `(0, 0)` to printed precision at both grids. Tight form minus D1 pointwise is `-3.99680e-15, +4.28097e-16` and `+2.37588e-14, +4.16117e-16`. All eight certification statuses are 0 and reduced residuals ≤`1.825e-16`. The 401 form solves start from D1's pointwise anchor. The 201 form solves start from the CI spherical seed.

## D5. Independent spherical reference

`bash run-ot.sh` built OscillationTub `23ce16a3` in scratch after `make clean` for each run. Converted the generated GRASS N1 table with Γ₀ = Γ₁ = 2 and zero shear. Used the archived pressure-scaled TOV steps, `tov_tab(2e15,m,r,.true.)`, pure-fluid ℓ = 2 and ΔΓ = 0.
Baseline first reproduced geometrized M = `2.3984762681312826 km`, R = `11.964298441700711 km` and nodeless radial F = `942.9087728254724 Hz`. Refined M/R = `2.3984762681483991 / 11.964299074213095 km`.
Refinement halved the interior/TOV radial step cap `0.001 → 0.0005 km` (12,304 → 24,559 nodes) and tightened exterior integration tolerances `1e-5/1e-15 → 1e-6/1e-16`. The surface pressure remained `1e-16 km⁻²`. Both f-modes were nodeless.

| Reference | Frequency [Hz] | Damping time [ms] | Re ω | Im ω |
|---|---:|---:|---:|---:|
| Wolfram | 2160.241319288 | 149.396104359 | 1.6614467745537 | 8.193416326916e-4 |
| OscillationTub baseline | 2160.244911785 | 149.398837159 | 1.6614495375522 | 8.193266453173e-4 |
| OscillationTub refined | 2160.241528084 | 149.396238647 | 1.6614469351398 | 8.193408962126e-4 |

CI `t0 = sqrt(KAPPA)/C = 1.22406448063643e-4 s` (`tests/CI/para_panel.f90:174–182`). Converted using `Re ω = 2π f t0` and `Im ω = t0/τ` for positive decay. Refinement moved Re by `−2.60241e-6` and Im by `+1.42509e-8` (`1.74e-5` relative in Im). Refined OT minus Wolfram is `(+1.60586e-7, −7.36479e-10)`, relative `(+9.67e-8, −8.99e-7)`. Both D2 Im fits are slightly closer to Wolfram and agree with both references at the scale of the radial correction.

## C1–C6

| Candidate | Reading |
|---|---|
| C1. OLD cancellation and a better NEW limit | OLD's two-point gap underestimates its change to 801 by 2.22×. A distinct, more accurate NEW limit lacks support. The rotating rule difference shrinks with SDIV and both spherical Im limits agree with both 1D references at the extrapolation scale. |
| C2. Coarse radial density source | Supported. NEW 201 Im is 1.72× farther from its own 801 value. The Re gap shrinks while the Im gap grows. The fixed-donor swap recovers both OLD gaps and isolates the density-source deposition (NEW `src/qnm/potential/potential_qnm_mod.f90:461–476`). Taper and cut-cell effects were swapped together (`src/perturbation/perturbation_grid_mod.f90:193–235`). |
| C3. Angular sampling | Disfavoured. Six-to-eight-ray effects are ≤`3.24e-9` in Im and ≤`3.38e-7` in Re. All rays share the same cut index at a given grid, with different cut fractions. |
| C4. IL adapter defect | Form and pointwise roots agree to `4.29e-16` in Im, and both phase the dry-node source (`potential_qnm_mod.f90:611–623,1206–1230`). The archived pencil and derivative check also agrees (`records/qnm/qnm_surface_moments.md:135–142`). A common dry-endpoint discontinuity remains untested. A frozen-donor complex pencil evaluation on each side of one native-node crossing would distinguish it from smooth coarse-grid error. |
| C5. Root tolerance or anchor | Disfavoured at these seeds and grids. D4 gives identical printed roots at both tolerances and changes Im by ≤`4.29e-16` across search routes. |
| C6. Donor discretisation | OLD and NEW donor diagnostics agree to printed precision on all ten matched grids. Rotating donor M/M☉, Rₑ [km], spin [Hz] go from `1.63047454, 12.01590960, 222.387039` at 201 to `1.63056274, 12.01685666, 221.772087` at 801. Donor resolution may contribute to the shared radial error. Its share is unmeasured, and the change between surface rules is isolated at fixed donor. |

`bash run-grid.sh` added 18 roots to the two anchors from `bash known.sh`, completing D1/D2. `bash run-d34.sh` added two source-swapped and three form roots. D4 reused the NEW loose CI root and D1 pointwise roots. Raw data and timing are in `logs/*.log` alongside the scripts.
All solver/build jobs took the shared lock, with one job at a time, single-threaded solves and `/usr/bin/time -l`. Across 33 timed invocations, wall time spent running was 557.68 s and CPU time was 581.67 s. Peak process-tree RSS was 1.334 GiB (NEW rotating 801×8), within 10 GiB. Swapouts were flat during each timed job. The first OLD launch failed before any solve because the CTest output-directory fixture had not run. The reproduction used that fixture and then passed.
