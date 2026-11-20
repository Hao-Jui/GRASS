# Sampled matrix model of S(omega) (step B) — 2026-11-19, continuation of `qnm_block_assembly_smodel.md`

Same lane, worktree and base. Step-B tree = step-A commit + this step's commit. Rulings applied: acceptance 1-6,
Addendum 2 (near-onset rule = circle with Fourier-Taylor model; the diamond was never built), Addendum 3 (B10).

## Problem (8 lines)

Inputs: the projected pencil (S(omega), G) of the IL and displacement closures (new optional output `pencil` of
`evaluate_*_qnm`, absent = byte-identical), N=1 K=100, CI panels. Active path: `sampled_qnm_roots` samples S through the
closure, models S, takes the model's roots and certifies each by true evaluations. Fixed: closures, Gram matrices,
refusals, the Muller default. Varied: the root driver (Muller on mu vs sampled model). Measured: roots against Muller
from the same start (root shift |dw|/|w|), true evaluations, certification estimates, refusals. Reference: Muller roots
of the same build (Muller is byte-identical to step A, B8), the radial pencil for B9/B10.

## What was built (worktree line numbers, step-B commit)

- `sampled_qnm_report` (`src/qnm/qnm_mode_mod.f90:28-36`): evaluations, samples, degree, held-out error, Laurent
  ratio and bar, stopping rule met, model and map, half-degree roots, floor flags.
- `sampled_qnm_roots` (`qnm_mode_mod.f90:189-603`), one driver, three rules (header comment :170-188):
  - rule 1, seeded: Chebyshev model degree 4 on the radial segment seed (1 +- 1e-2), re-centred once on the model root
    nearest the seed if |Re t| or |Im t| > 1; one root; cost 5 (+5) samples + 1-3 certification evaluations;
  - rule 2, window [a, b], a > 0: degree 12, nested to 24 and 48; stop when the model roots inside the Bernstein
    ellipse rho = 1.1 keep their number and move < 1e-8 between degrees; cost 13/25/49 samples + certification;
  - rule 3, circle |lambda| = R: N = 16, nested to 32, 64 samples; direct DFT (no complex FFT body exists: cheb_mod's
    FFTW binding is the real DCT-I, `cheb_mod.f90:24-41`); Taylor coefficients c_k, k < N/2; Laurent test: refused
    (`NEUTRAL_DEGENERATE`) when max_{1<=m<N/2} |c_-m| > max(2 |c_N/2|, 1e-13) max_k |c_k| (Frobenius, scaled pencil) at
    any N; stop when the coefficients agree to 1e-10 between N/2 and N; truncation at the last |c_k| > 1e-13 max;
    model roots |lambda| < 0.9 R (safety factor 0.9);
  - model roots: `polynomial_pencil` (:627-647, one linearisation body, companion for monomials, colleague for
    Chebyshev, parameterised by the basis recurrence) of the diag(G)^-1/2 scaled model, zggev; polish by
    `muller_qnm_root` on the smallest eigenvalue of the model pencil (`smallest_qnm_eigenvalue`); G^-1 S never formed;
  - spurious model roots are removed by: the region filter, persistence across nested degrees (rule 2), polish
    failure, duplicates (1e-8), and certification (at most three true evaluations, Newton step from mu'_model by
    central difference on the model, accepted at tolerance 1e-10 or at the rounding floor with `stagnation` exactly as
    `muller_qnm_root:133-139`, flagged); a refused sample refuses the call with its status.
- `polynomial_matrix_value` (:607-622): Clenshaw / Horner for both bases (nearest `cheb_get_val_point`,
  `cheb_mod.f90:180-196`, real argument and real coefficients only).
- Reused: `chebyshev_lobatto_points`, `cheb_coeffs_dct1` (Re and Im separately), zggev, `smallest_qnm_eigenvalue`,
  `muller_qnm_root`.
- Closures: `evaluate_potential_qnm` / `evaluate_displacement_qnm` gain `pencil` (assigned right after the eigenvalue,
  `potential_qnm_mod.f90:298`, `displacement_qnm_mod.f90:333`); `solve_potential_qnm` / `solve_displacement_qnm` gain
  `sampled` (rule 1 from start(1); `iterations` = true evaluations, `last_step` = estimate; the last true evaluation is
  at the returned root, so the displacement diagnostics belong to it).
- Row `test_qnm_sampled_roots` (`tests/qnm/test_qnm_sampled_roots.f90`, `qnm_sampled_roots.nml`): 26 checks.

## Results (201x6 unless stated; root shift = |w_model - w_Muller|/|w_Muller|, Muller from the same start, same build)

### B1 known answers first — PASS; B5 wrong variant — PASS; B6 refusals — PASS; B8 byte identity — PASS

Row `test_qnm_sampled_roots` 26/26 (160 s, 0.22 GB): polynomial-pencil known answers (seeded 6, window 26, circle 34
evaluations, roots to 1e-12).

| case | Muller root, evaluations | model root, evaluations | shift (bar 1e-9) | estimate |
|---|---|---|---|---|
| IL l=2 f-mode, CI seed 1.695053 | 1.6617129003141 + 8.2220572862e-4 i, 7 | 1.6617129003089 + 8.2220572891e-4 i, 11 | 3.1e-12 | 2.5e-12 |
| displacement radial F, CI seed 0.6477178 | 0.72560166969509 - 4.07456066e-6 i, 7 | 0.72560166969561 - 4.07456086e-6 i, 11 | 7.7e-13 | 7.3e-13 |

The CI seeds are 2 % and 11 % from the roots: the model re-centres once (10 samples + 1 certification). Base-build
references: the CI rows print 1.6617129003042 + 8.22205729225e-4 i and 0.72560166969502 - 4.0745606349e-6 i (seed
digits differ; within 6e-12 of the row's Muller). B5: the incoming-phase model returns the conjugate root
1.6617129003089 - 8.222e-4 i, shift 9.9e-4 (bar > 1e-6). B6: window containing lambda = 0 (status 1, 0 evaluations),
window crossing a refused band (6, after 7), degree 1 (1, 0), non-finite sample (1, after 1), disk around the IL pole
at lambda = 0, R = 0.5, N = 4 (6, Laurent ratio 34 against bar 1.9e-3). B8: `test_potential_qnm` (both rows),
`test_displacement_qnm`, `test_m0_rotating_qnm` with the option off are byte-identical to the step-A outputs apart
from cpu-time fields.

### B2 seed-free band [1.2, 5.2] (IL) — FAIL as briefed (2 of 4); cause measured

49 samples (degree 48; the stopping rule was not met: the 4.858 root moved 1.1e-8 between 24 and 48), 57 true
evaluations, 92 s. Pins = Muller roots of this build from the degree-24 model roots.

| Muller root (pin) | certified model root | shift | degree-24 model root, gap to pin |
|---|---|---|---|
| 1.6617129002987 + 8.2220572961e-4 i (5 evaluations) | 1.6617129003085 + 8.2220573142e-4 i | 6.0e-12 | 2.2e-10 |
| 2.4863142080912 + 1.0106260758e-7 i (7) | not certified | — | 3.0e-10 |
| 3.5737830539236 + 1.9828272338e-4 i (6) | 3.5737830541609 + 1.9828271578e-4 i | 6.6e-11 | 1.0e-10 |
| 4.8578281179083 + 2.2825326683e-8 i (8) | not certified | — | 5.9e-9 |

Cause (two candidates tested: branch switching of the smallest eigenvalue; resolution of the true evaluation).
Probe of the true mu at 4.8578281 (offsets -1e-7, -5e-8, 0, +5e-8, +1e-7): -1.159e-6, -6.75e-7, +2.5e-7 (at the Muller
root), +6.7e-8, +1.462e-6; slope 9.8, isolation |mu2/mu1| 4e6-1e8 at every point, so no branch switch; the scatter of
about 5e-7 fixes the root only to 5e-8 absolute, 1e-8 relative. At 2.4863142: scatter 1.4e-8 over slope 9.2, i.e.
6e-10 relative. The certification estimates stall at those levels (1.2e-9, 4.6e-10, 9.4e-10; 1.6e-8, 1.6e-8,
6.2e-9), so a 1e-10 certification cannot accept them in three evaluations and the stagnation rule cannot either (its
window is below 1e-9). Muller's 1e-10 step criterion passes there although the root is not resolved to that level.
The row asserts what holds: every certified root is a pin within 1e-9, and the two roots resolved to 1e-10 are found
(`band_resolved` in the namelist); the briefed four-root bar needs a ruling.
Stopping at degree 24 (no extra evaluations): the same two certified roots would result (the degree-24 roots lie
within 2.2e-10 and 1.0e-10 of the pins; the other two hit the same floor), for about 25 samples + 10 certification
evaluations against 57.

### B3 rotating — 5 of 7 within 1e-9; two rejected at the rounding floor (no root returned)

Displacement closure, axis 0.80, 201x8, trials (5,3) = 45, near-neutral window e_c of `m0_rotating_qnm.md:163-166`
(background: sphere -> `rotation_solver` at r_ratio 0.80 at fixed e_c; seeds sqrt of the record's Re(w)^2); IL closure
axis 0.96, m = +-2, seeds the stage-5 401x8 roots.

| case | Muller root, evaluations | model evaluations | shift | estimate |
|---|---|---|---|---|
| 2.43367e15 | 0.14157686739870 - 1.847e-7 i, 6 | 6 | 5.7e-11 | 6.6e-12 |
| 2.43858e15 | 0.12696064008330 - 1.362e-7 i, 7 | 12 | 1.2e-10 | 6.9e-11 |
| 2.44350e15 | 0.11038574293383 - 8.81e-8 i, 6 | 13, rejected | — | 1.53e-10, 1.50e-10, 1.79e-10 |
| 2.44842e15 | 0.09082973184244 - 4.07e-8 i, 7 | 12 | 4.9e-11 | 7.3e-11 |
| 2.45333e15 | 0.06574224138818 + 5.83e-9 i, 10 | 13, rejected | — | (floor) |
| IL m = +2, axis 0.96 | 1.1434207232055 + 1.12119e-4 i, 5 | 8 | 1.5e-10 | 2.6e-11 |
| IL m = -2, axis 0.96 | 2.0705869847688 + 2.98687e-3 i, 5 | 6 | 6.2e-11 | 6.0e-11 |

The two rejections are the floor of the true evaluation at |w| ~ 0.1: mu = +-2.4e-12 around the root against a model
slope of 0.143 (true isolation 3.5e10-4.2e10), i.e. 1.7e-11 absolute, 1.5e-10 relative; the stagnation rule needs a
fourth evaluation to fire in that sequence (no stagnation was requested, as for Muller). Not an uncertified root.

### B4 hard cases — PASS on the only failure criterion (no uncertified root returned)

(a) Axis 0.80, e_c 2.0e15, 201x8, window [0.55, 0.66] (Re(w)^2 0.30-0.44): 49 samples, 61 evaluations, 144 s, held-out
error of the degree-24 model 5.6e-15. Model roots 0.56538, 0.59200 - 8.5e-6 i, 0.60224 + 2.6e-5 i, 0.60485 - 2.4e-5 i,
0.65644 + 1.0e-6 i; none certified: best estimates 3.8e-9 (0.65644), 3.6e-8 (0.59200), 4.7e-8 (0.60224), 9.1e-7
(0.60485, the record's F at 0.60484430 - 1.27e-5 i; true isolation only 1.8e3-5.3e3, two pencil eigenvalues close);
0.56538 failed the polish. Overlap with the axis-0.85 F root: not reported — the Muller continuation 1 -> 0.99 -> 0.97
-> 0.94 -> 0.90 -> 0.85 of the driver left the F branch at 0.90 (16 iterations, Re w 0.68225 against the record's
0.6622), so its reference is not F.
(b) IL m = -2 (prograde), axis 0.88: Muller 2.2889649219841 + 6.05849e-3 i (5 evaluations), model 7 evaluations,
shift 1.8e-11, margin 0.445. Window [0.9, 1.5] across the refused band: refused, status 6, after 1 evaluation.

### B7 one 401x8 root (A3 model, seed 5.5 % off) — PASS

Muller 0.064355614290780 + 4.4625e-9 i, 7 evaluations, 22.8 s; model 0.064355614299482 + 4.4625e-9 i, 11 evaluations
(re-centred), 35.6 s; shift 1.35e-10; peak 0.75 GB. For isolated seeded roots the model costs more than Muller
whenever the seed is outside +-1 % (two segments of 5 samples).

### B9 unstable side — circle rule REFUSED at every R tried (poles of S inside the disk); pair by rule 1

Circle rule (Addendum 2), N = 16 then 32, Laurent test as above:

| model | R | N | Laurent ratio | bar | outcome |
|---|---|---|---|---|---|
| nonrotating, e_c 2.61648e15 (1.01 x 2.590575e15), (8,0) | 0.319 (= 2 sqrt 0.025443) | 16 | 2.5e-6 | 5.7e-7 | refused |
| same | 0.200 | 32 | 4.9e-7 | 5.8e-8 | refused |
| axis 0.80, 201x8, (5,3), e_c 2.450867e15 (-0.3 %) | 0.154 | 16 | 3.6e-7 | 4.4e-8 | refused |
| e_c 2.465617e15 (+0.3 %) | 0.154 | 16 | 3.7e-7 | 4.1e-8 | refused |
| e_c 2.482825e15 (+1 %) | 0.281 | 16 | 1.6e-6 | 3.9e-7 | refused |
| same, 2R | 0.562 | 32 | 7.5e-6 | 6.5e-6 | refused at N = 32 (passed at 16) |

Coefficient profiles (disposable debug copy): |c_k| decays to 2e-8..3e-7 near k = N/2 and then rises toward k = N-1
(the c_-m) geometrically, ratio 0.78 (nonrotating, R 0.319), 0.5 (R 0.2), 0.7 (axis 0.80, R 0.154): S has singular
points at |lambda| ~ 0.1-0.25 with residues 1e-7..2.5e-6 of the largest coefficient, inside every disk that encloses
the pair (|lambda| = 0.152 nonrotating). Largest passing R: none among those tried; not searched below. Cross-check (c)
against zeros of det A: not built in production form; the Laurent profiles are the evidence. Held-out interior
evaluations and |S(R) - S(-R)|: not run (no disk passed).
Rule 1 instead (seed +-i sqrt|sigma^2|, Muller from the same start; Lorenz and TT ratios from `classify_qnm_root` at the
certified root):

| model | root | evaluations model / Muller | shift | w^2 | Lorenz, TT |
|---|---|---|---|---|---|
| nonrotating, decaying | 0.15153821403160 i | 11 / 6 | 1.0e-11 | -2.296383e-2 | 1.37e-2, 1.0e-11 |
| nonrotating, growing | -0.15153803192978 i | 11 / 6 | 4.5e-11 | -2.296378e-2 | 1.37e-2, 1.2e-11 |
| axis 0.80, -0.3 % (stable) | +-0.0793256660 | 8 / 9, 8 / 7 | 1.3e-10, 3.4e-10 | +6.2926e-3 | 1.63e-2, 0.149 |
| axis 0.80, +0.3 %, decaying | 0.074240892139 i | 6 / 7 | 8.4e-12 | -5.5117e-3 | 1.64e-2, 0.121 |
| axis 0.80, +0.3 %, growing | rejected at the floor (8 evaluations; Muller -0.0742406566 i) | — | — | — | — |
| axis 0.80, +1 %, decaying | 0.138901140542 i | 7 / 5 | 6.3e-11 | -1.92935e-2 | 1.65e-2, 8.4e-2 |
| axis 0.80, +1 %, growing | -0.138900553339 i | 6 / 6 | 9.4e-11 | -1.92934e-2 | 1.65e-2, 8.6e-2 |

Nonrotating bar (ruling 1): |w^2 - sigma_F^2| = 2.48e-3 against 2.3e-3 x 0.5259 = 1.21e-3: FAIL by 2.0x (relative
gap 9.7 %); Muller gives the same w^2, so the gap is the 201x6 closure against the radial pencil, not the driver.
Overlap with the stable-side F root (-0.3 %): 1.00000 for every certified unstable-side member at axis 0.80. w^2
against e_c at axis 0.80: +6.293e-3, -5.512e-3, -1.929e-2 at -0.3 %, +0.3 %, +1 %: one branch through zero, slope
-8.00e-16 per g/cm^3 between the first two (record: -8.0e-16), zero at 2.4587e15. The growing and decaying members differ
(|w| by 1.2e-6 nonrotating, 4.2e-6 at +1 %): the odd-in-lambda part of S. Standing verdict
(`m0_rotating_qnm.md:134-135`): the production closure's unstable-side roots carry Lorenz ratios 0.0137-0.0165, the
stable-side values, so these numbers contradict a loss of validity of the outgoing device on the unstable side for the
production closure (the verdict was drawn from a fixed-rotation wrong-variant root with Lorenz ratio 1.42).

### B10 overtone band [0.3, 11.6], nonrotating displacement, e_c 2.0e15, 201x6 — reported

Split rule: 12 equal segments of length <= 1 (rule 2 each), a segment that misses the stopping rule at degree 48 is
bisected, depth <= 2. Radial pencil (`solve_radial_qnm`, roughness <= 0.1, same background): sigma = 0.7246, 3.5741,
5.4475, 7.2008 below 11.6 (higher eigenvalues fail the roughness filter at 201).

| trials (nt, Gram condition) | samples / evaluations | wall, per evaluation | certified roots (xi^r sign changes, gap to pencil sigma) |
|---|---|---|---|
| (8,0) (9, 8.6e11) | 300 / 309 | 268 s, 0.867 s | 0.725602 (0, 1.4e-3), 3.573953 (1, 7.4e-5), 5.449425 (2, 3.6e-4), 7.206303 (3, 7.6e-4), 8.913269 (4, no pencil reference) |
| (10,0) (11, 9.1e14) | 300 / 310 | 257 s, 0.829 s | the first four within 7e-8 of (8,0); 8.913 not certified |

Every segment met the stopping rule at degree 24 (largest held-out error 2.3e-5 on [5.0, 5.95]); no pencil overtone
missed; no non-radial root (k_max = 0 has no l >= 2 family). Peak 0.21 GB. Phase split per evaluation at 201x6
(disposable instrumented copy, 6 evaluations, (8,0)): closure node work 0.160 s (19.7 %), assembly 0.347 s (42.8 %),
block LU 0.160 s (19.7 %), rcond 0.083 s (10.3 %), solve and residual 0.029 s (3.5 %), projection 0.032 s (4.0 %);
total 0.811 s ((16,0): 0.846 s). 1 min target: missed by 4.5x at 201x6 with the per-omega assembly.
(16,0) was tried first and stopped: its Gram matrix is singular to double precision (j_max 12 already 1.8e17), mu ~ 1e-31
everywhere, and certification steps had walked out of the window ("roots" near 0.88 from [1.24, 1.48]). Fixed in the
step-B commit: a certification step leaving 1e-3 |half| of the model root rejects it. The B1-B9 results above were
taken before that fix; it can only reject a root whose certification left its neighbourhood, none of theirs did.

### Resources step B [M] (single thread, one job at a time; disposable driver and debug copies in the lane scratch)

| job | wall | peak RSS |
|---|---|---|
| step-B rows (`test_qnm_sampled_roots` + 4 closure rows) | 274 s (row alone 162 s) | 0.23 GB |
| B3, B4b seeded pairs (201x8, 201x6) | 9-19 s per root | 0.39 / 0.22 GB |
| B4a (continuation + window, nt 45, degree 48 pencil 2160) | 240 s | 0.48 GB |
| B7 (401x8, Muller + model) | 59 s | 0.75 GB |
| B9 circles | 13-59 s each | 0.21-0.39 GB |
| B10 surveys | 268 s, 257 s | 0.21 GB |

### Not checked (step B)

The briefed B2 four-root bar (two roots unresolvable at 1e-10 by the true evaluation; ruling needed); B9 by the circle
rule (refused: interior singularities of S); the reason for the singularities of S at |lambda| ~ 0.1-0.25 (zeros of
det A?) and the 2.5e-3 gap of the 201x6 closure to the radial pencil near onset; B4a overlap (no valid axis-0.85 F
reference); IL closure at 401; m other than 0, 2; the Makefile route.
