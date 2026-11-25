# Two-solve root certification with the harmonic-block preconditioner (first experiment)

Worktree `~/ptmp/GRASS.wt/neon_fastest` at `a0908a1` (library rebuilt at HEAD; only `rotation_solver_mod` recompiled), 2026-11-25, one thread, Apple M4 Max, gfortran 15.2, Accelerate. Brief `~/.celephais/briefs/brief_two_solve_certification_opus_20261125.md`. Scratch program `build-test/neon_fastest/falsifier_f1_f3.f90` (extended), logs beside it; per-root table `records/qnm/two_solve_certification.tsv`.

**Label: case (b) IL passes B1-B3; case (a) displacement ACCURACY-FAILS and B2-FAILS.** The case (a) misses reproduce with a dense LU and sit at the evaluation floor of the displacement pencil (below).

## Setup as run
- Star: MPA1_SR (copied from `~/ptmp/GRASS/eos/MPA1_SR.dat`, md5 3f4045ae10275f3d3e6e3c17954d6672), e_c = 1.0e15 g/cm^3 fixed, SDIV 401, MDIV 41, tolerance 1e-12, cold solve to axis 0.80: 56 equilibrium iterations, Omega_e = 0.7790. Not the Mb = 2.0 star of `tests/qnm/potential_qnm_mpa1.nml`. Perturbation grid 401 x 8.
- (a) displacement m = 0, trial (5,3): `survey_qnm_band` with the options of `displacement_qnm_mod.f90:167-170`, (5,3) first; band [0.300, 11.537]; status 5 (incomplete windows), 27 roots, 42 certification evaluations, 53 LUs, 112.8 s; measured floors 6.2e-11, 7.3e-11.
- (b) IL m = +2, trial (8,1): `survey_potential_background(2, 15 kHz)`, branch 1; band [0.300, 11.537]; 11 roots, 16 certification evaluations, 25 LUs, 51.1 s. The reflected branch (m = -2) is untested.
- Start: omega0 = omega_prod (1 + delta e^{i pi/4}), delta = 1e-7 (barred) and 1e-6 (report-only); c_R, c_L = right/left smallest eigenvectors of the production pencil (S, G) at omega0. **This is not the survey model's candidate; the hand-off from the model is not tested.** Vectors held fixed; preconditioner factored once at omega0.
- Newton: production `newton_qnm_root` (`qnm_mode_mod.f90:418`), |d omega|/|omega| <= 1e-13 within 4 evaluations, on f = c_L^H (D c_R + C u), f' = i [c_L^H (D' c_R + C' u) + w^H (B' c_R - M' u)] (lambda = i omega, `qnm_mode_mod.f90:120,324`).
- Certificate: converged, eta_R and eta_L <= 1e-4, |omega - omega0| <= 1e-3 window half = 7.0e-4 (`qnm_mode_mod.f90:1261,1658`).
- Solves: right-preconditioned GMRES on D^-1 M (radial block-max D), bar on the true scaled residual 1e-13, at most 2 restarts from the current iterate. Operators: copies of the private production assembly (`falsifier_f2.f90:194-365`, `falsifier_f2_il.f90:149-393`, D' added).

## Gates
- K0: unmodified binary 13 iterations, rel_err 8.65e-14 (axis 0.80, omega 1.5). HEAD rebuild 13 and 9.35e-14; right-preconditioned on the five K0 cases 12-17.
- P0: (a) gap S 9.0e-16, S' 9.2e-15; (b) 2.6e-15, 3.8e-15.
- K1 first run (failed, kept): the record's symmetrised J^2 basis carried to m = 2 gave 80 iterations (cap) at roots 1, 6, 11, true residual 3e-2 to 1e-1, off-block 1.6e-2, and the same 80 on the nonrotating star. Cause: the symmetrisation at `falsifier_f1_f3.f90:649`; the discrete J^2 asymmetry is 1.00 at m = 2 (0.11 at m = 0), so its symmetrised eigenvectors are not J^2 eigenvectors.
- K1 as ruled (unsymmetrised discrete J^2 eigenvectors for m != 0: spectrum J(J+1), max |Im| 1.8e-14, commutator with the spherical diagonal block 2e-5 to 4e-5, nonrotating star 10 and 12 iterations): roots 1, 6, 11 take 11, 18, 20 iterations (first pass 10, 15, 16; restarts 1, 2, 2), true residual 3.9e-14, 2.5e-13, 1.2e-13. PASS against 35.
- Report-only: cond_2(Q) = 144; block-orthonormalised 118 with K1 11, 17, 19. cond(Q) does not explain the first-pass true-residual stall at 3e-11 (144 eps ~ 3e-14); its cause is not identified.
- K2: matvec adjoint gap 4.2e-15, preconditioner adjoint gap 6.0e-14. PASS.

## Results at delta = 1e-7
| | (b) IL, 11 roots | (a) displacement, 27 roots |
|---|---|---|
| certified / Newton evaluations | 11 / 2 on all | 16 / 2 on 13, 3 on 2, 4 on 12 (11 not converged) |
| max abs(d omega)/abs(omega), abs(d Im)/abs(omega) | 1.25e-13, 7.2e-14 | 1.8e-10, 2.4e-11 (16 roots above 1e-12) |
| GMRES per solve, first pass / with restarts | 11-15 / 12-18 | 13-17 / 13-22 (13 of 160 solves above 20) |
| max true scaled / production-scaled residual | 2.4e-13 / 2.4e-13 | 1.6e-12 / 1.7e-12 (7 solves above 1e-12) |
| eta_R, eta_L / duality gap | <= 1.4e-6 / <= 1.7e-13 | <= 1.4e-7 / <= 6.9e-13 |
| wall ratio all-in / without rotation | 1.70-2.13 / 1.16-1.58 | 1.90-3.64 / 1.34-3.06 |

- B1: (b) PASS. (a) FAIL on roots 1-8, 10, 13, 18, 20, 23, 24, 26, 27.
- B2: (b) marginal PASS (18 of 20 iterations, 2 evaluations). (a) FAIL (22 iterations; 4 evaluations).
- delta = 1e-6 (report-only): (b) 3 evaluations on every root, errors up to 6.2e-12 (root 2) and 1.8e-12 (root 3). (a) errors equal to those at delta = 1e-7.

## Case (a) misses: attribution (pre-registered branch)
- Dense block LU in place of GMRES: same misses and same offsets (root 20: 8.10e-12 in Im both ways; roots 1-8 and 10 stagnate alike). GMRES is not the cause.
- Offsets equal at delta = 1e-7 and 1e-6: the start vectors are not the cause.
- The survey's own operator and the prepared setup give identical pencils (gap 0). On that pencil |mu_min| is smaller at the two-solve root than at the production root on 13 of 16 missed roots (root 20: 7.5e-10 vs 1.4e-9; root 18: 6.1e-11 vs 2.4e-10).
- Roots 1-8 and 10 (omega < 1.7, Im ~ 1e-9): the Newton iterates scatter by 1e-11 to 1e-10 relative from evaluation 2 on; production accepted root 1 at estimate 2.7e-10 and root 3 at 1.1e-10.
- Interpretation, not proven: these roots sit at the evaluation floor of this pencil, which neither route resolves to 1e-12. The 1e-12 bar against production and the 1e-13 Newton bar lie below it. A two-solve certificate would need a floor rule like production's (`qnm_mode_mod.f90:1290-1297`).

## B3 (both cases pass)
- Root displaced by 1e-4 |omega| with a random c_R: Newton converged in 3 evaluations to a non-root (b: 2.6e-5 from root 6; a: 3.2e-6 from root 14), inside the locality bound (6.3e-4 and 2.9e-4 against 7.0e-4). Only eta_R rejected it (0.94 and 0.71); eta_L was 4.8e-4 (b) and 1.8e-5 (a).
- Midpoint of the widest root gap: not converged in 4 evaluations, moved 1.06 (b) and 0.79 (a); rejected by convergence, eta and locality.

## Walls (report-only, one thread; delta = 1e-7 means)
- (b): two-solve 3.23 s per root = assembly 0.6 + rotation into the basis 0.90 + harmonic-block factor 0.017 + GMRES 1.68 + algebra 0.02. Production: 1.13 s per certification evaluation (pencil, S', rcond) x 1.45 evaluations per root = 1.64 s.
- (a): two-solve 3.97 s (rotation 0.90, GMRES 2.53). Production: 0.96 s (pencil, rcond; a lower bound) x 1.56 = 1.49 s.
- The ratio without rotation is a bound, not a measurement of a production route: it still uses dense-row matvecs (7 B^2 per node) and dense assembly at every evaluation; no sparse matvec was measured.
- Peak RSS: 2.03 GiB (K1), 2.37 GiB (b), 3.98 GiB (a), 3.85 GiB (dense branch).

## What this certificate does not provide that production's does
- No condition estimate (production `dlacn2` rcond, 7e-8 to 8e-7 on these roots).
- No full N_d-column pencil: no smallest-eigenvalue or isolation check of (S, G), so a second eigenvalue nearby goes unseen; no N_d-column jets, so no IL truncation shifts (`qnm_mode_mod.f90:2125-2146`); no floor measurement.
- Fluid residual of the full pencil only at the start-vector level (eta 1e-8 to 1e-6), not 1e-13.

## Prior verdict
`records/qnm/fastest_algorithm_design.md:205-207` rejected two-vector certification because it kept the LU and the assembly. Here the LU and rcond are replaced by harmonic-block GMRES. This prototype (dense rows, dense rotation) is still 1.2 to 3.6 times slower per root than production, so the measurement does not overturn that verdict.

## Not checked
Real survey-model candidates; reflected IL branch; 801 grid; sparse matvec or node-block rotation; cause of the first-pass GMRES stall; whether a floor rule restores certificates on the case (a) low-frequency roots.
