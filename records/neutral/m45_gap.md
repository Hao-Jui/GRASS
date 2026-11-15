# m = 4, 5 (and 2) neutral-threshold gap against Stergioulas & Friedman 1998 — diagnosis lane, 2026-11-14

Worktree `/Users/horay/ptmp/GRASS-m45gap-20261114`, base dd3bb06, no production source change landed. Brief and
dispatcher rulings: `~/.celephais/briefs/brief_grass_m45gap_sonnet_20261114.md`. Evidence:
`records/neutral/m45_gap_evidence/` (inputs `base/*.nml`; per-run inputs and logs in `run_logs.tar.zst`, md5 in
`run_logs.tar.zst.md5`; `roots_summary.log` has one row per root; scratch diff `s2_identity_scratch.diff`).

## Verdict

The gap is not explained. All five suspects are excluded or closed (table below). At HEAD the m = 3, 4, 5 thresholds
reproduce the 2026-11-13 table to <= 0.03 %, so the gap is unchanged. The Newtonian limit agrees with the paper and with
Ipser-Lindblom to <= 1.4 %, the code's own numerics are converged to <= 0.06 % in radius and <= 0.015 % in trial space,
and the C33 projection equals the direct local baryon-conservation form to 1e-6 for m = 3, 4, 5. A gap of the same
size also exists at N = 1.5 (no density jump at the surface), with a different sign pattern in m. Two new hypotheses
are in the last section.

| suspect | verdict | key number |
|---|---|---|
| S1 literal tied to m | closed by reading | only m-conditionals are the 2..5 range guards; sin^m derivative identity checked |
| S2 projection formula or implementation | excluded | max abs(A - A_direct)/max abs(A) = 5e-7 .. 2.3e-6, m = 3, 4, 5 |
| S3 surface-node source, radial resolution | excluded | m = 5 T/abs(W) 401/801/1601: total change -0.059 % |
| S4 growth with compactness, N = 1.5/2 | Newtonian half closed; N = 1.5 gap persists; N = 2 no root | Newtonian <= 1.4 %; N = 1.5 +1.9/+3.1/-4.4 % (m = 3/4/5) |
| S5 trial space and branch | excluded | (2,1)..(5,3) spread 0.0023 % (m = 4), 0.0005 % (m = 5); paper's (3,1) still -5.22 %/-8.24 % |

## Step 0 — thresholds at HEAD (eps_bar .34, fixed background, SDIV 801, MDIV 13)

Mapping: the present neutral grid is SDIV x (MDIV-1), so SDIV 801, MDIV 13 gives neutral 801x12 with background
801x13 (the recorded rows had a 41-ray background; exact reproduction of that pairing is impossible after 7dcdc81).
Recorded trial counts: m = 3 (3,1), m = 4 and 5 (4,2). Roots by `m45_gap_evidence/secant.zsh` (versioned copy of
`m2_mpa1_mb2_evidence/rows_secant.zsh`, 8 iterations, step bar 2e-6). Commands (CWD worktree, one thread):

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
m45_gap_evidence/secant.zsh build/tests/physical_f_mode_driver m45_gap_evidence/base/s0_m4.nml s0_m4 0.8607 0.8612
```

| m | r_p/r_e | Omega_bar | T/abs(W) | lambda at root | paper T/abs(W), Omega_bar | gap T/abs(W), Omega | vs 2026-11-13 record |
|---|---|---|---|---|---|---|---|
| 3 | .8108007444 | .2953633847 | .04543865678 | 1.5e-8 | .0455, .296 | -0.135 %, -0.215 % | -0.027 %, -0.022 % |
| 4 | .8601910271 | .2573465341 | .03345600716 | 2.7e-8 | .0353, .264 | -5.224 %, -2.520 % | -0.016 %, -0.023 % |
| 5 | .8893702081 | .2302978370 | .02633500340 | 9.0e-9 | .0287, .240 | -8.240 %, -4.043 % | -0.001 %, -0.019 % |

Key lines (`step0_secant.log`): `s0_m4 run5 8.601910271E-01 2.573465341E-01 3.345600716E-02 2.7E-08`. The change from the
recorded rows (surface rows aa8c071, neutral grid 7dcdc81, background angular 41 -> 13 rays) is <= 0.03 %, so the
two attribution steps (801x40 sentinel, constraint switch) were not run. m = 2 was not re-measured (no cause found).
Radial nodes (awk scan as `m3_branch_audit.md:99`, `s5_node_scan.log`): m = 3, 4, 5 each have 0 nonpositive delta_U
and 0 radial sign changes over 4522/4606/4647 fluid points.

## S5 — trial space (the paper's own space is (3,1), 8 trials)

Full secant at each (J,K) on the Step-0 grid (`s5_secant.log`; root T/abs(W)):

| m | (2,1) 6 | (3,1) 8 | (4,2) 15 | (5,3) 24 | spread 6 -> 24 |
|---|---|---|---|---|---|
| 3 | .04544357 | .04543866 | .04543717 | .04543694 | 0.0146 % |
| 4 | .03345675 | .03345620 | .03345601 | .03345599 | 0.0023 % |
| 5 | .02633513 | .02633505 | .02633500 | .02633500 | 0.0005 % |

Each sequence decreases monotonically over four points with shrinking steps (m = 4: 5.5e-7, 1.9e-7, 2e-8), so the code's
own trial sequence is converged. The paper's trial space gives .03345620 (-5.22 % from .0353) and .02633505 (-8.24 %
from .0287): the gap is not a trial-space effect. The verdict "published values not converged in the trial space"
is not supported.

## S4 — compactness and the reference

Newtonian half (no new run; numbers from `physical_fmode.md:267`, `branch4-1.e-8.log`, `branch5-1.e-8.log`; code
201x8, 8 trials): T/abs(W) m = 4 .05835961, m = 5 .04556243; spin 5.95870e-5, 5.37939e-5. Against SF Table 3 (.0579/.0462,
5.94e-5/5.41e-5): +0.8 %/-1.4 % and +0.3 %/-0.6 %. Against Ipser-Lindblom 1990 (Table 2, .0584/.0453): -0.07 %/+0.6 %.
So the discrepancy is relativistic in order: <= 1.4 % Newtonian, 5-8 % at eps_bar .34.

S4a (report only): eps_bar .3, Table 1 (p. 49) truncated gauge, 101x7 (SDIV 101, MDIV 8), (3,1), `s4a_secant.log`,
`s4a2_secant.log`:

| m | code 101x7 T/abs(W), Omega | paper | gap | code 801x12 T/abs(W), Omega |
|---|---|---|---|---|
| 3 | .04683845, .28415081 | .0459, .281 | +2.04 %, +1.12 % | .04694162, .28375207 |
| 4 | .03461612, .24813563 | .0347, .248 | -0.24 %, +0.05 % | .03455134, .24735695 |
| 5 | .02720761, .22194309 | .0283, .226 | -3.86 %, -1.80 % | .02718568, .22139602 |

The code's grid effect between 101x7 and 801x12 is <= 0.3 % at fixed eps_bar (also at .34: m = 4 .03349843 vs
.03345601). Between eps_bar .3 and .34 the code's T/abs(W) falls by 3.20/3.17/3.13 % for m = 3/4/5; the paper's
Table 1 -> Table 3 changes are -0.87/+1.73/+1.41 %. The paper's two tables are therefore not mutually consistent
with the code's smooth, m-independent trend; they are consistent with a few-percent per-entry scatter on the paper's
side, but also with a genuine difference in method (inference, not proven).

S4b (N = 1.5 and N = 2, ruled decisive). EOS: `eos/Polytrope/make_gamma_tab.f90` with Gamma 5/3 and 3/2, K_geo 100,
log rho 3..16 (`base/polytrope_N15.nml`, `base/polytrope_N2.nml`; tables are git-ignored). N = 1.5, eps_bar .061 (Table 4),
(3,1), 801x12 (401x12 differs by <= 0.01 %, (4,2) by <= 0.005 % at m = 4, 5):

| m | root r_p/r_e | code T/abs(W), Omega | paper | gap T/abs(W), Omega | continuity, surface |
|---|---|---|---|---|---|
| 3 | .7455291 | .03893053, .10237902 | .0382, .102 | +1.91 %, +0.37 % | .0244, .0463 |
| 4 | .8207105 | .02875674, .08987772 | .0279, .0887 | +3.07 %, +1.33 % | .0087, .0138 |
| 5 | .8625582 | .02236098, .08018865 | .0234, .0818 | -4.44 %, -1.97 % | .0037, .0058 |

Newtonian N = 1.5 (eps_bar 1e-7, 401x12, (3,1)): m = 4 .04347122, 1.469754e-4 vs paper .0433, 1.47e-4 (+0.40 %, -0.02 %);
m = 5 .03387408, 1.323553e-4 vs .0336, 1.32e-4 (+0.82 %, +0.27 %). The m = 3 Newtonian point lies at
Omega_c/Omega_K = .98, at the mass-shedding edge; scans at r_p/r_e .55-.85 gave lambda < 0 with poor mode quality
(continuity .07-.31) and no root was extracted.

Relativistic/Newtonian T/abs(W): code N = 1: .5707, .5733, .5780 (m = 3/4/5; Newtonian m = 3 from the 401x12 row
.07962122, m = 4, 5 from the 201x8 rows); code N = 1.5: .6615 (m = 4), .6601 (m = 5). Paper N = 1: .5745, .6097, .6212;
N = 1.5: .6809, .6443, .6964; N = 2: .7731, .7473, .7456. The code's reduction is nearly independent of m; the
paper's is erratic across N (m = 5 minus m = 4: +.011, +.052, -.001). The paper states accuracy of 2 %, 1-2 %, 1 %
for N = 1, 1.5, 2 (p. 33); the code differs by more than that at N = 1 and N = 1.5.

N = 2 (eps_bar 5.1e-3, Table 5), 401x12: no neutral point could be extracted. lambda stays negative over r_p/r_e
.59-.69 with (3,1) (-29 .. -173); at r_p/r_e .66 lambda is -69/-129/-74 for (3,1)/(4,2)/(5,3) with continuity
.34-.45 and surface .17-.39, so the trial space does not represent the mode; (7,3) is refused ("Physical-field continuation
failed", status 6). The background agrees: Omega_bar peaks at .022613 (r_p/r_e .643) against the paper's
Omega_K = .0222/.979 = .02268. Reported, not fixed (soft EOS outside the validated regime).

## S3 — radial resolution, m = 5, eps_bar .34, (4,2), MDIV 13

`s3_*` rows of `roots_summary.log`:

| SDIV | T/abs(W) | Omega_bar | r_p/r_e |
|---|---|---|---|
| 401 | .02634134 | .23033010 | .88934377 |
| 801 | .02633500 | .23029784 | .88937021 |
| 1601 | .02632583 | .23025829 | .88940693 |

Changes: -0.024 %, -0.035 % (T/abs(W)); -0.014 %, -0.017 % (Omega). Monotone over three points but the second step
is larger than the first, so this is not first-order halving; the total over 4x is 0.059 %, two orders below
the 8.24 % gap. m = 4 not run (ruling: only if m = 5 moves by > 1 %).

## S2 — projection identity (scratch, not landed)

Instrument (`s2_identity_scratch.diff`, 21 lines after `project_energy_conservation` in
`project_stationary_trials`) builds A_direct(j,i) = sum_k w_k U_j (equation_r + equation_theta + equation_phi)_i /
(cs2 sigma u^t) from the code's existing local continuity arrays (`stationary_f_mode_mod.f90:359-364`, direct
divergence with the analytic velocity gradient, no integration by parts) and prints max abs(A - A_direct)/max abs(A).
Run at each Step-0 root (`s2_identity.log`): m = 3 2.30e-6 (3,1), 1.17e-6 (4,2); m = 4 5.98e-7, 4.74e-7; m = 5 9.91e-7,
9.13e-7 (Frobenius 5.8e-7 .. 3.4e-6). Bars (registered): <= 1e-3 excludes, >= 1e-2 live. Excluded. Source restored
with `git checkout` after saving the diff. This is an internal-consistency identity: both matrices share the Euler
velocity, h_uu, trace_h, cs2 and u^t, which are checked elsewhere (`sf_velocity_audit.md`, `verify_stationary_euler.wls`).
Hand derivation (CAS-unverified): u_b grad_a T^ab = -((e+P)/rho) grad_a(rho u^a) exactly; with
delta u^a = i sigma u^t xi_perp^a + (1/2) h_uu u^a the perturbation reproduces SF C28/C30 including
xi_perp . grad(eps+P), the grad P part coming from grad_a(sigma u^t xi^a). The printed C33 therefore is the exact
operator; no Wolfram identity was written (S2 not live).

## S1 — literal audit (reading only)

```sh
rg -n "m_mode *(==|/=|<|>|<=|>=)|mod\(m|merge\(.*m_mode|select case *\(m|neutral_m *(==|/=|<|>)" src tests/neutral/*.f90 -g '*.f90'
```

Hits in `src/neutral`: `trial_functions_mod.f90:21,25`, `energy_projection_mod.f90:26,30`, `neutral_constraint_mod.f90:23,25`,
`stationary_f_mode_mod.f90:91`, `stationary_metric_mod.f90:41,200` (range guards 0 and 2..5), `:43` (static tide only,
m = 2). A second search for the literal 3 in `src/neutral` found only array and field indices and the Love-number
constants at `stationary_f_mode_mod.f90:695-698`. The angular terms at `stationary_f_mode_mod.f90:453-467` implement, for
f = sin^m(theta) g: df/dtheta = sin^m [g' + m cot g], d2f/dtheta2 = sin^m [g'' + 2 m cot g' + (m(m-1) cot^2 - m) g]
(hand derivation; `Dtt(j,j)` adds m(m-1) mu^2/sn^2 - m, `Dt(j,j)` adds m mu/sn, off-diagonals carry (sn_j/sn_k)^m). The gap
sequence +5.56, <0.5, -5.21, -8.24 % is smooth in m, so a zero near m = 3 is not evidence for a literal.

## Resource table

| job | wall | peak RSS | swaps |
|---|---|---|---|
| first 801x12 evaluation, m = 4, 15 trials (`/usr/bin/time -l`) | 3.46 s | 241,352,704 B | 0 |
| first 1601x12 evaluation, m = 5 | 8.97 s | 503,119,872 B | 0 |
| N = 2 401x12 probe (footprint); N = 1.5 801x12 secants | 7.7 s for 8 runs; 25 s for 3 roots | 104,596,032 B; 216,891,392 B | 0 |
| Step 0 (3 roots), S5 (12 roots), S4a, S2 | 46 s, 147 s, 34 s, 6 evaluations | <= 0.25 GB | 0 |
| Continuation 2: Wolfram map; H-A 3 roots; m = 2 at 401 / 801 | 2.0 s; about 1 min; 9.3 s / 22.9 s | 188 MB; <= 0.25 GB; 145 / 281 MB | 0 |

Solver estimate (`estimated_bytes`, 15 trials): 0.22 GB at 801x12, 0.47 GB at 1601x12 (measured peaks include the background).
`vm.swapusage` unchanged (3501.50 MiB used), one thread. The brief's 25 s per evaluation referred to the 41-ray background;
with MDIV 13 an 801x12 evaluation takes 3.5 s. The first build (-j 2, under `/tmp/GRASS-build.lock.d`) was not timed.

## Two new hypotheses (as proposed after round 1; outcomes in Continuation 2)

H-A: the tables follow the printed Eq. 24 forcing (metric-gradient coefficient 1, which carries d_phi h = i m h and is
relativistic-only). Excluded in Continuation 2.
H-B: the published m = 4, 5 relativistic entries carry a few-percent per-entry scatter (erratic reduction across m and N,
Table 1 versus Table 3 trends, the code's smooth m-independent reduction). Not decided; the figure comparison is not
discriminating and the only independent datum (m = 2) supports it. The paper's Table 1 full-gauge entries (eps_bar .3,
101x7: m = 3 .0463/.282, m = 4 .0346/.248, m = 5 .0283/.226) are the datum for the six-field lane's metric-truncation test.

## Not verified

The hand derivation of C28 (above); the soft-EOS regime (N = 2 no root; N = 1.5 m = 3 Newtonian not extracted); any
full-gauge effect; the paper's entries have two or three significant digits, so each gap carries about 0.1-0.8 % from
rounding (eps_bar .061 and 5.1e-3 are two-digit values; at N = 1 d ln T/abs(W) / d ln eps_bar is about -0.25, giving <= 0.2 %).

## Continuation 2 (2026-11-14) — test the reference

Evidence: `ha_*`, `hc_*`, `roots_summary_cont2.log`, `run_logs_cont2.tar.zst` (+ md5), `wolfram/verify_sf_literal_forcing_map.wls`.
### H-C — independent published values (reading only)

Read: Zink, Korobkin, Schnetter, Stergioulas, PRD 81, 084055 (2010), arXiv:1003.0779, pp. 3-10 (rendered); Morsink,
Stergioulas, Blattnig, ApJ 510, 854 (1999), gr-qc/9806008 (web text); Yoshida & Eriguchi 1997, astro-ph/9704111, pp. 1-4
(Table 1 not read); Krüger & Kokkotas, arXiv:1910.08370 (web summary).

| source, location | method, gauge | model | m | T/abs(W) at the neutral point | code at HEAD |
|---|---|---|---|---|---|
| Zink et al., Sec. IV A, p. 8, Fig. 5 | nonlinear full-GR evolution, no gauge truncation; neutral point from the counter-rotating f-mode frequency over models S0-S4 | N = 1 (Gamma 2, K 100), e_c 3.4e-3 = eps_bar .34, the SF98 Table 3 model (Table II) | 2 | .0695 +- .0018 (SF98 .0649) | .06848; -1.5 %, inside the error (SF98 -6.6 %) |
| same, p. 9, Fig. 6 | same | same | 3 | .0467 +- .0010 (SF98 .0455, -2.6 %) | .04544 (-2.7 %); with SF98 Table 1 full/truncated ratio .0463/.0459: .04584 (-1.8 %) |
| Morsink et al., Sec. 2.2, 3, 5 | SF98 code, truncated gauge, 8 trials | realistic EOS only | 2 | no polytrope values | not applicable |
| Yoshida & Eriguchi 1997 | relativistic Cowling | polytropes | 2..5 | not read | Cowling is not a reference for this code |
| Krüger & Kokkotas 2020 | full-GR evolution | several | 2 | cites SF98/MSB threshold .08 +- .01 as confirmed | not applicable |

Zink et al. attribute their disagreement with SF98 to SF98's truncated gauge (for m = 3 they estimate it explains all but
1.7 %) and state that SF98's m = 2 value lies outside their confidence level. Morsink et al. say SF98's angular
finite-difference scheme suffers from Gibbs oscillations that give an error of several percent for realistic EOS (Sec. 3,
web summary), announce no erratum, and credit SF98 with <1 % for the approximate gauge (Sec. 2.2) where SF98 itself quotes
2 % for N = 1 (p. 33). No independent relativistic value exists in what was read for m = 4, 5 or N = 1.5: the stop condition
was not met.

m = 2 at HEAD (`hc_m2_*`, eps_bar .34, (6,3), 28 trials): 401x12 T/abs(W) .06847518, Omega_bar .35070930 (9.3 s, 145 MB);
801x12 .06847861, .35070656 (22.9 s, 281 MB); the 2026-11-13 value .06850639 differs by -0.05 %. Against SF98 (.0649, .344)
the code is +5.5 % and +1.9 %, the size of the m = 4, 5 gaps with the opposite sign; against the independent value it is
within the error bar. At m = 2 the SF98 entry is the outlier, assuming the truncated-versus-full gauge difference there is at
most 1-2 % (SF98 Table 1 does not cover m = 2).

### H-A — printed Eq. 24 forcing (metric-gradient coefficient 1 instead of 1/2)

Validation: `wolfram/verify_sf_literal_forcing_map.wls` (2.0 s, 188,432,384 B, PASS, `ha_wolfram_literal_forcing_map.log`)
shows the printed-forcing velocity equals the canonical solve with right-hand side canonicalRhs + phaseRows.(printed minus
derived delta-force) for curved m = 2..5 to 1e-38, and reproduces `vr = 4.41565288046884649871925891375143388629 i` (M5).
Scratch Fortran (`ha_eq24_scratch.diff`: module variable `eq24_gradient_coefficient`, default 1/2, adds
(c - 1/2) q_a^b u^c u^d grad_b h_cd to the Euler right-hand side at `stationary_metric_mod.f90:273-277`; driver key;
`scratch_eq24_check.f90`) at the Wolfram sample gives Im vr 9.900854546730612 (m = 2) and 4.415652880465002 (m = 5, printed),
3.047182974545972 (m = 5, derived): <= 1e-12 from the 40-digit values (`ha_fortran_eq24_check.log`). Coefficient 1/2
reproduces the Step-0 m = 4 root bitwise (lambda 2.735147825385228E-08).

Roots, eps_bar .34, 801x12, recorded trial counts (`ha_secant.log`):

| m | r_p/r_e | Omega_bar | T/abs(W) | vs paper (T/abs(W), Omega) | vs derived forcing |
|---|---|---|---|---|---|
| 3 | .8443078 | .27052234 | .03732780 | -17.96 %, -8.61 % | -17.85 %, -8.41 % |
| 4 | .8731889 | .24579085 | .03028315 | -14.21 %, -6.90 % | -9.48 %, -4.49 % |
| 5 | .8961607 | .22337896 | .02467963 | -14.01 %, -6.93 % | -6.29 %, -3.00 % |

Reading (registered): neither m = 4 nor m = 5 improves and m = 3 leaves 0.5 % by 17 %: H-A excluded. The shifts fall with
m (-17.9, -9.5, -6.3 %), so no coefficient value raises m = 4, 5 by 5-8 % with m = 3 unchanged. The continuity column of
those runs is not valid (the velocity-gradient diagnostic omits the added term).

### H-B — figures

Fig. 5 (N = 1 T/abs(W)_c against eps_bar, PDF p. 62): axis 0-0.1 over about 330 px, 1 px about 3e-4, a curve reads to about
2 px (+-0.0007, 2-2.5 % at m = 4, 5). The expected gap at eps_bar .1 is about 1.5-2.4 % if proportional to eps_bar (an
assumption), so half of it is below the reading uncertainty; at .2 they are comparable. Not discriminating; no run.

### Continuation verdicts

H-C: no independent m = 4, 5 value; the independent full-GR data (m = 2, 3, same model) side with the code at m = 2 and lie
2.6-2.7 % above both SF98 and the code at m = 3 (attributed to truncation). H-A: excluded. H-B: not discriminating. The
m = 4, 5 gap stays unexplained; the m = 2 evidence makes a few-percent error in SF98 entries the leading explanation, not a
proven one. Unverified: Zink et al. beyond the pages read; Yoshida & Eriguchi 1997 Table 1; the Cutler & Lindblom 1992
post-Newtonian values (a weak-gravity check of the first relativistic correction versus m), not obtained.
