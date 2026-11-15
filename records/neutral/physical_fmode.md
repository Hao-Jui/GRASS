# Physical stationary f-mode solver — 2026-11-13

The pure Fortran two-field Einstein–fluid solver is connected to the existing
`SHOOT_2D`, `FIX2="neutral"` shooting route. The N=1,m=3 branch has Newtonian and
relativistic benchmarks, a linked eigenfunction continuation and independent
spatial/trial refinements. The m=2,4,5 relativistic thresholds differ from the
SF98 tables by 5-8 %; investigated and closed 2026-11-14 as a literature-level
uncertainty, not a code issue (m45_gap.md; owner ruling in HANDOFF). No m=0 solver
or EOS/theory survey was started. Baseline: `93a38d9`.

## Implemented formulation and integration

Reference: [Stergioulas & Friedman, arXiv v2](https://arxiv.org/abs/gr-qc/9705056),
Eqs.16,20,33,73,88,94,C33 and Tables2–3. The
[published version](https://www.astro.auth.gr/~niksterg/papers/SF98.pdf) has
the same relevant benchmark values. Perturbations have phase exp(+i m phi),
zero inertial frequency, and corotating frequency m Omega. The signed
generalized eigenvalue of the projected C33 matrix, multiplied by central
dp/de, is the shooting residual. It is **not** a computed mode frequency or
omega squared. Its zero is independent of that positive scaling.

Use `run_task=shoot`, uniform GR neutron stars, `FIX2='neutral'`:

- `SHOOT_2D`, `FIX1='M_goal'` or `'Mb_goal'`: existing central log enthalpy
  and axis ratio solve the mass and neutral constraints simultaneously.
- Other shooting modes do not invoke neutral solving. `SHOOT_FIX1_HC`
  ignores FIX2; `SHOOT_FIX2_RP` requires a supported J/chi target.
- m=0 and other rotation laws/theories/model families are refused for active
  2D neutral shooting. Smooth cold barotropes only; phase interfaces (`n_PT>0`) and a
  surface energy density above `neutral_surface_density_tol` times the central
  value are refused. Self-bound surfaces need explicit interface terms.

As of 2026-11-14 (7dcdc81), the neutral grid is SDIV x (MDIV-1): the
background radial nodes and MDIV-1 positive Gauss roots of P_(2(MDIV-1)).
Fixtures set the background through the driver namelist keys `SDIV`/`MDIV`.
The Newtonian and relativistic fixtures (background 401x41, neutral 401x40)
evaluate the physical operator on fixed backgrounds at the constrained neutral
axis ratios .6844775902 and .8113479243, located by secant
(`m2_mpa1_mb2_evidence/grid_c2_summary.log`); they no longer search
fixed-enthalpy neutral points. Earlier pins: .6847042183/.8108530252 (surface
rows, 401x12/201x8 neutral, aa8c071) and .6847342729/.8108517142
(unconstrained, `make-final.log` lines 48 and 52). The fixed-mass fixture
(background 201x21, neutral 201x20) continues to exercise the supported 2D
root search. Historical fixed-enthalpy root measurements and every table below
predate the surface rows and the background-resolution grid and retain their
original scope. Since 9de2c64 the refusal fixtures reuse the fixed-mass model
(m=3, ADM mass 1.75, background 201x21, j3,k1; delta 7.23e-6, continuity
.01868): `reject_continuity` with test-only `neutral_conservation_tol` .0093 and
`reject_point` with test-only `neutral_point_tol` 3.6e-6; `fixed_mass` at the
default tolerances is the falsifier for both. The former surface-refusal
fixture was removed with the surface acceptance check.

Surface rows (2026-11-14, aa8c071). The C33 boundary flux has weight e+P and
the compression weight is (e+P)/cs^2; both vanish at a cold realistic surface,
so the projection alone does not impose Delta ln h = 0. `project_stationary_trials`
therefore builds K+1 Galerkin rows B(k',i) = sum_j wm_j T_k'(mu_j) S_i(mu_j),
where S_i is the assembled surface functional of trial i (`surface_values`) and
T_k' = P^m_(m+2k')/P^m_m(0) comes from `make_trial_functions(m,0,K,[1],mu)`.
`find_projected_mode` (optional `constraints`) normalises the rows, takes an
orthonormal basis Z of null(B) from DGESVD (rank tolerance 64 eps n), and
solves Z^T A Z y = lambda sym(Z^T G Z) y with c = Z y (equivalent to the
bordered Lagrange system). Coefficient layout, mode files, references and
physical-U overlap are unchanged; candidate arrays and `singular_ratio` are
reduced-space quantities, and `null_residual` is now the reduced-pencil
residual norm(Z^T A Z y)/(norm_F(Z^T A Z) norm(y)). An empty null space (J=0)
returns NEUTRAL_DEGENERATE. Since 9de2c64 the collocated surface value is a
reported diagnostic only, normalised as RMS_mu(Delta ln h)/RMS_mu(sqrt(U^2 +
(H/2)^2 + X^2)), X = V.ell/varpi (its three terms cancel); it is no acceptance
check.

The first implementation retains h and Lhat and the tt/tr Einstein equations.
It uses gauge73 plus reduction88, derived from definitions48/51/57. With
A=exp(2nu), B=exp(2psi), C=exp(2alpha):

```text
h_tt=-2h(A+omega^2 B), h_tphi=+2omega h B, h_tr=i Lhat,
h_rr=-2h C, h_thetatheta=-2h r^2 C, h_phiphi=-2h B.
trace(h)=-4h; u^a u^b h_ab=-2h[1+2B(Omega-omega)^2 (u^t)^2].
```

This is an explicitly identified two-field approximation, not a full solution
of all perturbed Einstein equations. Printed Eq91 has different rotational
signs; no author-code error or published erratum has been established. The
code uses one consistent tensor throughout Ricci, Euler, stress and projection.
The independent audit also discriminates a forcing-coefficient inconsistency
in printed Eq24 against direct covariant Euler linearization. Details,
symbolic scripts and literal-versus-corrected results:
[sf_velocity_audit.md](sf_velocity_audit.md).

`prepare_stationary_point` builds the background connection and scaled
four-variable canonical Euler matrix. Its LU is reused at that node.
`stationary_response` evaluates linearized Ricci and trace-reversed fluid
stress directly, with velocity phase (T,iVr,iVtheta,Vphi). It also differentiates
the Euler solve analytically for the local continuity check. The metric
operator is factored **once per background**, then all Eq94 trial RHSs are
solved together through LAPACK DGBTRF/DGBTRS. It is not refactored per trial.

Grid/BC choices: the background's uniform compactified radial nodes and stencil
(n_s = SDIV); n_mu = MDIV-1 positive P_(2n_mu) Gauss nodes; even polynomials in mu squared with sin(theta)^m axis
factors. The latter handles perturbation parity without applying a spherical
background shortcut. h and Lhat vanish at centre/infinity. The tr equation
contains no second radial derivative requiring another L boundary condition.
Background fields use the existing regrid routine; its radial weights are the
identity at the coinciding nodes, so only the angular transfer interpolates. The shared
uniform-rotation Bernoulli relation supplies the oblate fluid support. C33
uses Gauss integration fitted to that surface: for N=1, (e+p)/cs squared
does not vanish there, so zero-padding a global quadrature loses surface
accuracy. No second EOS, grid, equilibrium or linear-algebra backend exists.

Continuation matches weighted physical U fields, not coefficient distance,
smallest singular value or DGGEV index. Accepted references are frozen across
finite-difference Jacobian and rejected line-search probes. A reference file
must match EOS,m,j_max,k_max and contain finite, nonzero coefficients; its
spatial grid may differ. Without a reference, leading-trial overlap selects
only a **candidate**. F-mode identity still requires benchmark/continuation
evidence; solver success does not assert that identity.

After apparent shooting convergence, the equilibrium is refreshed and both
mass and neutral constraints are re-evaluated on those exact fields. Only then
is the acceptance set applied and the mode written (9de2c64,
`finish_neutral_constraint`): projected null <= ACCURACY; metric, Euler and
normalisation <= `neutral_linear_tol`; continuity <= `neutral_conservation_tol`;
and the enrichment estimate delta <= `neutral_point_tol`. delta re-solves the
same background with (j_max+1, k_max+1), selecting the branch by physical-U
overlap with the accepted coefficients embedded in the enriched layout, and
converts dR = R_enriched - R with the 2D shooting Jacobian (`shoot_mod`
`solver_state%J`, Broyden-updated, d/d(ln h_c, psi) mapped to r_ratio through
`from_solver_coords`) to delta = |(J^-1 [0, dR])_r_ratio| / r_ratio. An enriched
solve that is degenerate, branch-lost, complex or nonfinite, an enriched overlap
below `neutral_min_overlap`, or a missing/singular Jacobian refuses the model.
j_max <= 7 and k_max <= 3 so the enriched space exists. Branch loss, singular
Euler/operator matrices, invalid references, nonfinite output, physical guard
failures, iteration limits and shooting stalls exit nonzero.

Parameters in both panels: `neutral_j_max`, `neutral_k_max`,
`neutral_min_overlap`, `neutral_linear_tol`, `neutral_conservation_tol`,
`neutral_point_tol`, `neutral_surface_density_tol`, `neutral_equilibrium_tol`,
`neutral_mode_file`, `neutral_reference_file`. The neutral grid has no knobs of
its own (SDIV x (MDIV-1); the former neutral grid knobs were removed in 7dcdc81).
All run choices are echoed. The production panel remains ignored/untracked;
`tests/CI/para_panel.f90` is the tracked schema. Defaults are 8 trials,
overlap .7,linear tolerance1e-8,conservation tolerance .05,enrichment tolerance
1e-3,EOS floor fraction 1e-4,equilibrium tolerance1e-8. The default spaces are not a universal accuracy
claim; the Newtonian benchmark needs the larger test configuration below.

## Results, residuals and uncertainty

EOS: N=1, P=100 rho0^2, e=rho0+P in G=c=M_sun=1 units, generated by the
existing polytrope tool. `N1_polytrope.nml` uses 10001 log-density points
from3 to16. Floor/central energy fractions: 1.6193e-5 Newtonian and
4.7627e-13 relativistic. The generator's density conversion is1.61930347e-18;
the test driver explicitly converts its K into GRASS units before comparing
epsilon_bar=K^N e and Omega_bar=K^(N/2) Omega. EOS derivatives come from the
actual shared PCHIP `p_at_e_dual`, with the same barotropic perturbation EOS.

Representative m=3 results (spatial points include centre/infinity):

| epsilon_bar | radial x angular; trials | r_p/r_e | Omega_bar | T/abs(W) |
|---|---|---|---|---|
| 1e-8 | 401x12;15 | .6847342729 | 6.698489039e-5 | .07962122120 |
| 1e-8 | 801x12;15 | .6849532933 | 6.696771177e-5 | .07956447548 |
| .34 | 101x8;8 | .8103391542 | .2960589122 | .04566989180 |
| .34 | 201x8;8 | .8107598632 | .2957718597 | .04556914925 |
| .34 | 401x8;8 | .8113177466 | .2953904548 | .04543553546 |
| .34 | 801x12;8 | .8112556542 | .2954276396 | .04545070397 |

The 101/401 relativistic rows predate the tighter equilibrium stopping rule;
their archived inputs retain that provenance. Do not fit a Richardson order
to mixed settings. Newtonian 401->801 changes T/abs(W) by-.07127% and spin
by-.02565%. Relativistic 401x8->801x12 changes them by+.03338%/+.01259%.
The latter varies two spatial dimensions, not trials. Observed total
relativistic numerical spread is about .5% in T/abs(W) and .25% in spin;
this is an empirical spread, not a rigorous error bound. EOS-floor error and
the full Einstein approximation error have not been bounded independently.

Independent trial/angular checks at epsilon_bar=.34:

| radial x angular; trials | Omega_bar | T/abs(W) | continuity | surface |
|---|---|---|---|---|
| 201x8;6 (j2,k1) | .2957808561 | .04557230454 | .03273553 | .02901288 |
| 201x8;8 (j3,k1) | .2957718597 | .04556914925 | .01779754 | .02204414 |
| 201x8;15 (j4,k2) | .2957091339 | .04554715517 | .00905935 | .01285411 |
| 201x12;8 | .2955922244 | .04550618162 | .01783949 | .02156212 |

These observations separate trial variation from fixed-trial spatial
variation. They do not establish universal tolerances. Newtonian 8-trial
401x8/201x12 candidates fail the .05 surface threshold (.05342/.05411),
whereas the 15-trial 401x12 and801x12 results pass with .01727/.01819.
The earlier 201x8,8-trial surface .04810 was only a **marginal pass**.

SF Table3 gives Newtonian .0792,6.69e-5 and relativistic .0455,.296.
The 801-point results differ by +.4602%/+.1012% and -.1083%/-.1934%
in T/abs(W)/spin respectively, within the paper's stated <2% N=1 accuracy.
Table2 also lists other Newtonian m=3 T/abs(W) estimates .0794,.080,.0800.
The critical relativistic model has h_c=.4293308094920285,
mass=3.486018529024605e33 g, baryon mass=3.827254907757814e33 g;
its normalized fields and metadata are `modes/fine-band3.dat.zst` below.

Physical residuals at these fine m=3 models:

| quantity | Newtonian 801x12,15 trials | relativistic 801x12,8 trials |
|---|---|---|
| scaled signed projected residual | -8.5026e-6 | -9.0723e-7 |
| projected null norm | 2.7967e-8 | 5.2478e-9 |
| metric linear solve | 9.2999e-13 | 4.9544e-15 |
| velocity normalization | 1.2059e-15 | 6.9012e-16 |
| local Euler | 1.5055e-15 | 1.0885e-15 |
| local continuity | .00190579 | .01776199 |
| free surface | .01819133 | .02320203 |
| retained tt Einstein defect | 5.7670e-11 | 3.7836e-11 |
| retained tr Einstein defect | 2.6508e-17 | 3.5028e-14 |

Raw Newtonian lambda is -425.1278664 because cs squared is about2e-8.
The scaled residual, not raw lambda, is compared with the existing1e-5
shooting accuracy; this Newtonian pass is **marginal** under the owner's
10% rule. Projected null norm is independently checked against that accuracy.
Metric residual is norm(Ax-b)/norm(b) after row scaling. Continuity is the
weighted RMS of cs squared times the local baryon equation divided by the
sum of its radial/theta/azimuthal RMS terms. Surface residual is angular RMS
Delta ln(h_specific) divided by RMS U. Normalization checks
u_a delta u^a+H/2. Euler uses the scaled local linear system residual.

All16 Einstein components are output as RMS coordinate-scaled defects, with
common scale abs(h)/r_e^2+8pi(e+p)abs(U). The omitted relativistic components
are about .26–1.52; they **do not** vanish with metric linear-solve error.
That measured approximation defect must not be described as discretization
error or as a small full-GR equation residual. The two-field formulation has
no validated full-GR error bound despite its good m=3 threshold comparison.

Eigenfunction normalization is the northern-hemisphere complex-amplitude
integral int(e+p)U^2 sqrt(-g) dr dtheta dphi=1 using the surface-fitted
projection quadrature. It also equals the full-sphere real cos(m phi) norm.
It is not the full-sphere complex-amplitude norm. Phase has positive overlap
with the continued reference. Mode output columns give r,mu,fluid support,
U,h,Lhat,Im(delta ur),Im(delta utheta),Re(delta uphi). Radii/spin are GRASS
code units; masses in the header are grams. Trial polynomials outside the
fluid can be huge and have no physical fluid interpretation.

Branch identity: the saved m=3 chain epsilon_bar1e-8->.01->.10->.20->.34
has minimum accepted field overlap .9635384. No radial nodes occur in the
fluid samples; Bernstein-polynomial positivity on every stored angular ray
also rejects hidden radial zeros between mesh points. The nearest alternative
projected eigenvalue remains separated; a DGGEV index change was verified as
reordering. Detailed checks and falsifiers:
[m3_branch_audit.md](m3_branch_audit.md). Intermediate angular rays and all
possible branches are not certified by this finite evidence.

Central mass-plus-neutral shooting: M_goal=1.75 M_sun yields
epsilon_bar=.3133051085,r_p/r_e=.8073875851,Omega_bar=.2883703189,
T/abs(W)=.04662729861. Refreshed mass fraction residual3.64344e-8,
scaled neutral residual1.03150e-7,minimum accepted overlap.9973109;
continuity .01628944,surface .02262355. Saved mode: `settled-mass.dat.zst`.
This tests the actual central `shoot_v2` path, including refresh and guards.

## Unfinished branches and discriminating observations

At epsilon_bar=.34, candidates passing the selected local residual checks:

| m; space | Omega_bar | T/abs(W) | SF spin;T/abs(W) | continuity;surface |
|---|---|---|---|---|
| 2;401x12,28 trials | .3507691402 | .06850638638 | .344;.0649 | .00773583;.02708558 |
| 4;801x12,15 trials | .2574052212 | .03346124984 | .264;.0353 | .00345231;.00363259 |
| 5;801x12,15 trials | .2303421873 | .02633516725 | .240;.0287 | .00151318;.00138312 |

T/abs(W) discrepancies are +5.56%,-5.21%,-8.24%. These exceed the paper's
quoted accuracy. SF's full-versus-truncated comparison is <1% at epsilon_bar
.3; attributing the discrepancy to the approximation without more evidence
is unsupported. m=4/5 Newtonian 201x8,8-trial results (.05835961/.04556243;
spin5.95870e-5/5.37939e-5) and continuation through .10 to .34 support their
candidate identity, but a complete independent branch audit is outstanding.
N=1 has no Newtonian m=2 neutral point. An N=.75,epsilon_bar=.01 attempt
stalled with scaled residual.00642147; it supplies no m=2 identification.
The m=2 Newtonian velocity inversion is resonant, so substituting the exact
Newtonian limit is not a regular validation strategy for this inversion.

Checked discriminators: literal91 tensor changes a coarse m=4 threshold
negligibly (T/abs(W)=.03346310026,spin=.2574169522); publication versions
agree; direct covariant Euler agrees with the implemented inversion. On one
m=5 background,12->16 angular points changes raw lambda .00056545->.02455605.
A single nearby point gives local d lambda/d Omega_bar=662.1304, implying
only -.01573% critical spin shift by local linearization. Doubling background
angular points41->81 changes spin by+.00638% at fixed coordinates. These
are local evidence against those angular errors explaining a4% spin gap,
not formal global error bounds. See the velocity audit for exact numbers.

No further resolution/root sweep is justified by the current evidence:
several seconds per fixed-model check already distinguish numerical angular
changes from a many-percent discrepancy; another root costs tens of seconds
without a new hypothesis. Reopen refinement on evidence of a missed scale or
discretization defect. The next formulation decision is an independent
retained metric/stress/projection BVP comparison on one fixed m=4/5 model,
or a full-field comparison with independent reference data. Do not begin
m=0, another EOS or a theory survey while these branch claims are unresolved.

## Reproduced issues fixed on the common route

1. Final refreshed equilibrium: candidates were mode nondeterminism versus
   background relaxation drift. Two solves on unchanged fields gave exactly
   9.129304877954e-6; after rotation refresh the residual was1.127171806626e-5.
   Cause: accepting pre-refresh targets in `src/utilities/shoot_mod.f90:112`.
   It now reevaluates fresh targets and continues when needed; no tolerance
   relaxation. `checks/refresh-discriminator.log` retains the diagnostic.
2. Radius-only equilibrium stopping: candidates were metric-BVP error versus
   unsettled equilibrium fields. Fixed-coordinate Newtonian residual changed
   6.9360e6->7.2338e6->7.2339e6 while metric relative updates were3.8187e-5,
   then1.6437e-7,then1.9793e-8. Cause: radius-only `dif` from
   `spin_updates_mod.f90:62`, consumed by the old rotation stopping condition.
   Neutral evaluations now require radius plus existing field-update norms
   at1e-8; other FIX2 paths retain their previous stopping rule.
3. High-trial normalization diagnostic: candidates were ill-conditioned Euler
   response versus overflow of a zero-weight vacuum polynomial. Maximum local
   normalization error3.5527e-14; maxabs(U)=1.6095e165; old weighted sum NaN
   versus finite1.0002262198 when weighting precedes squaring. Cause:
   `stationary_f_mode_mod.f90:308`. Owner explicitly approved the fix; it now
   uses continuation's existing sqrt(weight)*field pattern. The large-trial
   physical regression reproduces this input and requires finite small error.
4. Test EOS floor: log-rho2 generated95 duplicate enthalpy rows at machine
   precision. The N=1 fixture uses log-rho3 (zero duplicate rows), not a
   neutral-only EOS-loader workaround. N=.75 fixture log-rho8 likewise avoids
   duplicate rows. No EOS production interpolation change was needed.

Initial diagnostics with global floating-point traps stopped first in the
existing TOV/DGGEV paths and did not establish the normalization cause.
Only the explicit weighted-norm discriminator above justified that fix.

## Verification and resources

Final commands (CWD repository; one job and one BLAS thread):

```sh
cmake --build /private/tmp/grass-fmode-debug -j1
ctest --test-dir /private/tmp/grass-fmode-debug -R 'test_neutral_|test_stationary_metric|test_eos|test_ad$|test_spectral|test_shoot_fix2_rp|test_gr_uniform' --output-on-failure
ctest --test-dir /private/tmp/grass-fmode-build -R '^physical_f_mode_' --output-on-failure
```

`checks/final-validation.sh` records the exact commands/environment; execution
was `/usr/bin/time -l bash /private/tmp/grass-fmode-final-validation.sh`.
Result:12/12 Debug and7/7 physical CTests (two fixtures,five tests),
33.37s wall,30.98s user+2.35s system,142327808B peak RSS,zero swaps.
Pre-dispatch estimate<.6GiB; swap4730.75MiB with no active solver/compiler/
Wolfram job and no newer Jetsam than the pre-existing09:36 event.
69 stationary checks plus316 existing neutral numerical assertions =385;
dispatch tests3 supported requests and8 refusals. The known-good GR uniform
regression is included. Production CMake and isolated native Make both build;
`make -j1 all test-neutral test-neutral-physical` passes in the isolated tree.
Linux/sanitizer execution remains unverified locally; CI includes the new tests.
The shared regrid extension also passes the existing restart-format/restart
checks: `ctest --test-dir /private/tmp/grass-fmode-debug -R 'test_restart'
--output-on-failure`,3/3 including the output fixture,.42s wall,.13s user+
.02s system,12845056B RSS,zero swaps (`checks/restart-validation.log`).

Refutation checks cover complex/dependent/spurious projected modes, branch
loss, vacuum and singular velocity inversion, invalid m/Omega/cs squared,
NaN/Inf, missing derivatives, malformed references and a real projected null
with excessive physical surface error. The retained metric operator is
checked by flat Newtonian harmonics and the exact conformal Ricci identity
on both flat and curved metrics. Analytic velocity gradients agree with
finite differences for constant and nonconstant fields. Symbolic equations
were independently audited by the separate equation agent and watchdog
Wolfram checks; no third-party source was changed.

Dense801x12 reference:252.96s wall,251.89s user+.86s system,
6022643712B peak RSS,zero swaps. Radial-shell general-band ordering gives
the same critical T/abs(W) within1.1e-13 and ratio within4.7e-13 in24.85s
wall,24.71s user+.12s system. A201x8,15-trial fixed-model field comparison
gives fluid-field relative errors<=1.643e-12 (all six output fields).
Comparing huge unphysical vacuum U values first gave9.1e-7 cancellation
error; the fluid-mask discriminator established the relevant agreement.
Reproducer: `awk -f records/neutral/physical_fmode_evidence/checks/compare_metric_storage.awk /private/tmp/grass-fmode-dense-compare.dat /private/tmp/grass-fmode-band-compare.dat`;
752 fluid points,per-column relative maximum errors1.403e-13,2.679e-13,
3.323e-13,1.642e-12,5.874e-13,7.159e-13. Both inputs are compressed below;
output is `checks/metric_storage_comparison.log`.
General-band memory estimate is8n(5b+2)+6000np+256np*nt+24ns^2 bytes;
n=2(ns-2)n_mu,band b determined from the shared stencil. Refuse>8GiB.
Largest newly measured banded class (angular16)498319360B RSS; fine Newtonian
801x12,15-trial run35.02s wall,34.76s user+.22s system,278577152B RSS,
zero swaps. No concurrent memory-heavy jobs or thread tuning were needed.

## Rebuild and retained evidence

Build/test from a clean local production panel matching the tracked schema:

```sh
cmake -S . -B /private/tmp/grass-fmode-build -DCMAKE_BUILD_TYPE=Release
cmake --build /private/tmp/grass-fmode-build -j1
ctest --test-dir /private/tmp/grass-fmode-build -R 'test_neutral_|test_stationary_metric|^physical_f_mode_' --output-on-failure
```

Tests parameterize `eos/Polytrope/make_gamma_tab.f90`; no generated EOS is
tracked. Physical test inputs are in `tests/neutral/`. To repeat a saved
fine/continuation model, run `build/tests/physical_f_mode_driver <saved.nml>`
from the repository, after generating its EOS. The driver calls the existing
central shooter for `do_shoot=.true.`; it is a test harness, not a new
production task. m2 N=.75 attempts additionally need `N075_polytrope.nml`.
The physical regression writes `Cont/neutral_*.dat` with normalized fields.

`physical_fmode_evidence/runs/` holds verbatim logs and NMLs; names match
the source `/private/tmp/grass-fmode-<name>` paths. `modes/` holds20 normalized
mode outputs, zstd level3, each<1MB; all verified by decompression MD5 round
trip before deleting originals. `modes/SHA256SUMS` lists original raw hashes.
Example restoration:

```sh
zstd -dc records/neutral/physical_fmode_evidence/modes/fine-band3.dat.zst > /private/tmp/grass-fmode-fine-band3.dat
```

For the saved branch `--raw` audit, restore the five branch3 files,
settled-newt15 and settled-mass to their original names;
the seven checked logs are likewise copied from `runs/` to their original
`/private/tmp/grass-fmode-<name>.log` paths. The default Node audit uses only
the compact JSON fixture. Exact restoration preserves the provenance hashes;
re-solving is not expected to reproduce bit-identical LAPACK output.
`checks/` retains bounded diagnostics and the literal91 tensor diff; these
are evidence-only artifacts, never production code. Temporary build trees,
executables, unneeded raw outputs and superseded diagnostics are removed once
their measurements are recorded. Cleanup totals are in `HANDOFF.md`.

## Reuse search and every added production routine

Searches performed before implementation, repeated at review:

```sh
rg -n -i 'Christoffel|Ricci|Riemann|covariant|Einstein|dgbtrf|dgbtrs|dgbmv|banded' src tests eos Legacy_branches -g '*.f90' -g '*.cpp'
rg -n 'deriv_s_and_ss_1d|barycentric_diff_matrices|gauss_legendre|regrid_fields|integrate_profiles|p_at_e_dual|pe_at_h|plgndr' src tests eos -g '*.f90'
rg -n 'call (deriv_s_and_ss_1d|regrid_fields|rotation_solver|evaluate_neutral_constraint)|barotropic_enthalpy\(' src -g '*.f90'
```

New bodies and nearest existing owners:

- `stationary_metric_mod`: `prepare_stationary_point`(:23),
  `stationary_response`(:163), `linearized_ricci`(:285). Nearest existing
  `constraint_mod.f90:45–60` is a spatial Hamiltonian scalar;
  `ope_eq_mod.f90:163–185` is an axisymmetric scalar Laplacian. Neither
  computes 4D linearized tensor curvature or a perturbed Euler response.
  No existing connection/Ricci/Euler inversion body was found.
- `stationary_f_mode_mod`: `solve_stationary_f_mode`(:36),
  `project_stationary_trials`(:321), nested `surface_enthalpy`(:436),
  `uniform_background_enthalpy`(:451), `field_jets`(:460),
  `write_stationary_f_mode`(:468). These assemble the new physical system,
  surface residuals and output. They **call** existing `make_trial_functions`,
  `project_energy_conservation`, `find_projected_mode`, shared Brent,
  Gauss-Legendre, interpolation, EOS and LAPACK. `field_jets` only composes
  shared derivative matrices; it is not a new stencil. Existing
  `spin_derivatives_mod.f90:54–86` uses the global background grid/parity;
  it cannot represent these local sin^m angular matrices. The uniform
  enthalpy wrapper calls the single extracted Bernoulli body below.
- `neutral_constraint_mod`: `reset_neutral_reference`(:79),
  `accept_neutral_reference`(:122), `finish_neutral_constraint`(:128).
  Existing `evaluate_neutral_constraint` is extended, not duplicated.
  Existing shooting state routines own equilibrium coordinates; they have
  no physical mode reference, reconstruction or residual certification.
- `spin_updates_mod.barotropic_enthalpy`(:15) is **extracted** from
  `update_eos_and_velocity`(:245), whose spherical and rotating branches
  now call it; neutral uses the same body. No duplicate Bernoulli formula.

Shared extensions rather than new bodies: expose unchanged radial stencil
`ope_eq_mod.deriv_s_and_ss_1d:198` (existing callers77,153,178,376); expose
`regrid_mod.regrid_fields:168` and parameterize its field extent (existing
restart caller66,new four-potential caller132). Existing uniform9-point
`toolkit_mod.interp:186` cannot interpolate a nonuniform angular grid, so use
that shared regrid owner. `integrate_profiles:288`,
`gauss_legendre:55`,`barycentric_diff_matrices:175` remain numerical owners.
LAPACK adds only declarations DGETRF/DGETRS/DGBTRF/DGBTRS/DGBMV beside
existing DGESV; existing DPBSV requires symmetric positive-definite storage
and cannot serve this nonsymmetric operator. The existing `gamma_tab`
generation loop is parameterized in place, not copied.

All shared callers checked before edits: radial/regrid callers above;
rotation calls from MRcurve,scalar_burning,starting_model,1D h_c,1D r_ratio,
2D and final shoot refresh. Both physical residual routes are
`shoot_solver_2d_mod.f90:228` and `shoot_solver_1d_r_ratio_mod.f90:128`;
both use the common neutral owner. No non-neutral acceptance or tolerance
change was introduced. Test-only helpers added: `sample_velocity`,
`sample_fields`,`check_conformal_identity`, plus the physical/kernel test
programs and shell orchestration; nearest existing `test_utils` supplies
assertions and is reused. Evidence-only Node/Wolfram helpers are not runtime
dependencies or production modules.
