# Neutral component implementation — 2026-11-13

Historical component record. The subsequent physical two-field solver and
current validation limits are documented in [physical_fmode.md](physical_fmode.md).
The unavailable-BVP statements below describe the earlier component landing.

Update: the owner subsequently approved the shared sound-speed cleanup;
both parameter panels are fixed and the derivative test now exercises full
reinitialization. See [cleanup evidence](sound_speed_cleanup.md). Earlier
test-only scope and 306-assertion results below describe the initial landing;
the follow-up passes 316 numerical assertions plus six refusal paths.

Baseline: `419fe5a`. Pure Fortran components now exist under `src/neutral/`,
with tests under `tests/neutral/`. This is an incomplete physical solver:
the Einstein-fluid metric boundary-value problem (BVP), physical f-mode
identification and stellar neutral benchmarks are not implemented. No critical
star, physical eigenfunction or physical-equation convergence result is claimed.
`neutral_constraint_mod.f90:22-39` reports this explicitly; `shoot_mod.f90:34`
refuses `FIX2="neutral"` before equilibrium initialization. Both existing FIX2
evaluation routes also call the common constraint, rather than falling through
to Kepler. All m=0 work remains deferred by the owner.

## Components and equation contracts

The existing modules retain ownership of backgrounds, EOS, grids and linear
algebra. No neutral-specific copies of those services were added. Modules use
the existing `wp`, two-space indentation, `_mod` names and `use ..., only:`
interfaces. Explicit CMake and Make source lists include the components in both
production and CI libraries. `neutral_m=2` was added to the tracked CI schema
and ignored local production panel; all other panel content was preserved.

`trial_functions_mod` reuses `toolkit_mod.plgndr` for SF Eq. 94:

\[
 U_{jk}=\bar r^{m+2(j+k)}\frac{P^m_{m+2k}(\mu)}{P^m_m(0)},\qquad
 \bar r=r/r_e,\quad m=2,3,4,5.
\]

Columns run with j inside k. The common harmonic normalization and radius
scale change basis coefficients, not the trial span. Grid values are supplied
by the existing grid owner; this routine does not construct another grid.

`energy_projection_mod` implements SF C33 for supplied fluid/metric responses.
With real amplitudes `U*cos(m*phi)`, `du^r=-vr*sin(m*phi)`,
`du^theta=-vtheta*sin(m*phi)`, `du^phi=vphi*cos(m*phi)`, define
`H=u^a u^b h_ab`, `T=g^ab h_ab`, `cs2=dp/de`, `sigma=m*Omega`. It computes

\[
 A_{ji}=\sum_x (e+p)dV\left\{
 U_j\left[U_i/c_s^2+\tfrac12(1+1/c_s^2)H_i+\tfrac12T_i\right]
 -\frac{v^r_i\partial_r U_j+v^\theta_i\partial_\theta U_j}{\sigma u^t}
 +\frac{m(v^\phi_i-H_i u^\phi/2)U_j}{\sigma u^t}\right\},
 \qquad G_{ji}=\sum_x(e+p)dV\,U_jU_i.
\]

The azimuthal term is positive. `dV` must already contain the coordinate
Jacobian, quadrature, the real azimuthal integral pi, and any hemisphere
reflection. Derivatives and velocity components are coordinate components.
Vacuum/zero-volume points are skipped, allowing zero sound speed there;
positive active-fluid sound speed, positive Omega and consistent units are
required. The operator is nonsymmetric. This kernel does not invert Euler's
equations or solve the metric response.

`f_mode_continuation_mod` calls shared LAPACK DPOSV, DGESVD and DGGEV. The
generalized eigenproblem `A*a=lambda*G*a` supplies a signed algebraic residual.
The supplied reference is matched against reconstructed `delta_U`, normalized
with `sum(weights*delta_U**2)=1`, with its phase fixed by reference overlap.
Gram consistency, rank loss, multiple null directions, ambiguous/poor overlap
and complex eigenpairs are rejected. An unrelated null does not force the
tracked branch residual to zero. The reported `null_residual` is
`norm(A*a)/(norm_F(A)*norm(a))`, not a local Einstein-fluid equation residual.
Neither this algebraic match nor a matrix singularity identifies an f-mode.

`spin_derivatives_mod.deriv_m_field` exposes the existing stencil/DGEMM kernel
without the spherical equilibrium shortcut. All former callers still enter
`deriv_m_sub`, which retains that shortcut. Callers checked before editing:
`deriv_m_vec`, `deriv_sm_vec`, and `spin_integration_mod` at lines 72-75, 84,
496. The new kernel requires MDIV>=2. Tests verify identical rotating-field
results and a nonzero nonradial derivative on a spherical background.

## Independent equation checks and remaining convention question

Sources: [Stergioulas & Friedman, gr-qc/9705056](https://arxiv.org/pdf/gr-qc/9705056)
and the [author-hosted published version](https://www.astro.auth.gr/~niksterg/papers/SF98.pdf).
An independent equation-only agent checked Eq. 94, C33, phases, Gram and
background mapping; it made no edits or builds. The Wolfram script
`wolfram/verify_neutral_projection.wls` independently verifies the complex
contraction, real azimuthal integral and generalized-pencil basis transformation.
Watchdog command:

```sh
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2 wolfram/verify_neutral_projection.wls
```

Output: `NEUTRAL_PROJECTION=PASS`; 4.07 s wall, 2.65 s total CPU,
267,485,184 B peak RSS, watchdog process-tree peak 242 MiB, zero swaps.
This checks the implemented projection, not the unimplemented metric BVP.

An unresolved reduced-metric convention needs an explicit derivation before
assembly. Literal Eq. 91 gives
`h_tt=-2*h*(exp(2*nu)-omega**2*exp(2*psi))` and
`h_tphi=-2*omega*h*exp(2*psi)`, with spatial diagonal entries `-2*h*g_ii`.
Substituting `w=-h` from Eq. 88 into the full definitions (48), (51), (57),
with `y=0`, instead gives a plus inside `h_tt` and positive `h_tphi`.
Eq. 89 also needs reconciliation with the chosen ansatz. Both paper versions
show the same Eq. 91. This is an unresolved ansatz/convention question, not a
verified error in the paper.
Update 2026-11-14 (wolfram/verify_sf_full_gauge.wls): Eqs. 48-57 equal the
first-order expansion of the line element Eq. 58, and with the gauge 71-74 and
the truncation 89-90 they give exactly the implemented tensor; the ratios of
Eq. 89 are omega-independent for that tensor and not for printed Eq. 91, which
differs by +4 h omega^2 e^{2psi} in tt and -4 h omega e^{2psi} in t-phi. Printed
Eq. 91 is inconsistent with the paper's own definitions; still no statement about
the authors' code. No mixed ansatz or metric operator was installed.
Reopen with a consistent two-field tensor ansatz, independently verified
linearized tt/tr equations and a matching published benchmark.

Background mapping checked in source: `nu=(gama+rho)/2`,
`exp(2*psi)=exp(gama-rho)*r**2*(1-mu**2)`, `omega=ww`, `alpha=alpha`;
`sqrt(-g) dr dtheta` becomes `exp(gama+2*alpha)*r**2 dr dmu`.
Use finalized units: `rotation_solver_mod.f90:107` already restores `ww` and
`omg` after iteration. The radial mapping weight agrees with
`analysis_mod.f90:104`; fluid support is selected at
`spin_updates_mod.f90:307-320`. These observations are not a tested physical
perturbation assembly. Odd-m angular factors require regularity treatment
before differentiating at the axis; current polynomial derivative tests do
not certify a higher-derivative odd-m metric assembly.

## Executed validation

Sequential builds used OMP_NUM_THREADS=1 and VECLIB_MAXIMUM_THREADS=1 in
isolated source copies, leaving the user's executable/output directories alone.
Estimated build peak <0.3 GiB, kernel arrays <0.2 MiB, symbolic peak <0.5 GiB
with 2 GiB watchdog cap. Preflight found 5480 MiB existing swap and a 09:36
Jetsam report; no memory-heavy physical solve or sweep was launched. Every
measured job below recorded zero swaps.

- Debug CMake built production, CI and test executables. The first five-test
  run exposed the test-lifecycle issue below: 4/5 passed. Build plus tests:
  20.78 s wall, 20.01 s CPU, 100,990,976 B peak RSS.
- After the targeted test correction, the derivative test passed 24 assertions.
  Nineteen unaffected/component CTests passed separately. The existing GR
  uniform integration test and its directory fixture passed 2/2: 0.53 s wall,
  0.54 s CPU, 22,757,376 B RSS.
- Fresh sequential Release Make `make -j1 all test-unit` passed all unit targets.
  The existing GR uniform regression passed all 16 values. `cmp Cont/properties.dat
  records/gh-fortran/fortran-properties.log` returned 0: byte-identical to the
  pre-neutral Release result, including GH outputs. Entire job: 29.06 s wall,
  27.37 s CPU, 133,496,832 B RSS.
- Final focused checks rebuilt the complex-pair correction in both builds:
  `ctest --test-dir build --output-on-failure -R '^test_neutral_'` passed 5/5;
  `make -j1 all test-neutral` passed 216 trial, 26 projection, 40 continuation,
  24 derivative assertions and six dispatch refusal paths. Total: 306 numeric
  assertions plus six refusal paths. Job: 5.06 s wall, 4.06 s CPU,
  112,427,008 B RSS. No numerical code changed after this check.

The projection test uses independent 32-point real-phi quadrature for each
m=2..5. Other cases cover basis changes, signed branch crossings, unrelated
nulls, phase/normalization, scalar/empty/malformed input, NaN/Inf, negative or
zero physical inputs, endpoint regularity, rank and overlap failures. Angular
tests use 3- and 9-point uniform, Legendre and Chebyshev grids. Failure paths
call `shoot_v2` without initialized EOS/grid, proving refusal precedes equilibrium
work. They do not test successful physical neutral shooting.

Reproduction with the usual local production panel (initialize from the CI
panel if absent), existing compiler, FFTW and BLAS/LAPACK dependencies:

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j1
ctest --test-dir build --output-on-failure -R '^test_neutral_'
ctest --test-dir build --output-on-failure -R '^(create_output_dirs|test_gr_uniform)$'
make -j1 test-neutral
```

Executed command scripts and unmodified numerical log content are retained
beside this record (log trailing whitespace normalized). Linux CI/sanitizer
execution, allocation exhaustion and other physical equilibrium combinations
were not run locally. CI now selects these five tests in both Release and
sanitizer jobs.

## Failures, discriminators and scope

The initial derivative test repeatedly called `initialize_theory`. Candidate
causes were new-test allocation ownership or shared teardown omission. Debug
bounds/allocation checks located a second allocation of `sound_speed` at
`tests/CI/para_panel.f90:278`; `deallocate_fields:291-317` omits that array in
both existing panels. Shared callers include initialization and regridding.
The scope question offered a shared cleanup fix or a new-test-only change;
with no response, the stated recommended assumption was used after allowing
time to reply. The test now allocates/deallocates only its grid arrays and
calls the existing `make_grid`; it passes all 24 assertions. The adjacent
At the initial landing, the shared cleanup bug was recorded without a fix.
The owner's later approval closed this omission in both panels; the follow-up
checks are in [cleanup evidence](sound_speed_cleanup.md).

The first manual GR integration runner omitted Cont/Res and failed opening
`./Cont/checkTOV.dat` at `sphere_mod.f90:195`. Reusing the existing CTest
directory fixture passed. No equilibrium code change was made for that setup
failure.

Independent review proposed the pencil `A=[[0,1],[-1e-30,0]], G=I` as a false
neutral. Native LAPACK returned zero ALPHAI, and continuation rejected it with
DEGENERATE/BRANCH_LOST for the two coordinate references: that particular
predicted false acceptance was refuted. A second discriminator,
`A=[[1,-1e-15],[1e-15,1]], G=I`, returned ALPHAI approximately +/-1e-15 and
the old tolerance incorrectly accepted packed eigenvector columns as real
modes (lambda=1, null residual 0.7071067811865475). Candidate causes were the
imaginary-part tolerance versus interface/rank handling; direct DGGEV output
isolated the tolerance. This was a real-mode classification bug, not an
observed false neutral root. `f_mode_continuation_mod.f90:89-90` now rejects
every nonzero ALPHAI, as required by the [DGGEV contract](https://netlib.org/lapack/double/dggev.f).
Both matrices are permanent tests. No additional eigensolver sweep was needed.

## Remaining physical implementation

Derive and verify the reduced Einstein-fluid metric BVP, Euler response,
centre/axis/equatorial and oblate free-surface/vacuum conditions. Assemble and
factor once per fixed background/m, reuse across trial RHSs, then connect real
responses to the tested projection. Keep the accepted physical branch fixed
through Jacobian/line-search probes and recompute the mode after final
equilibrium refresh. Match the f-mode from known Newtonian thresholds and
eigenfunction continuation, not a matrix null alone. Establish one published
Newtonian/relativistic benchmark with spatial and trial-space convergence,
local equation/conservation/boundary residuals and approximation defects
reported separately. This evidence is required before reporting a critical
star or expanding surveys. Reopen m=0 only after the requested m>0 completion;
the two distinct physical formulations remain one active plus one deferred.

## Closeout

`pgrep -fl WolframKernel` returned no output, exit 1 after symbolic checks.
`git diff --check` passed; no new file exceeds 1 MB. Removing the one added
`neutral_m` line reproduces both previous parameter-panel SHA256 hashes exactly.
No other local configuration changed. Project memory and HANDOFF were updated.

After saving evidence, removed the isolated Debug/Make source and build trees,
temporary log directory and downloaded paper PDFs: respectively 46,572,
11,260, 128, 372 and 608 KiB measured by `du -sk` (58,940 KiB total). Also
removed extracted paper text and disposable reproduction source/executables;
the tiny reproduction source is retained here, with permanent regression tests.
No repository build tree, user output or EOS data was removed. Retained logs
are small, so no bulky artifact compression was needed. The exact GR output
already exists in the earlier GH record. The original commands are in
`executed_commands.log`; rebuild before reusing their temporary build paths.
