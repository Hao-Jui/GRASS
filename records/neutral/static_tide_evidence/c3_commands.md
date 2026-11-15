# Continuation 3 evidence, 2026-11-14

All commands ran in `/Users/horay/ptmp/GRASS-statictide-20261114`.
`git rev-parse HEAD` initially printed `b10b620983f92f11d196786608a608e014b50d57`.
This was the accepted evidence-only continuation of base `e87e283`.
Every build/run had the same uncommitted `profile_path.diff` applied; it was
reversed before committing. Never run these worktree models without that patch.
Every numerical command used `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
OPENBLAS_NUM_THREADS=1` and the retained `run_guard.sh` around `/usr/bin/time -l`.
The guard's log is the first argument; its remaining arguments are the command.

## Commands and states

Base sources, before the prototype was applied:
```
cmake -B build-base -DCMAKE_BUILD_TYPE=Release
cmake --build build-base -j 2 --target physical_f_mode_driver neutral_polytrope_table
ctest --test-dir build-base -R '^physical_f_mode_relativistic$' --output-on-failure
```
The last command ran twice. `cmp` of the two outputs and the retained decompressed
base succeeded (`c3_base_cmp.log`). Base SHA256:
`05910cbc6079107e088eb65c567fdaa1b885c3fc820895d612e8ac1a767b4b0b`.

Each following state used `cmake --build build -j 2 --target
physical_f_mode_driver` and one `ctest --test-dir build -R
'^physical_f_mode_relativistic$' --output-on-failure`, then `cmp` against base.
Configuration changes used `cmake -B build -DCMAKE_BUILD_TYPE=Release`.

| State / single change | Observation | Logs (prefix c3_) |
|---|---|---|
| a: shared grid/assembly only, archived in state_a.diff | first difference line 5 char 287 | build_a_fixed, run_a, cmp_a |
| b: a plus density-response member, default 1, no multiply | identical to a | build_b, run_b, cmp_b |
| c: diagnosed full prototype | differs from a at line 8; base at line 5 | build_c, run_c, cmp_c |
| c with allocatable jet_map restored | identical to c: excludes this candidate | build_jetmap, run_jetmap, cmp_jetmap |
| shared grid only, original inline assembly and metric | identical to a: excludes assembly arithmetic | build_grid, run_grid, cmp_grid |
| instrument base and extracted grid arrays | only angular matrices and their background jets differ | build/run_*_arrays, array_comparison |
| original result%mu statements in common grid owner | still identical to a | build_component, run_component, cmp_component |
| same owner dummy VOLATILE | grid-only output byte-identical to base | build_volatile, run_volatile, cmp_volatile |
| full prototype plus that grid correction | coefficients restored; first difference line 10 char 1410 | build_final, full_identity, cmp_full |
| temporarily remove only the field-copy/K-selection block | full mode byte-identical to base | build_no_selection, run_no_selection, cmp_no_selection |
| retain K selection using a pointer alias and original h_field product statements | full mode byte-identical to base | build_alias, run_alias, cmp_alias |

The first failed state-a build was a harness construction error: a duplicated
PUBLIC declaration caused `ACCESS specification ... already specified`; the
declaration was corrected before its sole numerical run. No equations changed.

Array evidence: unformatted streams contained r, mu, wm, ws, identity, Dr, Drr,
Dt, Dtt, Dt0, Dtt0, radial_scale, potentials in that order, after background jets.
`c3_compare_arrays.f90` counted bit differences and maximum absolute differences.
Its two disposable 7,000,368-byte input dumps were deleted after the measurements.
`c3_grid_dump.diff` preserves the instrumentation, not a production alternative.

Assembly inspection, one build per source:
```
gfortran -S -O3 -march=native -ffree-line-length-none -fverbose-asm -Ibuild/ci_mod -Jbuild/c3-states SOURCE.f90 -o OUTPUT.s
```
`c3_rounding_asm.log` records base `fmsub; fsqrt`, extracted `fmul; fsub;
fsqrt`, then restored `fmsub; fsqrt` at `sn=sqrt(1-mu**2)`.
The separate local copy `metric_field=h_field` changed product-rule rounding;
retaining the same K branch and aliasing its field restores the remaining bytes.
No neutral density-response multiplication executes.

## Final validation

After the two rounding corrections and the accepted edge fixes:
```
cmake --build build -j 2
ctest --test-dir build -R '^test_static_tide$' -V
ctest --test-dir build -R 'neutral|physical_f_mode' --output-on-failure
cmp Cont/neutral_retained_base.dat Cont/neutral_relativistic.dat
ctest --test-dir build --output-on-failure
```
Logs: `c3_build_release.log`, `c3_tidal_gates.log`, `c3_neutral_gates.log`,
`c3_cmp_neutral_gates.log` (exit 0 and base SHA256), `c3_full_gates.log`.
`c3_love_bits.f90` compared the original analysis expression with the extraction
for 288 scalar cases (C=.01:.01:.32, y=-1:.5:3), all bit-identical:
```
gfortran -ffree-line-length-none -O3 -march=native -Ibuild/ci_mod records/neutral/static_tide_evidence/c3_love_bits.f90 build/libgrass_ci.a -framework Accelerate -L/opt/homebrew/Cellar/fftw/3.3.10_3/lib -lfftw3 -o build/c3_love_bits
build/c3_love_bits
```
`linearized_ricci` was extracted from base/current with `sed` and compared using
`cmp`: textual identity (`c3_ricci_cmp.log`). No references or tolerances changed.

Reuse searches, output in `c3_reuse.log` (original searches in `reuse.log`):
```
rg -n 'prepare_stationary_grid|solve_stationary_metric|solve_static_tide|match_static_tide_exterior|static_tide_exterior_pair|k2_from_surface_y|diagnose_static_tide' src tests -g '*.f90'
rg -n 'call (sphere|TOV|prepare_stationary_point|stationary_response)|function k2_from_surface_y|dgbcon' src tests -g '*.f90'
rg -n -i 'associated|legendre|plgndr|love|tidal|exterior' src/tool/toolkit_mod.f90 wolfram/verify_static_tide_limit.wls
```

| Added callable | Nearest existing body and reuse |
|---|---|
| prepare_stationary_grid | base stationary_f_mode_mod:96-155; moved once, neutral and tide call it |
| solve_stationary_metric | base stationary_f_mode_mod:195-267; parameterised fields/equations/RHS, one assembly and LU body |
| solve_static_tide | base solve_stationary_f_mode:38; forced Omega=0 first-integral problem differs from the neutral eigenmode |
| k2_from_surface_y | base analysis_mod:306-310; moved preserving operation order, removes sphere_mod:197-200 duplicate |
| match_static_tide_exterior | sphere surface formula cannot match at r>R; exterior equation in verify_static_tide_limit.wls:62; toolkit_mod:373 plgndr refuses x>1 and has no Q |
| static_tide_exterior_pair | extracted from the matcher's single P/Q body, shared with the diagnostic |
| diagnose_static_tide (test internal) | nearest matcher plus existing interp and radial derivative; calls the shared b/a ratio, no second match body |

The dgbcon addition is an interface to the existing LAPACK operation, not a new
condition estimator. Existing regrid_fields, field_jets, Gauss rays, regularity,
radial/angular stencils, geometry, Ricci, band scaling and LU remain shared.
Final source lines and limitations are in `../static_tide.md` and HANDOFF.
