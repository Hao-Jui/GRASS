# IL QNM Hermite training refinement

Base `f8b21111d164685828125a75252783a6ef88265f`. The first H2 training-residual refusal now interleaves the missing
Chebyshev–Lobatto nodes and refits once (`src/qnm/qnm_mode_mod.f90:1210–1247`). The default remains 9 samples and
the retry uses 17 total. Both fits use the same residual bar and successful cached jets. Only a second training-bar
refusal retains the training pencils for the native fit. Those entries are unchecked, have a zero `exact_step`, and
cannot supply the exact-frequency, condition-checked certification lookup (`qnm_mode_mod.f90:725–735,779–787,1863–1869`).

| Hermite refusal or unresolved condition | Code, `src/qnm/qnm_mode_mod.f90` | Handling |
|---|---|---|
| Invalid or refused initial true sample, including sample admission near a pole | 741–765, 1235–1236 | Native route |
| Inconsistent exact jets, fit failure, or failed H2/H1 enumeration | 1384–1385, 1422–1424, 1435–1446 | Native route |
| First H2 off-support training gap above bar | 1239–1245, 1429–1432 | Interleave and refit once |
| Second H2 gap above bar | 1241–1245, 1863–1869 | Native route with unchecked training pencils |
| H2 training gap above bar after a per-window append | 1248–1252, 1429–1432 | Existing native route and cache reset |
| Near-pole model candidate | 1481–1489 | Diagnostic, candidate handling unchanged |
| Polish refusal | 1086–1103, 1489 | Drop candidate |
| Certification refusal or unmatched guard proposal | 1276–1315 | Defer or use the existing per-window append |
| Refused later window sample, unresolved window | 1316–1337, 1894–1896 | Record incomplete window |

Production callers are the direct and reflected IL surveys (`src/qnm/potential/potential_qnm_mod.f90:147,212`)
and displacement (`src/qnm/quasiradial/displacement_qnm_mod.f90:161`). Test callers are in
`tests/qnm/test_qnm_band_survey.f90` and `tests/qnm/test_qnm_sampled_roots.f90`.

The edit adds zero functions. The reuse search was
```
rg -n -i 'call[[:space:]]+(hermite_band|solve_hermite_models|survey_qnm_band)|subroutine[[:space:]]+(segment_samples|sample_survey_pencil|chebyshev_lobatto_points)' src tests -g '*.f90'
```
The nearest bodies were the existing per-window appends, fit and pencil cache (`qnm_mode_mod.f90:1322–1329,1362,692`)
and the installed node generator (`src/tool/spectral_hub_mod.f90:121`).

## G1. MPA1 axis 0.88

| Sign | Roots | Classes changed | H2 samples | True samples | Cert. calls | Total LUs | Survey wall s, loaded |
|---|---:|---:|---:|---:|---:|---:|---:|
| +2 | 10 → 10 | 0 | 9 → 17 | 52 → 17 | 17 → 10 | 69 → 27 | 89.089 → 46.358 |
| −2 | 8 → 8 | 0 | 9 → 9 | 9 → 9 | 16 → 16 | 25 → 25 | 42.455 → 39.455 |

The base +2 residual was 1.275362235445895e-5 against 1e-5, and the refined residual was 2.200698516207606e-10.
The base −2 cost of 25 is the batch 1 result (`il_batch1.md:77`). The earlier study reported 31 including five
floor LUs. Floor LUs are zero for both signs here. The +2 cost passed the 32-LU bar. Its maximum complex relative
move was 3.01380858e-14, maximum Re gap divided by |ω| was 2.99339176e-14, and maximum absolute Im gap was
4.77329171e-14. The −2 root rows were identical. See `base-g1.log`, `final-g1.log` and `parity.log` in the evidence.

## G2–G3. Additional IL bands

| Model, all m = 2 | Roots | H2 samples | Sample / certify calls | Total LUs | Survey wall s, loaded | Named rows |
|---|---:|---:|---:|---:|---:|---|
| G2 N1 sphere | 11 → 11 | 9 → 9 | 9/18 → 9/18 | 27 → 27 | 47.037 → 47.267 | Byte-identical |
| G3 SLy_SRq sphere | 7 → 7 | 9 → 9 | 9/14 → 9/14 | 23 → 23 | 42.349 → 42.487 | Byte-identical |
| G3 N1 axis 0.80 | 17 → 17 | 9 → 9 | 9/27 → 9/27 | 36 → 36 | 61.649 → 61.783 | Byte-identical |

The first fit passed at 9 in all three cases. The residuals were 1.286464175196985e-12, 7.932287428638817e-13
and 6.907875170540463e-11. All `PQNM_` lines matched after excluding `PQNM_SURVEY_WALL` and `PQNM_SURVEY_SETUP`.

## G4. MPA1 axis 0.88, five initial samples

| Sign | First → refined training gap | Roots | Total LUs | Survey wall s, loaded | Max Re / abs. Im gap vs G1 base |
|---|---:|---:|---:|---:|---:|
| +2 | 1.498668e-2 → 1.517815e-6 | 10 | 26 | 52.351 | 2.18333e-13 / 1.58152e-13 |
| −2 | 1.039743e-3 → 4.231906e-8 | 8 | 25 | 39.979 | 8.92893e-15 / 1.17278e-13 |

Both initial fits exceeded 1e-5. Both refined fits passed at nine samples, with unchanged root classes and no
fallback. The nine-point refit uses existing row balancing for fits above the configured count
(`src/qnm/qnm_mode_mod.f90:1460–1461`). The additional diagnostics in `final-g4.log` include the existing later
passes. The twice-refused retention comparison uses the CI displacement fixture.

| Twice-refused CI fixture | No retention (`5bfad39`) | Retention (`a440e6e`) |
|---|---:|---:|
| Hits on retained training pencils | 0 | 6 |
| Total factorizations | 14 | 11 |
| Whole fixture wall s, loaded | 35.78 | 33.73 |
| Roots, node pair | 1, (0,0) | 1, (0,0) |
| Root ω | 1.109725020132904 − 2.988038119283879e-5 i | identical |

The hits were two requests each at both ends and the midpoint. Three of those requests would already have hit
the native cache after its first evaluations. Both fits exceeded the forced 1e-30 training bar, with gaps
3.883485431987383e-10 → 1.360681460387085e-13. The success check used a test-only 1.088545168309668e-12 bar
and accepted the second fit without new window nodes. The two comparison binaries used a scratch report at the
existing cache-hit branch. See `refine-ci.log`, `final-ci.log` and `parity.log`.

## G5. Displacement

| Model | Roots | Class changes | H2 samples | Total LUs | Survey wall s, loaded | Max Re / abs. Im gap |
|---|---:|---:|---:|---:|---:|---:|
| N1 axis 0.80 | 32 → 32 | 0 | 11 → 11 | 93 → 93 | 135.899 → 135.853 | 0 / 0 |
| N1 sphere, forced training refusal | 1 → 1 | 0 | 3 → 5 | 12 → 11 | 15.061 → 14.864 | 0 / 0 |

The axis-0.80 fit used the existing per-window samples. All named rows and root bits matched, including the
inherited incomplete window [0.3, 1.7045669924578564]. The base sphere fit and both final fits were refused at 1e-30.
The returned root bits matched, and the native route completed the only window on both builds.
The displacement probe's `PHASE_CALLS` vector is in setup, floor, sample, certification order. The scratch
print label listed the last three in the wrong order and was corrected in scratch. The measured counts were kept.

## G6. Tests by reach

| Selected rows (`tests/CMakeLists.txt`) | Tests |
|---|---:|
| `test_potential_qnm`, `_survey`, `_survey_rational`, `_rotating` | 4 |
| `test_qnm_sampled_roots`, `test_qnm_band_survey`, `test_displacement_survey_loewner`, `test_displacement_qnm`, `test_m0_rotating_qnm` | 5 |
| `test_dirac_qnm`, `_loose`, `_unstable`, `_spectrum` | 4 |
| `test_quasiradial_block`, `_rotating`, `test_nonradial_block`, `_rotating`, `_off` | 5 |
| `test_gr_uniform`, `test_m0_rotating`, `create_output_dirs` | 3 |

`ctest --test-dir scratch/ctest-final -V -j 1 -R "$selection" -FA '^NeutralEOS$'` used the batch 1 reach list.
The generated descriptors point to the corresponding executables and use the scratch working directory. The
base used only the two sentinels and `create_output_dirs`. The EOS fixture was supplied by the matching tables.
The survey fixture passed all 42 checks, including both new paths (`tests/qnm/test_qnm_band_survey.f90:387–430`).
CTest passed 21/21 and the base sentinels passed 3/3. Both `cmp` checks passed for `test_gr_uniform` properties
and `test_m0_rotating` solver rows with CPU time stripped. CTest wall times were 54.66 s for the base subset
and 394.78 s for the final selection.

| Failing or marginal numeric pins | Old value | New value | Bar | Proposed ruling |
|---|---|---|---|---|
| None | — | — | — | — |

## Reproduction and resources

Build inputs were `git archive f8b2111` in `scratch/base_src` and the detached worktree. Each used
`cp tests/CI/para_panel.f90 src/para_panel.f90`, `cmake -B build -DCMAKE_BUILD_TYPE=Release` and
`cmake --build build -j 2 --target …`. Both linked the existing test drivers against their own `libgrass_ci.a`.
All jobs were serial under `/tmp/GRASS-suite.lock.d`, with `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`
and `OPENBLAS_NUM_THREADS=1`. All walls are loaded-host observations. `resources.log` preserves commands,
CPU and wall times, macOS `time -l` process peaks and sampled aggregate RSS. The archive build's timer was
denied its `kern.clockrate` query and recorded 35.02 s wall and 51.41 s CPU without a peak. The first
scratch link looked for `test_utils.mod` in `ci_mod`; the compiler's `-J../mod` and the file on disk identified
`build/mod` as the required include. The corrected link and first timed run succeeded.
First measured RSS peaks were 567,541,760 B for the build, 1,984,675,840 B for IL, 1,152,860,160 B for the CI
fixture, and 3,763,798,016 B for displacement. The overall peak was 3,776,577,536 B, below 10 GiB.

The IL driver is `tests/qnm/test_potential_qnm.f90` with its public Hermite report fields printed in scratch.
Run `potential_survey NAMELIST survey` with the study's `mpa1_axis088.nml` and `n1_sphere.nml`. G4 uses the
same MPA1 input with `survey_hermite_samples=5`. G3 uses the stored `SLy_SRq` sphere at `e_c=2e15`
(`tests/qnm/dirac_qnm_sly.nml:2–3`) and N1 at `e_c=2e15`, `survey_axis=0.80`, `survey_measure=T`,
advancing by 0.04 from the sphere. Both use `m=2`, `[0.3,11.5]`, spherical trial list `8,1,6,1`.
G5 uses the archived displacement payoff driver from `il_batch1.md:53–54`, moving its MDIV 21 input to MDIV 41.
The refusal control transposes the archived CI band's `[0.8875,1.475]`, three points and 1e-30 bar to that grid.
G1–G5 all used 401×8, MDIV 41. The retention fixture uses the existing CI input (201×6, MDIV 41).

The physical gate logs and CTest output are in `il_hermite_refine_evidence/`. `parity.log` records the
one-to-one frequency and node comparisons and byte checks. Survey walls exclude the background solve.
The checksums of the read-only MPA1_SR, N1 and SLy_SRq inputs were `3f4045ae10275f3d3e6e3c17954d6672`,
`672a8a1fbbd060f0ac746c7d63fa1c2d` and `ce6cc60a31ca995b20888d2f55ba76ce`.

Pins, tolerances, panel defaults, guard, certification and the incomplete-window rule remain at the base definitions.
The withheld-proposal attack from `il_loewner_survey.md:163–167` was left as recorded. No quiet-host timing repeats,
additional resolutions, branch or push. `HANDOFF.md` is left for the dispatcher.
