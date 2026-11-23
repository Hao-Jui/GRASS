# QNM architecture refactor

Base `b78db87`, detached worktree. The named byte outputs are compared against this base in Part 1 and against the validated Part 1 build in Part 2.

1. Capture the Release CI-panel baseline for IL coefficients, IL and displacement survey rows, displacement windows, and the two sentinels. Reuse the prior drivers and the 23-row Taylor-2 selector.
2. Apply E1 (move the three tensor procedures), E3 (stored IL form admission), and E5 (evaluator headers). Compare the named outputs, gate the existing refusals and run the 23 rows. Complete Part 1 before opening Part 2.
3. Recheck the floor-slot and cache reach on Part 1. Apply E2 (dead floor slot and cross-call displacement LU state) and E4 (one raw derivative jet per cache entry). Compare the same outputs and run the same 23 rows.
4. Record the measured setup and survey times, byte results, code locations and scope. Keep only cited evidence in the two local commits.

## Part 1 source changes

E1 moves the bodies of `helicity_field_jets`, `metric_jets_from_units` and `classify_qnm_root` from
`qnm_mode_mod.f90:2712–2846` to `qnm_tensor_grid_mod.f90:682–816`. The 138 lines with their comments
have SHA-256 `bc6e544174d63565ec8874efcc8baef04e72600ed644c5ce22617a9abef94c07` at both locations.
No procedures added or removed. The existing bodies are the only implementations moved.

The base `rg -n -w 'helicity_field_jets|metric_jets_from_units|classify_qnm_root' -g '*.f90'` callers are:

| Procedure | Base caller locations |
| --- | --- |
| `helicity_field_jets` | `potential_qnm_mod.f90:1124,1831,1850,1869`, `qnm_mode_mod.f90:2785`, archived `il_bench_mod.f90:145` |
| `metric_jets_from_units` | `potential_qnm_mod.f90:1164`, `qnm_mode_mod.f90:2794`, archived `il_bench_mod.f90:171` |
| `classify_qnm_root` | `potential_qnm_mod.f90:2219`, `displacement_qnm_mod.f90:1234`, `test_qnm_tensor_grid.f90:129–130` |

The revision-pinned benchmark stays as archived. CMake source lists and Release `compile_commands.json`
contain zero entries for it. It was linked in the scratch copy recorded in `il_algorithm_research.md:8–13`.
[Callers, module dependencies and moved bytes](qnm_arch_steps_evidence/part1-source-proof.log)

Potential, displacement and Dirac each use the tensor grid and mode modules (`potential_qnm_mod.f90:15–20`,
`displacement_qnm_mod.f90:22–27`, `dirac_qnm_mod.f90:14–20`). Tensor grid uses precision, neutral results,
toolkit, stationary metric, perturbation grid, metric rows and locally parameters (`qnm_tensor_grid_mod.f90:2–8,36`).
Mode uses precision, neutral results, LAPACK, Chebyshev, spectral and toolkit modules (`qnm_mode_mod.f90:3–10`).
Neither imports the other. The grid test now imports classification directly from the tensor grid.

E3 uses the Cowling admission sequence on both coefficient routes (`potential_qnm_mod.f90:924–958`).
The shifted frequency is `lambda+ii*real(m_mode,wp)*Omega`. Both sequences form
`s = -ii*u(1)*shifted_lambda`, use `rigid_admission(s,kappa2)`, and set the slope to `-ii*u(1)`.
The old form sequence got `u(1)` and `kappa2` via `prepare_potential_point`
(`potential_closure_mod.f90:60–101,123`). The probe makes the same grid and quadrature calls at the same
background inputs and stores those two frequency-independent fields (`potential_qnm_mod.f90:1526–1538,1594–1597,1617–1622`).
E5 adds the route tables and Schur stage maps (`potential_qnm_mod.f90:849–855,1708–1712`,
`displacement_qnm_mod.f90:642–650`).

The N1 refusal fixture had set `setup%Omega = 0.3` after building a spherical cache
(`test_potential_qnm.f90:695` at base). Its two plausible admission outcomes were preservation through a later
pole check, or admission because stored `kappa2` was zero. The 101×6 probe found zero in both stored arrays.
At `omega=-0.59` the coefficient route returned status 0 with one LU, while its pointwise reference returned
status 6 with zero LU. The fixture now plants `kappa2=(0.02*u^t)^2` in the grid cache for that case and tests
for status 6 and zero LU at the same frequency (`test_potential_qnm.f90:685–707`).
[Refusal probe](qnm_arch_steps_evidence/part1-refusal-probe.log)

## Measurement scope

Release CI panel, gfortran 15.2.0, one runtime thread and `/tmp/GRASS-suite.lock.d`.
The build uses `-j 2` and CTest uses `-j 1`. The selector is the landing selector in
`il_taylor_cert.md:255` and `il_taylor_cert_evidence/landing-resources.log:295`, covering 23 rows with fixtures.
Input SHA-256 hashes, exact commands and comparison filters are in [commands.log](qnm_arch_steps_evidence/commands.log).

IL cases use SDIV 401, 8 angular quadrature nodes and MDIV 41. The setup driver serializes the same
coefficient arrays as `il_setup_guards_evidence/setup-capture.log:30–37`. MPA1 warms the equilibrium
from axis 1 through steps of 0.04 to 0.88. Each coefficient dump builds its signed setup directly. The MPA1
survey produces both signed branches through the production reflection route. The displacement driver reports
the root rows and `INCOMPLETE` window bounds at axis 0.80 on the same resolution.
The named sentinel files are the `test_gr_uniform` properties and the `ROTATING_*` rows from `test_m0_rotating`
with the CPU-time suffix removed. The base sentinel run passed 3/3. [Base CTest](qnm_arch_steps_evidence/base-sentinels.log)

Loaded single-run wall in seconds, with IL setup and survey clocks from the respective drivers. The MPA1 survey
shares the positive-branch setup with the negative branch. The displacement survey clock starts after equilibrium
and includes its trial setup.

| Case | Coefficient setup, base → Part 1 → Part 2 | Survey, base → Part 1 → Part 2 |
| --- | ---: | ---: |
| N1 sphere | 2.905038 → 2.880648 → 2.809395 | 31.393978 → 30.998984 → 32.227453 |
| MPA1 axis 0.88, +2 | 3.638340 → 3.580737 → 3.467904 | 45.363653 → 45.846655 → 46.572906 |
| MPA1 axis 0.88, −2 | 3.615928 → 3.510691 → 3.492951 | 24.291178 → 24.595502 → 25.257169 |
| SLy_SRq sphere | 2.851938 → 2.788974 → 2.761479 | 25.166695 → 25.172720 → 25.617916 |
| Displacement N1 axis 0.80 | — | 91.723000 → 91.647462 → 99.966601 |

[Base and Part 1 timings](qnm_arch_steps_evidence/part1-measurements.log) · [Part 2 timings](qnm_arch_steps_evidence/part2-measurements.log)

## Part 1 validation

Both signed MPA1 cases at `omega=-m*Omega` returned status 6, zero LUs, an unallocated pencil and a
nonfinite margin on base and Part 1. `rigid_admission` already refuses these points in the admission loop
(`potential_closure_mod.f90:215–219`, `potential_qnm_mod.f90:930–954`). The grid, quadrature and surface
reciprocal guards remain in their existing form stages.

Base → Part 1 `cmp` matched 934,783,744 coefficient bytes across the four IL setups, all IL root rows
(11 N1, 10 MPA1 +2, 8 MPA1 −2, 7 SLy_SRq), all 32 displacement root rows and the one incomplete
window `[0.3, 1.70456699245785637]` (status 5). Both sentinel files and all refusal rows match.
CTest passed 23/23 in 375.17 s, including the reach refusal cases.
[Byte comparisons](qnm_arch_steps_evidence/part1-compare.log) · [CTest](qnm_arch_steps_evidence/part1-ctest.log)

The E3 admission loop took 5.164 → 0.062 ms at `omega = 1.5 + 0.013 i` for the 401×8 N1 sphere.
The single loaded evaluation requested both derivatives and assembled the pencil with one LU on each build.
The measured admission saving is 5.102 ms per evaluation of these 4,808 fluid grid and quadrature nodes.
[Timings and resources](qnm_arch_steps_evidence/part1-measurements.log)

Part 1 source lines added/removed are E1 +151/−156 (138 moved), E3 +13/−8 (including the fixture)
and E5 +22/−13. New procedures 0, removed procedures 0.

## Part 2 source proof

The before locations in this section refer to Part 1 (`6b24a1c`). The sole `measure_survey_floor` caller
is `certify` at `qnm_mode_mod.f90:1286`, with three arguments and a one-element `floor` at line 1177.
The two reads of `admitted` are the mask assignment at line 2158 and positive-slot choice at line 2167.
The survey evaluation callback is bound at line 1944. Its only invocations omit `trial_slot` at line 797
or pass the floor slot at line 2170. That slot is always zero. Positive `prepare` slots at lines 1858
and 1962 select and transfer the Gram-admitted trial and are live. An explicit floor slot of zero still
distinguishes floor calls for the IL tally (`potential_qnm_mod.f90:491`) and synthetic checks
(`test_qnm_band_survey.f90:510,549`).

Displacement registers the callback at `displacement_qnm_mod.f90:160`, `test_qnm_band_survey.f90:88,116,121,127,146,396`,
and archived `displacement_survey.f90:59`. The direct call at `test_qnm_band_survey.f90:465` omits the slot.
The optional stencil can come only from the positive-slot branch at `displacement_qnm_mod.f90:1375–1390`.
Its state reads are the two allocation tests and the omega comparison at lines 1380–1383, plus the two
allocation-tested resets at lines 1296 and 1309. Its sole evaluator argument is at line 1388. Inside that
evaluator the optional stencil is tested at lines 758 and 832. Its aliased rows, row scales and factor
are accessed at lines 778,785,787–791,796–797,803–804,816–817,825–826,832. These accesses use the local
work object on every live call. The IL callbacks registered at `potential_qnm_mod.f90:147,213` likewise
always reach the selected trial. [All caller and field references](qnm_arch_steps_evidence/part2-source-proof.log)

Taylor-2 already removed `certification_derivative`. The other Taylor data are in `pencil` and `derivatives`
at `qnm_mode_mod.f90:150–157`. The `exact_jet` contains the separate analytic split. E4 maps the full
pencil and raw derivatives to planes 0, 1 and 2 of `entry%jet`, with `jet_order` holding the last valid plane.
The writer resets this order on reuse because the window and ray paths can clear `cached`
(`qnm_mode_mod.f90:1994,2034`). The cache growth copy at lines 811–815 carries the derived-type components.

| Access in `qnm_mode_mod.f90` | Before | After |
| --- | --- | --- |
| Writer, `sample_survey_pencil` | `entry%pencil = pencil`, then `entry%derivatives = reshape([first,second],[nt,nt,2])` or `reshape(first,[nt,nt,1])` when valid, lines 821–837 | `entry%jet(:,:,0) = pencil`, with valid `first` and `second` assigned to planes 1 and 2, respectively, lines 823–841 |
| Cache hit, `sample_survey_pencil` | `pencil = survey%cache(k)%pencil`, line 763 | `pencil = survey%cache(k)%jet(:,:,0)`, line 764 |
| Taylor, `certify` | `jet(:,:,0)=entry%pencil`, planes 1 and 2 from `entry%derivatives`, with `0.5_wp*` on plane 2, lines 1259–1263 | `jet(:,:,0)=entry%jet(:,:,0)`, `jet(:,:,1)=entry%jet(:,:,1)`, `jet(:,:,2)=0.5_wp*entry%jet(:,:,2)`, lines 1264–1267 |
| Hermite, `solve_hermite_models` | `jet(:,:,1)=entry%pencil` and `jet(:,:,2:)=entry%derivatives`, lines 1506–1507 | `jet=entry%jet` maps cached planes 0:2 to local planes 1:3, same `info%scale` products and `dlambda_dt` powers, lines 1510–1521 |
| Truncation, `append_roots` | `pencil(cols,cols)+dl*derivatives(cols,cols,1)`, then `+(0.5_wp*dl**2)*derivatives(cols,cols,2)` when present. Slope from raw first plus `dl*` raw second, lines 2120–2126. | `jet(cols,cols,0)+dl*jet(cols,cols,1)`, then `+(0.5_wp*dl**2)*jet(cols,cols,2)` when present. Slope from plane 1 plus `dl*` plane 2, lines 2123–2129. |

E2 reduces the floor stencil to one selected trial (`qnm_mode_mod.f90:2144–2178`). The displacement
evaluator builds local rows and shares its local LU across `U`, `U'` and `U''` within each sample
(`displacement_qnm_mod.f90:761–813`). Both callbacks evaluate the selected trial
(`potential_qnm_mod.f90:475–492`, `displacement_qnm_mod.f90:1348–1357`). E2 +49/−104 source lines, E4
+24/−21. New procedures 0, removed procedures 0.

## Part 2 validation

Part 1 → Part 2 `cmp` matched all twelve files again, including the four coefficient dumps, 36 IL root
rows, 32 displacement root rows, the displacement window, both sentinels and the refusal rows. This extends
the named byte identity back to `b78db87`. Both MPA1 corotation probes returned status 6 and zero LUs.
CTest passed 23/23 in 385.01 s. The forced-floor row still logged six floor calls and 25 survey calls.
[Byte comparisons](qnm_arch_steps_evidence/part2-compare.log) · [CTest](qnm_arch_steps_evidence/part2-ctest.log)

The largest sampled process-tree RSS was 1.641 GiB in the Part 1 displacement survey. Its base and Part 2
runs reported the same 49 LUs. The full CTest suite, Wolfram and the discrepancy-only three-frequency probes
were not run.
