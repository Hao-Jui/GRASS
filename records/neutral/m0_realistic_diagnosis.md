# Tailed MPA1: relabelling defect established; first-law attribution incomplete

2026-11-16. Diagnosis only; 401 × 41 points. Archive `6a3b554c1a314e4df55fa4039a9d6e256bd58e75`; anchors refer to that HEAD.
**Measured:** D explains the additional baryon-derivative miss. C and B do not
explain the sequence first-law gap; A has a source-quadrature discrepancy,
but its contribution to that gap is not established. Stop under the registered
“no single candidate explains the size” rule; no further runs or production fix.

The owner accepted the reproduction after correcting the brief's pre-tail N1
reference: 21/21 checks; first-law gaps 4.7452e-6, 5.2571e-4, 2.0483e-5.
MPA1 reproduced all 43 reference diagnostic lines: R_d gaps 0.15978, 0.037671,
0.12664; first-law gaps 0.0065101, 0.014374, 0.0021609; root/max-M_b separation
0.021980. See `m0_realistic_evidence/astra_reproduction.log`. No reproduction repeated.

## D: discrete relabelling, not the surface limit

**Measured:** `solve_radial_neutral`, `src/neutral/axisymmetric/radial_neutral_mod.f90:120–126`,
uses grid metric slopes to map the tangent to fixed physical radius.
`radial_baryon_compatibility` at `:179` uses `(dn/dH) delta H`, and `:191`
integrates it. These separately discretised operations do not preserve the
continuum relabelling identity across the unresolved density/stiffness feature.
This confirms on the tailed EOS the pre-tail hypothesis in `m0_radial.md:111–117`.

Let a=delta r_e/r_e, m=(delta_E−delta_s)/a, R_s=R(delta_s)+3aM_b,
and G be the directional derivative of production `mass_radius` along the tangent.
R_d−R_s=a[R(m)−3M_b] closes within 6.8e-16 M_sun. Derivative entries below
are M_sun per unit central log enthalpy; densities are in g/cm^3.

| Background | R_d−R_s | R_s−G | G−sequence M_b' | R(m)/3−M_b (M_sun) |
| --- | ---: | ---: | ---: | ---: |
| 1.6e15 | −0.138000887 | +1.24908e-7 | +1.70038e-6 | +0.0943801550 |
| 2.2e15 | +0.0325374922 | +1.11281e-6 | −2.18874e-6 | −0.0282787550 |
| 2.9e15 | −0.0602980318 | −1.05996e-6 | −1.45593e-6 | +0.0651873086 |

**Mechanism inferred from the closed measured split:** the pointwise EOS chain
slope `(dn/dH) H_s` differs from the grid slope D_s n. Its weighted contribution
to R(m)−3M_b is (0.263032, −0.0735280, 0.237941) M_sun; the remaining discrete
integration-by-parts contribution is (0.0201083, −0.0113083, −0.0423793).
Their sum closes within 5.9e-15; the mass-quadrature mismatch is below 5.4e-15.
Within stencils spanning H=0.02551, the chain contribution is
(0.296144, −0.0937206, 0.202556); elsewhere (−0.0331120, 0.0201927, 0.0353853).
Thus the feature dominates; it is not the entire discrete error.

**Falsifier checked:** a large R_s−G, surface contribution, or failure of the
node sum would defeat this attribution. R_s−G is at most 1.12e-6; the actual
surface contribution to R(m) is at most 1.99e-10 M_sun. N1 gives
|R_d−R_s|≤2.60e-7 and |R_s−G|≤5.17e-9. Its surface term (0.0240–0.0286)
is retained: dropping all surface terms is not a valid repair.
Surface EOS handling at `radial_neutral_mod.f90:229–235` is not the MPA1 cause.

**Measured table identification:** raw `eos/MPA1.dat` file lines, including header:

| Adjacent lines | H interval | secant d ln p/d ln n | secant dp/de |
| --- | --- | ---: | ---: |
| 5183–5184 | 0.0254226851–0.0254541135 | 1.35692000 | 0.00630228 |
| 5184–5185 | 0.0254541135–0.0254923944 | 1.64931386 | 0.00767932 |
| 5185–5186 | 0.0254923944–0.0255730225 | 3.44600010 | 0.0161683 |

This is the same stiffness feature as the dispatcher's H=0.02551 EOS-chain
maximum (`eos_chain.log:18`, not rerun), far above the tail join H=1.04365e-6,
Gamma_tail=1.58425. The 5e-4 pointwise chain-check error is distinct from this
spatial discrete-chain error. No EOS table-handling defect is established.

## Sequence-only defect: measured split, remainder unassigned

**C measured:** matched central steps 1e-5 and 5e-6 give relative first-law gaps
(0.00651235, 0.0144043, 0.00215763) and (0.00651258, 0.0144132, 0.00215621).
No enthalpy-clamp switch occurred. Table-interval switches count (4,3,4) at
1e-4, (1,0,0) at both smaller steps; one-sided slopes approach central values.
`tests/neutral/test_m0_radial.f90:73` overwrites M' with the 1e-4 slope, while
`:109` uses M_b' at 1e-5. Its signed contribution to M'−E M_b' is
(+1.198e-6, −1.400e-6, −0.897e-6). Halving the matched step changes that residual
by (−1.150e-7, +3.784e-7, +3.965e-7). C/reporting cannot explain its size.

**B measured:** on identical saved fields, interpolate the smooth metric with
production `interp`, recover H from Bernoulli, and evaluate production EOS calls.
Integrate both M and M_b with 8/16-point Gauss panels split at every grid node
and EOS enthalpy knot, unlike the nodal-integrand rule in
`surface_truncated_integrals`, `src/core/analysis_mod.f90:256–269`.
N1 masses agree with production within 1.42e-9 M_sun. MPA1 8→16 changes masses
by ≤8.17e-11 and the first-law residual by ≤3.43e-8 M_sun per unit H_c.

| Background | Matched production M'−E M_b' | Independent result | Independent relative gap | Change in M_b' |
| --- | ---: | ---: | ---: | ---: |
| 1.6e15 | −0.00351239406 | −0.00349012428 | 0.00655881 | −0.0115166 |
| 2.2e15 | +0.000674040534 | +0.000645424523 | 0.0141367 | +0.00196243 |
| 2.9e15 | −0.000594467333 | −0.000606065587 | 0.00219138 | −0.00179698 |

**B-only falsifier checked:** independent integration does not restore the first law.
Every fitted surface snaps to s=0.4999999995 (`analysis_mod.f90:264`);
reevaluating EOS from stored H changes original nodal M_b by exactly zero,
excluding the `rho_0=n0_at_e(energy)` route at `:458` as this discrepancy's source.
The independent continuation is an interpolant, not a higher-resolution solution.

**A measured, attribution incomplete:** freeze saved fields and replace only the
matter-source quadrature in `spin_integration_mod.f90:160–168,223`;
weights come from `spin_workspace_mod.f90:60`. Reuse `build_source_terms` and
retain nonlinear metric-source terms. Native-grid reconstruction matches production
within 7.11e-14; matter extraction within 3.06e-12 relative. Central-state maximum
rho-target changes are (3.56e-5, 1.05e-4, 8.99e-5); N1 already gives
(1.88e-5, 1.86e-5, 1.82e-5). MPA1 8→16 target changes are <2.88e-11.
The asymptotic source-moment derivative minus E M_b' changes from
(+0.00319152, −0.000690830, +0.000471432) to
(−0.00414052, +0.000537576, −0.000687436); it does not close the Komar remainder.
N1 also has a nonzero source-moment discrepancy: this test cannot assign the
remaining first-law error to A. No corrected equilibrium was solved.
The log's `crust_closure` hard-cut diagnostic has unequal boundary weights and
is excluded from evidence; the full-source comparison is unaffected.

## Commands, checks, limits, proposal

N1 calibration preceded MPA1 for each mode, in private `run-n1` / `run-mpa1`.
Key output and recipe: `m0_realistic_evidence/astra_diagnosis.log`.

| Command (each prefixed `/usr/bin/time -l gtimeout 540`) | Key output | Decision |
| --- | --- | --- |
| `../build/astra_diagnosis input.nml sequence` | `C_SUMMARY`, matched/half gaps | Removes C as dominant at tested steps |
| `../build/astra_diagnosis input.nml baryon` | `D_SPLIT`, `D_NODE_SUM`, `TABLE_FEATURE` | Establishes D; checks surface/node falsifier |
| `../build/astra_diagnosis input.nml integrals` | `B_SLOPES`, remaining gap up to 0.01414 | Removes B-only |
| `../build/astra_diagnosis input.nml green` | `A_GREEN`, `A_FIRST_LAW` | A discrepancy real; first-law attribution open; stop |

Manufactured polynomial integration, cubic finite difference, relabelling, and
Green-kernel checks err ≤1.39e-13. One private harness assertion rejected a
1.1e-16 central H increase; changed to a 64-epsilon comparison, then N1 passed.
No EOS-chain rerun, 801 run, new root search, production edit, or symbolic calculation.
Not established: unique first-law cause, interpolation-error bound, resolution law,
or whether removing this one stiffness feature alone repairs the full physical solver.

**Smallest proposal, not implemented:** use R_s for the radial compatibility scalar,
calling existing `radial_baryon_compatibility` on the fixed-s tangent and adding
3aM_b with the same production mass functional. Retain the Eulerian map for local
rows. This targets D only; first-law repair is unproven. Separately pair matched
test slopes using existing `family_slopes`; its effect is small.

Production functions added: none. Disposable additions: `set_energy`, `pack_state`,
`load_state`, `save_state`, `read_state`, `sequence_observation` wrap the test harness
(`test_m0_radial.f90:201`) and pack/unpack/EOS calls; `baryon_split` wraps
`radial_baryon_compatibility`; `manufactured_check` supplies analytic checks.
`cell_integrals`, `smooth_enthalpy`, `enthalpy_residual`, `integral_observation`
reuse `interp`, `brent_core`, `gauss_legendre`, EOS and mass bodies; nearest existing
`surface_fitted_quadrature` (`stationary_f_mode_mod.f90:395`) lacks EOS-knot panels.
`green_from_samples` permits off-grid sources unlike `green_rho` (`:283`);
`sampled_matter_source`, `green_observation` call existing source/target bodies.
Search: `rg` across src/tests/records for quadrature, integration, family slopes,
and relabelling; exact definition search and private changes are in the evidence.

Numerical jobs: <65 MB RSS, <9 s wall, zero swaps; builds <296 MB, -j1.
System Swapouts stayed 1945205. Cleanup/file counts are in the evidence log.
Earlier reproduction packaging collided with concurrent commit `878d01c`;
this resumed record/evidence use one explicit-path add-and-commit.
