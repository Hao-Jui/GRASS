# Uniform product Green scheme with one-sided surface panels (stage A)

2026-11-23. Worktree `GRASS.wt/centre_green`, base `9b9d13d`, code commit `ba68265`. Brief
`~/.celephais/briefs/brief_centre_green_opus_20261122.md` with Continuation 1. Stage A only; stage B (EOS surface
moments) not built, because stage A misses more gates than G4.

**Verdict.** The centre defect is removed: the node-1 slopes of rho and alpha fall at order 2.6-4.2 on 101-801 instead
of 1.0, the central curvature constraint holds to 2e-7 at 401 instead of 1.85, and every barred global error is 1.7 to
3600 times smaller than native. But five registered bars miss: G1 (gama slope at 801 sits 1.5x and 3.4x above the
1e-10 floor), G2 (SLy order 1.54 on 401 -> 801), G3(c) (surface-band Lorenz ratio at 801 is 1.41x native), the G4
SLy M order on 101 -> 201 (1.47), and G5 (`brent_core` stop at audit N1 1601, and all eight equilibrium CI rows stop
the same way: on a rotating cut ray the new near-surface enthalpy carries 10-100x the native high-order content).
G6 passes for SLy and misses for N1. Branch: STOP, report; no second scheme.

## Scheme and code [M: built and run]

- Every power-kernel route goes through the patch's `green_product` (`spin_integration_mod.f90:300-339`): rho
  (n, 3), massless scalar (n, 3), gama (n-1, 4), omega (n-1, 5) and psi (n, 2; the route added after the patch base
  fa74c4d). The Bessel route uses the patch's `green_bessel` + `cumulative_green_integrals` (`:341-387`). Centre:
  panels 1-2 on nodes 1-4, the l = 0 source extrapolated in r^2, as in the patch.
- Surface: per ray, `prepare_surface_panels` (`spin_workspace_mod.f90:355-405`) locates s_* with the locator moved
  out of `surface_truncated_integrals` into `toolkit_mod.f90:784-806` (`surface_crossing`; the diagnostic calls it at
  `analysis_mod.f90:252` with its arithmetic and fatal stop unchanged; the Green split passes brent's `found` and
  clamps into [s_k, s_k+1]). A surface within 1e-4 DS of a node is on that node. `surface_increments`
  (`spin_integration_mod.f90:393-430`) replaces, ray by ray, the inner stencils of the two dry cells next to the
  surface by stencils starting at the first dry node, the outer stencils of the two wet cells by stencils ending at
  the last wet node, and splits a cut cell into wet and dry parts; the change is projected with the route's own
  angular weights (exact by linearity). No stencil crosses a ray's surface.
- Weight tables hold the three stencil positions d = 0..2 per cell (`compute_radial_product_weights`, `:249-294`);
  `checked_product_panel` (`:298-349`) takes an optional sub-interval for the cut cell; `cubic_interval_weights`
  (`:231-247`) is the patch's raw Gill-Miller loop factored out for the cut cell. Native factors `rad_left_rho`,
  `rad_right_gama`, `rad_ratio_s`, `rad_ratio_g` deleted (no other user). The patch's GREEN_PRODUCT_* prints dropped.
- Call sites of the shared split: `spin_integration_mod.f90:241,252,255,268,279,289` (one caller,
  `get_all_targets` at `:492`). Left alone and reported: `virial_grv2` (`:558-575` at the base, the same l = 0 outer integral with native
  weights across the surface); bh_toroid kernels (`core_mod.f90:199-252`, direct kernel sums, not the split).
- Reuse: patch bodies applied (spin_workspace, spectral_hub `gauss_legendre(refine)`, toolkit `barycentric_terms`
  public); the zero-context patch put two calls before `s2_geom` existed and two deallocations inside
  `allocate_workspace`, corrected by hand. New bodies: `surface_increments` (nearest: the dgemm projection at
  `:238`, which projects whole columns, not stencil-local per-ray changes) and `prepare_surface_panels` (locator
  reused; cut weights from `checked_product_panel`). Search: `rg -n -i 'surface_moment|surface_truncated|cut.?cell|
  surface_density_moments|surface_power_moments|brent_core|hermite_eval|checked_product_panel|barycentric_terms|
  gauss_legendre' src records/core/green_split_product.patch`.
- Test: `tests/unit/test_green_surface_panels.f90` (registered in `tests/CMakeLists.txt`): located surfaces (cut,
  on-node, dry ray) and exactness of the cut-cell product, raw and one-sided weights for a different cubic on each
  side, against 64-point Gauss-Legendre. [M] 14 passed, 0 failed.
- No Wolfram script: the design adds no derivation beyond quadrature exactness, which the unit test asserts against
  an independent rule; the centre order comes from `wolfram/green_product_centre.wls` (patch, unchanged).

## Set-up

Stars at MDIV 41, uniform GR, Legendre collocation, strict tolerance 1e-12 (`SHOOT_2D` + `FIX2='neutral'`, as the
earlier donors): N1_K100 and SLy_SRq spherical at e_c 2e15 g/cm^3; rotating N1 axis 0.80 at 2e15 (`rot`); audit
N1 at eps-bar 0.144384 (`n1a`, `rota` axis 0.80). Comparator: unmodified base `9b9d13d` built in `build-test/base`.
Wrong variant (G6): scratch copy with `prepare_surface_panels` returning before any surface (uniform panels across
every surface = attempt 2 ported), plus the bracket print. Drivers are disposable, under `build-test/harness/`.

## G0 known answer [M]

Base build: the eight equilibrium rows (`test_gr_uniform|constj|uryu`, `test_st_uniform|spherical`, `test_restart`,
`test_neutral_dispatch`, `test_gr_near_sphere`) 9/9 passed once. SLy_SRq 401 with the audit settings gives
M = 8.00242856141622e-2 against the recorded 0.08002428561416 (all 13 recorded digits). PASS.

## G1 centre parity: |dX/dr| r_e / |X(0)| at node 1 from the perturbation grid (stride 1)

| [M] Star, field | 101 | 201 | 401 | 801 | orders |
|---|---:|---:|---:|---:|---|
| N1 gama, native | 4.25e-1 | 2.07e-1 | 1.02e-1 | 5.08e-2 | 1.04 / 1.02 / 1.01 |
| N1 gama | 3.17e-7 | 7.22e-9 | 1.17e-10 | 1.52e-10 | 5.46 / 5.95 / -0.38 |
| N1 rho | 1.39e-6 | 7.58e-8 | 4.35e-9 | 4.79e-10 | 4.19 / 4.12 / 3.18 |
| N1 alpha | 1.51e-6 | 8.36e-8 | 4.83e-9 | 5.17e-10 | 4.17 / 4.11 / 3.23 |
| SLy gama | 2.22e-8 | 2.38e-10 | 6.35e-11 | 3.36e-10 | 6.55 / 1.91 / -2.40 |
| SLy rho | 1.00e-6 | 5.49e-8 | 3.26e-9 | 5.39e-10 | 4.19 / 4.07 / 2.60 |
| SLy alpha | 1.18e-6 | 6.48e-8 | 3.84e-9 | 5.75e-10 | 4.19 / 4.08 / 2.74 |

Native SLy and the other native fields fall at order 1.0 (0.313 -> 0.0373 SLy gama). [M] FAIL: gama rises from 401 to
801 to 1.52e-10 (N1) and 3.36e-10 (SLy), above the registered 1e-10 floor. Registered observation (frozen converged
801 state, one more application of the equilibrium map, `evaluate_axisymmetric_equilibrium_residual`): max|T(x)-x|
is 3.2e-14 (N1) / 2.6e-13 (SLy) in gama, and the gama slope moves from 1.52e-10 to 1.92e-10 (N1) and from 3.36e-10
to 6.83e-10 (SLy); rho and alpha move by 7-19 %. [P] A discretisation slope would be unchanged by one more
application at a fixed point; a change of 26 % / 103 % for a 1e-13 change of the field means the 801 gama value is
the arithmetic floor of the converged iterate, not a centre defect. STOP as registered.

## G2 central constraint: Lambda_2 (five-node R^2 fit of log B) against 4 pi e_0 / 3 = 8.37758

| [M] Own donor, stride 1 | 101 | 201 | 401 | 801 | orders |
|---|---:|---:|---:|---:|---|
| N1 native | +1.88 | +1.86 | +1.85 | +1.85 | — |
| N1 | +1.65e-5 | +1.83e-6 | +2.13e-7 | +5.64e-8 | 3.18 / 3.10 / 1.92 |
| SLy native | +2.20 | +2.18 | +2.17 | +2.16 | — |
| SLy | +1.97e-5 | +2.21e-6 | +2.68e-7 | +9.24e-8 | 3.15 / 3.05 / 1.54 |

Known answer: base 801 donor at strides 4 / 2 / 1 gives 8.68402 / 8.37760 / 23.83645 (N1) and 8.69874 / 9.38623 /
26.49199 (SLy), the recorded values. New 801 donor at strides 4 / 2 / 1: +5.8e-9 / -2.3e-8 / +5.6e-8 (N1),
+1.1e-8 / -3.1e-8 / +9.2e-8 (SLy). [M] <= 1e-3 at 401 passes by four decades; FAIL on the SLy order 401 -> 801 (1.54).
[P] the fixed-donor scatter of +-3e-8 to 9e-8 at 801 puts the 801 value at the fit's rounding floor.

## G3 fixed-mode Lorenz ratio (SLy_SRq, archived 801 mode, instrument of `centre_rows_test.md` C3 ported)

Region maxima of max|C| / max|grad h|. Known answer: base 1.315585e-2 / 6.520794e-3 / 3.246191e-3 (recorded values).

| [M] SDIV | centre native -> new | interior | surface band | exterior | shoulder |
|---:|---|---|---|---|---|
| 201 | 1.316e-2 -> 3.76e-4 | 7.93e-4 -> 8.03e-4 | 8.46e-4 -> 8.52e-4 | 7.68e-4 -> 7.74e-4 | — |
| 401 | 6.52e-3 -> 2.22e-4 | 4.44e-4 -> 4.49e-4 | 4.61e-4 -> 4.80e-4 | 4.42e-4 -> 4.45e-4 | 4.51e-4 -> 4.55e-4 |
| 801 | 3.25e-3 -> 7.52e-5 | 9.64e-5 -> 1.006e-4 | 3.22e-5 -> 4.53e-5 | 2.37e-5 -> 2.30e-5 | 3.21e-5 -> 4.62e-5 |

(a) centre max below the outside max at all three: PASS. (b) global max 4.80e-4 -> 1.006e-4, order 2.25: PASS.
(c) FAIL at 801: surface band 1.41x native (peak node 400, the last wet node), shoulder 1.44x; at 201 / 401 every
region is within 1.041x. The new peak is no longer at the centre (201: node 102, 401: node 200, 801: node 70).

## G4 globals against the 1D reference

References [M]: GRASS TOV (`sphere_mod` overlay, step r_is/2560000; /640000 for sensitivity) and OscillationTub
(scratch copy, GRASS tables converted with the earlier lane's converter; N1 needs a table floor of 1e5 g/cm^3,
4e-6 stops with "TOV surface radius cannot advance"). OscillationTub minus GRASS TOV: N1 M -8.8e-8, N1 R +8.8e-7,
SLy M -1.13e-6, SLy R +5.7e-8, all within 10 % of the smallest barred native error (1.49e-6): barred against
OscillationTub. Reference uncertainty for the floor rule = the larger of that difference and the TOV step
sensitivity (N1 R 6.0e-7, SLy R 1.54e-6): N1 M 8.8e-8, N1 R 8.8e-7, SLy M 1.13e-6, SLy R 1.54e-6.

| [M] Relative error | N1 M | N1 R | SLy M | SLy R |
|---|---|---|---|---|
| native 101 / 201 / 401 | -2.43e-4 / -5.98e-5 / -1.48e-5 | -3.34e-4 / -8.36e-5 / -2.09e-5 | +1.06e-3 / +3.10e-4 / +2.32e-5 | -2.80e-4 / -7.04e-5 / -1.71e-5 |
| new 101 / 201 / 401 | -8.12e-7 / -2.55e-7 / -4.05e-9 | +4.67e-7 / +4.58e-8 / +9.14e-9 | +4.93e-4 / +1.78e-4 / +9.60e-6 | -1.88e-5 / -4.80e-7 / +6.93e-7 |
| new orders | 1.67 / 5.98 | 3.35 / 2.33 | 1.47 / 4.21 | 5.29 / (floor) |
| straddling 101 / 201 / 401 | +1.20e-4 / +3.19e-5 / +8.38e-6 | +5.47e-4 / +1.39e-4 / +3.52e-5 | stop / +3.29e-4 / +3.79e-5 | stop / +4.82e-4 / +7.26e-5 |

All twelve magnitude bars pass (new / native from 0.57 to 2.7e-4). Orders: N1 M 101 -> 201 is 1.67 with the 201 error
at 0.97 of the floor (3 x 8.8e-8): floor-limited, marginally; SLy R 201 -> 401 floor-limited (both below 4.6e-6);
SLy M 101 -> 201 is 1.47, not floor-limited: FAIL (native 1.77 also below 1.8). Against GRASS TOV instead, the new
errors are N1 M -9.0e-7 / -3.4e-7 / -9.2e-8 (orders 1.39 / 1.90), SLy M +4.92e-4 / +1.77e-4 / +8.5e-6. Converged
new values at 801: N1 M 1.6243006451, R 11.964309035 km (OscillationTub R 11.964308957); SLy M 1.9886796007, R
10.428758228 km. Own-scheme 1601 reference not available (both 1601 solves stop, G5).

## G5 robustness

| [M] Case (new scheme) | Result |
|---|---|
| audit N1 axis 0.80, SDIV 65 | converged, 47 iterations |
| N1 2e15 axis 0.80, SDIV 101 / 401 | converged, 60 / 59 iterations |
| audit N1 spherical, SDIV 1601 | `brent_core: failed to bracket root` in `surface_truncated_integrals` |
| equilibrium CI rows (MPA1, SDIV 401), 8 rows | all 8 stop with the same message |
| not G5 rows: N1 2e15 1601 / SLy 1601 | same diagnostic stop / no convergence (dif ~3e-9 after 2000 iterations) |

Reproducer (straddling build, bracket printed): audit N1 1601 stops the same way; rotating 65 stops at k = 32
(s_k = 0.484) with wet-side fit coefficients c4..c8 ~ 1e-5; SLy 101 stops at k = 51. The new scheme passes rotating 65.
[M] At the 1601 stops (new and straddling) the last fluid node is s = 0.4999999995 with h - h_min = 3.5e-10 (new
N1 2e15: 5.2e-10): the surface is on that node. The degree-8 fit of the last nine nodes has c3..c8 = 1e-7..3e-8
against c1 = -1.75e-3; the first bracket end s_k (1 + 0.01) lies 8.5 DS beyond the last node, where T_8 ~ 1e6 makes
those coefficients dominate. [P] At 1601 this is the diagnostic's bracket, not a regression of the fields (the 801
globals agree with OscillationTub to 1e-8; the native 1601 fit was not printed).
[M] MPA1 CI row `test_gr_uniform` (axis 0.70, SDIV 401), instrumented copies of new and base: the stop is on ray 20
(k = 189, s_k = 0.47, h - h_min = 4.6e-4, surface inside the cell). Fit coefficients c3..c8 on that ray: base
-8.1e-8 / -1.9e-7 / 1.1e-7 / -4.4e-8 / 8.2e-9 / 3.2e-8, new -1.0e-6 / -1.3e-6 / 1.8e-7 / 3.2e-6 / 2.2e-6 / 3.3e-6
(c1 = -8.4e-3 in both). The new converged enthalpy on a cut ray carries 10-100x more high-order structure next to
the surface; the first bracket end (2.4 DS past the data, T_8 ~ 2e3) turns it into a lost bracket. This is a field
regression of the cut-cell panels (MPA1 tail power 1/(Gamma-1) = 1.71), not only the diagnostic's bracket.
[H] the cubic extrapolated from the wet nodes over [s_k, s_*] misrepresents a d^1.71 matter profile; stage B (EOS
moments of the matter in the cut cell) targets exactly this, but is barred by the branch rule.
[M] SLy 1601 non-convergence: the Green split's locator puts ray 1 on node 801 and node 802 on alternate iterations
(instrumented copy): brent finds the root on one iterate and misses the bracket on the next, and the fallback of
`prepare_surface_panels` (`spin_workspace_mod.f90:370`, `s_star = s_gp(k+1)`) then places the surface on the dry node.

## G6 wrong variant

Registered test: in at least one barred G4 row per star, |e_wrong| - |e_native| > |e_native| - |e_new|.
[M] SLy: R at 201 (4.11e-4 > 7.0e-5) and 401 (5.55e-5 > 1.64e-5): PASS (101 stops in the diagnostic).
N1: the straddling variant is worse than native only in R, by 2.14e-4 / 5.59e-5 / 1.43e-5, less than the new
scheme's margin 3.33e-4 / 8.35e-5 / 2.09e-5; its M is better than native: FAIL.

## Reported, not barred [M]

Iterations native -> new: N1 37 -> 40, SLy 43 -> 45 (401). Solve wall (loaded host, single runs) at 801: N1
0.088 -> 0.119 s, SLy 0.099 -> 0.123 s; rotating N1 401 0.117 s. Hamiltonian / momentum constraint norms: not
measured. Dirac quasi-radial F at 401 (Hz, native -> new): N1 943.081 -> 942.907 (-1.85e-4), SLy 1827.286 ->
1826.780 (-2.77e-4); H1 N1 4646.38 -> 4646.18, SLy 6767.28 -> 6766.55. Not compared with OscillationTub here.

## Test suite

Equilibrium rows (re-pin list): none can be re-pinned; all eight stop in `surface_truncated_integrals`
(`build-test/repin/*.log`). [M] Full suite once on the new build: 56 of 77 pass. Bracket stops (11): the eight
equilibrium rows, `test_m0_tangent`, `test_static_tide_refined`, `test_neutral_dispatch` (its shoot-stall refusal
case). Moved results (10): `test_dirac_qnm` (F moves -1.85e-4), `test_dirac_qnm_loose` (donor tolerance drift),
`test_dirac_qnm_unstable` (growth rate moves 3.9e-3), `test_m0_radial` (R_d against dM_b/dh of the
surface-truncated baryon integral), `test_nonradial_block` / `_rotating` (l = 2 f moves -3.5e-4 / -3.4e-4 Hz past
the pin), `test_potential_qnm_survey` / `_rational` (background dM/M -3.4e-7, archived root), `test_qnm_band_survey`
(F, H1 against pointwise), `test_qnm_sampled_roots` (Muller agreement), `test_quasiradial_block_rotating` (equator
Omega 347.659 -> 347.495, rdiff 4.7e-4 against tolerance 1e-4). No re-pins made (owner's landing decision).

## Resources [M]

| Job class | Wall | Peak RSS |
|---|---:|---:|
| Library + tests build (-j 2) | 62.5 s | 0.53 GiB |
| Equilibrium, SDIV 801 / 1601 | 0.3 / 0.3-7.8 s | 48 / 57 MiB |
| GRASS TOV r_is/2560000 | 33 s | 9 MiB |
| Lorenz replay 801 | 4.4 s | 1.23 GiB |

No swap growth attributable to the lane; one job at a time under `/tmp/GRASS-suite.lock.d`.

## Proposed rulings (branch STOP)

1. Do not land stage A. On rotating cut rays it roughens the near-surface field (MPA1: 10-100x larger high-order fit
   content), which stops every equilibrium CI row; the spherical gains (G1-G4 magnitudes) do not offset that.
2. If the owner wants the design pursued: stage B is the registered remedy for the cut-cell matter profile, but the
   branch rule bars it because G1-G3 also miss; that needs an explicit owner reopening. Separately, the shared bracket
   (brent from s_k + DS/2 by factors 1.01 of s) reaches 8.5 DS past the data at 1601 and should search only
   [s_k, s_k+1] with an in-cell fallback (the current fallback, `spin_workspace_mod.f90:370`, flips SLy 1601);
   this changes the diagnostic's root search, not its integral.
3. G1 / G2 801 values are at the arithmetic floor by the frozen-map observation; G3(c) is a measured 41-44 %
   increase of the surface-band Lorenz ratio at 801, consistent with item 1.

## Open / not checked

- Native fit coefficients at 1601 (not printed), so the 1601 stops are attributed to the bracket by inference only.
- Constraint norms; own-scheme 1601 reference; Wolfram confirmation of the cut-cell exactness (asserted numerically).
- Evidence: logs under `build-test/logs/` (ignored), drivers under `build-test/harness/`.

## Root search (Continuation 2)

2026-11-23, code `e23fa5b` on stage A. **STOP.** R0 misses its position bar (1.3e-8 against 1e-10, inside the base
root's own brent tolerance); R1 misses on rotating MPA1 rows, where the root is absent from the fit in the cut cell,
not missed. So stage A's near-surface roughness on rotating stars is the blocker, not the root search. R3 passes;
R2 passes only on its letter (zero `failed to bracket`; 7 rows stop at the new fatal message instead).

**Call sites.** `surface_crossing` (`toolkit_mod.f90`) is called by `surface_truncated_integrals`
(`analysis_mod.f90:253`, also tries the two neighbouring cells, fatal if none has a root) and `prepare_surface_panels`
(`spin_workspace_mod.f90:369`, cut cell only, `found`). Its `brent_core` call is the only search the locator feeds.
Untouched searches with their own locators: `perturbation_grid_mod.f90:85,265`, `eos_mod.f90:384,506`,
`brent_mod.f90:199,223`.

**Rule.** Same degree-8 Chebyshev fit of the last nine wet nodes. The root is accepted only where the fit changes
sign between the ends of [s_k, s_k+1], found by `brent_core` with that cell as its first bracket. Deviation from the
brief: dry nodes hold h = h_min (`spin_updates_mod.f90:341,347`), so no datum exists past s_k. The fit is evaluated
at most one cell past its data (two in the diagnostic's outer neighbour), against 8.5 cells before. Green-split
fallback when the cell shows no sign change: s_* = s_k + DS (h_k - h_min)/(h_k-1 - h_k), clamped to the cell.
It is deterministic and continuous in the nodal data. Snapping within 1e-4 DS is unchanged.

**R0** (root search alone on the base Green split, separate build with a root print) [M]: 9/9 equilibrium rows pass
with the existing references. Largest relative move of s_* per ray: gr_uniform 8.9e-9, constj 1.05e-8, uryu 8.7e-9,
st_uniform 9.8e-9, st_spherical 1.0e-9, restart 1.33e-8, near_sphere 1.05e-8. **FAIL** against 1e-10. brent stops at width 2·1e-8·|s| + 5e-13 (about 2e-8 relative, `brent_mod.f90`), so the
base root is only that precise and any change of bracket moves it within that width.

**R1** (stage A + root search; instrumented copy prints flips, fallbacks and the Hamiltonian norm) [M]:

| Case | Converges | Flips in last 20 calls | Fallbacks at end |
|---|---|---:|---:|
| audit N1 sph. 1601 | yes, 34 iterations (base 34), 0.209 s (base 0.164 s) | 0 | 0 |
| SLy_SRq 1601 | yes, 43 iterations (base 43), 0.252 s (base 0.201 s) | 0 | 0 |
| gr_uniform / gr_constj | yes, reference moved | 5 / 22 | 4 / 8 |
| st_uniform / st_spherical | yes (st_spherical passes) | 0 / 0 | 0 / 0 |
| gr_uryu, restart, neutral_dispatch, near_sphere | no: `no surface in the cut cell or its neighbours` | | |

**R1 FAIL.** The one discriminating observation, at the gr_uryu stop: ray k = 197 (s_k = 0.49), nodal h - h_min =
..., 5.34e-3, 2.51e-3, then the clamped 0, 0. The line through the last two wet nodes crosses at s_k + 0.86 DS. The
fit, sampled at 1001 points per cell, has no sign change in cells 196-198 (minima 2.5e-3, 7.1e-4, 7.1e-4): it turns
back up inside the cut cell. **Absent, not missed.**

**R2** (full suite once, clean build) [M]: 57/77 pass, zero `failed to bracket`.
- Stop at the new fatal message: gr_uryu, restart, neutral_dispatch, gr_near_sphere, m0_rotating_qnm,
  nonradial_block_rotating, potential_qnm_rotating.
- Moved results: gr_uniform (GH S3/M^4 -1.324305 -> -1.324544), gr_constj, st_uniform, static_tide_refined
  (k2 7.39012e-2 -> 7.39025e-2 against the frozen 1601 donor), and the stage-A list (Dirac trio, nonradial_block,
  potential_qnm_survey/_rational, qnm_band_survey, qnm_sampled_roots, quasiradial_block_rotating).
- No re-pins.

**R3** [M]: the G4 spherical M and R at 101/201/401 are bitwise equal to stage A; the G3 region maxima agree to
1.1e-8. PASS.

**Reported, not barred** [M]:
- Ray-20 fit on gr_uniform (k = 189), c3..c8: base -8.1e-8, -1.9e-7, 1.1e-7, -4.4e-8, 8.2e-9, 3.2e-8; new
  -1.0e-6, -1.3e-6, 1.8e-7, 3.2e-6, 2.2e-6, 3.3e-6 (same as stage A alone).
- Own-scheme 1601 references: N1 M 1.6243006739 Msun, R 11.964309033 km; SLy M 1.9886871987, R 10.428757576 km.
  Their difference from OscillationTub: +8.3e-8 / +6.4e-9 (N1), +5.4e-7 / +2.0e-7 (SLy).
- G4 against them, 101 / 201 / 401: new N1 M -9.0e-7 / -3.4e-7 / -8.7e-8, R +4.6e-7 / +3.9e-8 / +2.8e-9; new SLy M
  +4.92e-4 / +1.78e-4 / +9.1e-6, R -1.9e-5 / -6.8e-7 / +4.9e-7; native N1 M -2.43e-4 / -5.99e-5 / -1.49e-5, SLy M
  +1.06e-3 / +3.10e-4 / +2.26e-5.
- Hamiltonian L2 norm (`constrain_mod`), base -> new:

  | Case | Base | New |
  |---|---:|---:|
  | gr_uniform | 1.84e-3 | 0.113 |
  | gr_constj | 2.49e-3 | 0.295 |
  | st_uniform | 1.43e-3 | 4.6e-2 |
  | st_spherical | 1.20e-6 | 7.0e-2 |
  | near_sphere | 7.2e-5 | 4.9 |
  | audit N1 1601 | 3.1e-7 | 5.1e-8 |
  | SLy 1601 | 8.2e-7 | 1.3e-3 |

  gr_uryu and restart stop before the norm is computed. No momentum-constraint routine exists. [P] The norm
  worsens wherever the EOS has a crust or a non-integer tail power, spherical stars included; it improves only for
  N1, whose matter vanishes linearly.

**Resources** [M]: scratch builds 35-47 s, 0.56 GiB; equilibrium 1601 0.25 s, 67 MiB; full suite 579 s, 2.0 GiB;
one job at a time under the shared lock. **Not checked:** a tighter brent tolerance in both searches (the only route to the R0 bar); fit coefficients on the
other failing rays. Branch: R0 and R1 fail -> STOP, no further fix.
