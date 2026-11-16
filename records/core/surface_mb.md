# Surface-truncated baryon-mass quadrature in mass_radius

Date 2026-11-15. Brief `~/.celephais/briefs/brief_surface_mb_opus_20261115.md` with its
continuation (concerns 1-6 answered; refusal rule changed to >= 4 fluid nodes). Owner ruling:
surface-truncated M_b integral everywhere, including analysis_mod. Start HEAD 9a7d910 (acceptance
read at b05936c; only docs commits in between). Lane commits: 5a41d5a (analysis change), this
record, then test de-duplication and reference re-pin (below as they land).

## Design as built

`src/core/analysis_mod.f90`.
- `mass_radius`: the 8-column mu stage is unchanged; its columns 2 (baryon) and 6 (masked baryon,
  mass_s) are kept per node in `baryon_integrand(SDIV,MDIV,2)`, multiplied by `mass_weight`, and
  integrated ray by ray by `surface_truncated_integrals`, then over mu by `integrate_profiles`
  (Lobatto weights). The s-stage of M, M_p, J, T keeps the full-grid d01gaf rule on the same
  columns (only re-indexed 1..5; d01gaf runs per column, toolkit_mod.f90:313-318).
  `mu_results(2)` and `(6)` are still computed and no longer used.
- `surface_truncated_integrals(values, fluid, results)` (new, module level). Per ray j: k = number
  of fluid nodes (rho_0 > 0); error stop if k < 4, or if the fluid nodes are not 1..k with a node
  beyond. The enthalpy minus enthalpy_min on the last n_fit = min(k,9) fluid nodes is interpolated
  by `cheb_std_base` (degree n_fit-1, square system); `brent_core` (guess s_k + DS/2, scales 1.01,
  tol 1e-12, as stationary_f_mode_mod.f90:418-419) gives s_* on that polynomial. Nodes
  [s_gp(1:k), s_*] with zero integrand at s_* go to `integrate_profiles` (d01gaf accepts monotone
  non-uniform abscissae, nag_compat_mod.f90:42-48). s_* within 1e-4 DS of node k or k+1 is taken on
  that node (precedent radial_neutral_mod.f90:230), which reproduces the node set
  1..count(s_gp <= S_E) of the old test replica on nonrotating rays.
- Reused, not moved: d01gaf / integrate_profiles, brent_core, cheb_std_base / cheb_get_val_point
  (analysis_mod already used cheb_mod). Internal procedure as brent_core argument follows
  stationary_f_mode_mod.f90:419.
- Not reused: `surface_fitted_quadrature` (stationary_f_mode_mod.f90:392-453) needs the regridded
  potential jets of neutral `prepare_stationary_grid`, evaluates the uniform-rotation GR first
  integral (:455-462: no sphi, const_j or uryu terms) and resamples the integrand on Gauss nodes,
  so the nonrotating result would not reproduce the node-truncated rule (check 1).
- Search for an existing body (by operation): `rg -n "integrate_profiles|surface_fitted_quadrature|
  truncated_baryon_mass|brent_core|last_fluid|n_fluid *=" src tests`. Nearest: the test replica
  tests/neutral/test_m0_radial.f90:204-215 and radial_neutral_mod.f90:209,223 (truncation at the
  node count(s_gp <= S_E): nonrotating only).

Order. Mu first then s, or s first then mu, is the same tensor-product sum (both stages linear).
Old rule: each ray's integrand has a kink at s_surf(mu_j) (energy and rho_0 clamped to zero,
spin_updates_mod.f90:318-329), crossed by d01gaf's 4-point stencils: O(h^2), also with the kink on
a node (nonrotating). New rule: O(h^4) per ray for N=1 (integrand linear in s_* - s at the
surface), the mu stage acting on smooth ray integrals (spectral below mass shedding). Surface
location: extrapolation error O(h^n_fit) with n_fit = min(k,9), so a ray with 4 <= k < 9 fluid
nodes keeps the O(h^4) ray rule with an O(h^(k+1)) location term (k >= 4 gives at least h^5);
brent_core's relative floor 2e-8 |s| (brent_mod.f90:16, :106) bounds the location error by about
1e-8, i.e. <= |f'| 1e-8 DS per ray. Rule limited by crust resolution for tabulated EOS (not barred).
Truncation at s_e alone would have fixed only nonrotating models (each off-equator ray keeps its
kink inside [0, s_e]; equatorial Lobatto weight 1/(MDIV(MDIV-1)) = 6.1e-4 at 41).

## Check 1: known answer, nonrotating N=1 K=100, e_c = 2.0e15 g/cm^3, MDIV 41 (once)

Disposable Fortran driver (scratch, not committed) linked to build-surface/ref (start HEAD) and
build-surface/new (5a41d5a): `surface_mb_driver poly <SDIV> 41 1.0`; replica = copy of
test_m0_radial.f90:204-215.
| SDIV | new M_b [Msun] | replica | rel gap | old M_b | new - old (rel) | M |
| --- | --- | --- | --- | --- | --- | --- |
| 201 | 1.781535013406775 | 1.781535013406775 | 0 | 1.781246531103918 | 2.88e-4 (1.62e-4) | 1.623993101410919 |
| 401 | 1.781674575153781 | 1.781674575153782 | 4.9e-16 | 1.781602445848799 | 7.21e-5 (4.05e-5) | 1.624233728023679 |
| 801 | 1.781709271115133 | 1.781709271115133 | 0 | 1.781691238271565 | 1.80e-5 (1.01e-5) | 1.624293737133221 |
Bar (replica identity <= 1e-12 relative): PASS at all three. Resolution differences of the new
M_b 1.396e-4, 3.470e-5 (ratio 4.02); old M_b 3.559e-4, 8.879e-5 (4.01); M 2.406e-4, 6.001e-5
(4.01). The registered outcome: the remaining ratio 4 is common to M (unchanged rule) and the new
M_b, i.e. it sits in the fields (the solver's Green sources use full-grid d01gaf weights across
the same kink, spin_workspace_mod.f90:60); not attributed further.

## Check 2: rotating order, uniform, axis 0.8, same EOS and e_c (once; reported)

| SDIV x MDIV | old M_b | new M_b | new - old (rel) | M |
| --- | --- | --- | --- | --- |
| 201 x 21 | 1.929884384362050 | 1.929932032374735 | 4.76e-5 (2.5e-5) | 1.758439635669835 |
| 401 x 41 | 1.929600736817387 | 1.929600626313082 | -1.11e-7 (-5.7e-8) | 1.758191150041902 |
| 801 x 81 | 1.929583921168008 | 1.929583529204022 | -3.92e-7 (-2.0e-7) | 1.758176623786333 |
Resolution differences: new -3.314e-4, -1.710e-5 (ratio 19.4); old -2.836e-4, -1.682e-5 (16.9);
M -2.485e-4, -1.453e-5 (17.1). Rotating rays have their surface at different cell phases, so the
old O(h^2) terms partly cancel over rays at 401 and 801; the rule change is 2.5e-5 at 201 x 21
and <= 2e-7 above. With M at ratio 17 the fields here are not O(h^2)-limited. Two differences;
no order claimed.

## Edge cases (once each)

- Surface on a node (nonrotating): every ray snaps; check 1 identity.
- Surface between nodes (axis 0.8): check 2 rows finite, M byte-equal between binaries.
- ST, test_st_uniform setup (MPA1, B 30, mphi 0.2, axis 0.7, e_c 0.8e15): M_b old
  1.738109130858676, new 1.738109130544734 (-1.8e-10 relative: MPA1 rest-mass density at the
  surface is negligible); mass_s 0 in both; mask nodes 0 of 7575 fluid nodes, so the mass_s mask is
  inactive in this model; M 1.585923705745598 in both.
- Manufactured gap (201 x 41 nonrotating, energy(SDIV/4, ray 2) = 0, then mass_radius): `ERROR
  STOP surface_truncated_integrals: fluid on a ray does not run from the centre to a surface`.
- Differential rotation: test_gr_uryu and test_gr_constj rows (check 4).
Cost: every driver job <= 0.6 s, peak RSS <= 54 MB, 0 swaps (/usr/bin/time -l).

## M_b-only reach (rows on build-surface/ref = 9a7d910 and build-surface/new = ad3150d, once)

Rows run from scratch directories (eos symlinked, own Cont/ Res/), CTest environment copied
(GRASS_TIMING=0, GRASS_E_CENTER=0.8e15 except uryu), serialized by /tmp/GRASS-suite.lock.d.
Lines differing between binaries, timing lines excluded: only `Baryonic Mass` (value and binding)
in every integration and f-mode properties/stdout, the mode-file baryon_mass header field, the
ROTATING_MODEL M_b column, and test_m0_radial's M_b-derived lines. test_m0_tangent stdout
byte-equal. No row moved its solution (test_m0_rotating has FIX1='Mb_goal', yet every non-M_b
field of its stdout is byte-equal).
| row | old M_b [Msun] | new M_b |
| --- | --- | --- |
| test_gr_uniform | 2.111764919 | 2.111764917 |
| test_gr_constj | 2.268960219 | 2.268959313 |
| test_gr_uryu | 2.261801473 | 2.261800906 |
| test_st_uniform | 1.738109131 | 1.738109131 (binding -1.521854251E-01 -> -1.521854248E-01) |
| test_st_spherical | 0.013407377 | 0.013407355 |
| test_restart (phase 1 / 2) | 2.112306654 / 2.112404815 | 2.112306426 / 2.112404586 |
| physical_f_mode_relativistic | 1.924489510 | 1.924501346 |
| test_m0_rotating ROTATING_MODEL (3 rows) | 1.80470256, 1.93811907, 1.93812331 | 1.80471588, 1.93812289, 1.93812712 |
Check 5. Mode file: start-HEAD md5 1aa93a23cb912ee25b15b9dc7aa37c8a reproduced; new md5
e85e81bbd7c86ed317111a2300afa427; the diff is line 6, field baryon_mass only
(3.826789656643834E+33 -> 3.826813191847385E+33 g). PASS. test_m0_radial 21 passed, check 2
gaps of R_d against the production M_b slope: 1.405e-6, 7.58e-7 (2.0e15); 1.66e-6, 4.90e-7
(2.6e15, absolute over the sequence scale); 3.86e-6, 6.22e-7 (3.2e15); bar 1e-4 PASS without a
test-local reference. test_m0_rotating 23 passed, test_m0_tangent 19 passed.
Check 3 (test_m0_radial RADIAL_NEUTRAL, 401 x 41): R_d root 2.590575298884e15, max new M_b
2.590596417147e15, max M 2.590756001642e15 (M unchanged rule). Gaps: max M_b vs root -8.15e-6
(was -5.93e-5 with the full-grid M_b), max M vs root -6.97e-5, max M_b vs max M -6.16e-5 (was
-1.05e-5). The R_d root moved by 5.5e-10 relative (brent starts at the new M_b vertex; root_tol).
First-law gaps |dM/dh - E dM_b/dh|/|dM/dh| at 2.0, 2.6, 3.2e15: old 5.64e-5, 2.73e-3, 2.83e-5;
with only M_b truncated 2.15e-4, 1.70e-2, 2.99e-4 (M still on the full-grid rule).
Cost: rows <= 60.5 s wall (test_m0_rotating), peak RSS 801 MB (f-mode), 0 swaps.

## Scope extension (owner ruling, continuation 2): M, M_p, J, T matter parts per ray

Commit 589d984. Same procedure, no second body: `mass_radius` keeps one 9-column node buffer;
columns 1-6 (M matter = e2ag((e+p)A^4 W (1+v^2+2 v s1 sin r_e w e^-rho) + 2p A^4), M_b, M_p matter
= ehgr e A^3/sqrt(1-v^2), J, T, masked M_b), weighted by mass_weight or ang_weight, go through
`surface_truncated_integrals`; columns 7-9 (scalar potential and gradient energy of M_p, and the
scalar potential part of M, -e2ag V/(2 pi), split out of the old column 1) keep mu then full-grid
d01gaf. M = per-ray matter + full-grid scalar; M_p likewise; J, T per ray. Weights computed before
the s loop (same values). M_b and the rotating M_b are byte-equal to the M_b-only commit in all six
driver jobs. Kepler, r_circ, the velocity tables and moment_inertia use no volume integral and
are untouched; moment_inertia (analysis_mod.f90 moment_inertia, d02pcf from the centre to
r_surf = r_e) integrates the TOV-like ODE in r and ends at r_e, so it has no full-grid quadrature
(not changed, reported only).

### Check 7: known answer for M, M_p (nonrotating, 201/401/801 x 41, once)

Replica: node-truncated d01gaf of mass_weight e2ag (e+3p) and mass_weight ehgr e on ray 1 over
nodes 1..count(s_gp <= S_E) (disposable driver).
| SDIV | new M | rel gap to replica | old M | new M_p | rel gap | old M_p |
| --- | --- | --- | --- | --- | --- | --- |
| 201 | 1.624216394111820 | 3.6e-16 | 1.623993101410919 | 1.985470012186873 | 1.5e-16 | 1.985181528358309 |
| 401 | 1.624289556033988 | 1.8e-16 | 1.624233728023679 | 1.985611194801939 | 4.4e-16 | 1.985539065400999 |
| 801 | 1.624307694416031 | 0 | 1.624293737133221 | 1.985646248146668 | 0 | 1.985628215297082 |
Bar <= 1e-12: PASS (M and M_p, three grids). Rule change new - old relative: M 1.37e-4,
3.44e-5, 8.59e-6; M_p 1.45e-4, 3.63e-5, 9.08e-6. Resolution differences: new M 7.32e-5,
1.81e-5 (ratio 4.03), old 2.41e-4, 6.00e-5 (4.01); new M_p 1.41e-4, 3.51e-5 (4.03), old (4.01).
With M_b, M and M_p all on the per-ray rule the remaining ratio 4 is common to all three.

### Check 2 (extended): axis 0.8, (201,21), (401,41), (801,81), old / new per quantity

| quantity | 201 x 21 | 401 x 41 | 801 x 81 | new d1, d2 (ratio) | old d1, d2 (ratio) |
| --- | --- | --- | --- | --- | --- |
| M_b old | 1.929884384362050 | 1.929600736817387 | 1.929583921168008 | | -2.84e-4, -1.68e-5 (16.9) |
| M_b new | 1.929932032374735 | 1.929600626313082 | 1.929583529204022 | -3.31e-4, -1.71e-5 (19.4) | |
| M old | 1.758439635669835 | 1.758191150041902 | 1.758176623786333 | | -2.48e-4, -1.45e-5 (17.1) |
| M new | 1.758480717898044 | 1.758191197270385 | 1.758176337661056 | -2.90e-4, -1.49e-5 (19.5) | |
| M_p old | 2.145551482455573 | 2.145191472578728 | 2.145165948370011 | | -3.60e-4, -2.55e-5 (14.1) |
| M_p new | 2.145599177467453 | 2.145191367120441 | 2.145165556352424 | -4.08e-4, -2.58e-5 (15.8) | |
| J old | 1.322214352524497 | 1.322340164469685 | 1.322377617379741 | | 1.26e-4, 3.75e-5 (3.36) |
| J new | 1.322310065372631 | 1.322342212328395 | 1.322377694161688 | 3.21e-5, 3.55e-5 (0.91) | |
| T old [erg] | 3.904837774091769e31 | 3.905755544331039e31 | 3.905900107043683e31 | | (6.35) |
| T new [erg] | 3.905120438656819e31 | 3.905761593028441e31 | 3.905900333834128e31 | 6.41e27, 1.39e27 (4.62) | |
Rule change new - old relative (201, 401, 801): M_b 2.5e-5, -5.7e-8, -2.0e-7; M 2.3e-5, 2.7e-8,
-1.6e-7; M_p 2.2e-5, -4.9e-8, -1.8e-7; J and T 7.2e-5, 1.6e-6, 5.8e-8. J [G Msun^2/c] in units of
ang_mom. The new J differences do not decrease (3.21e-5 then 3.55e-5): J's resolution error is
not set by the surface rule; not attributed. Two differences per quantity; no order claimed.

### Check 8: GR split identity and ST parts (once)

Temporary instrumentation (one write after the integrals, built in build-surface/instr from
589d984 plus the write, source reverted with `git checkout` immediately after the build):
- GR, nonrotating N=1 401 x 41: M scalar = 0.000000000000000E+00, M_p scalar =
  0.000000000000000E+00 exactly; M = M matter = 1.624289556033988.
- ST, test_st_uniform setup: new M matter 1.611195139628920, M scalar -2.527143411973956e-2
  (sum 1.585923705509181 = printed M); M_p matter 1.821445443709114, M_p scalar
  3.486044690969889e-2. Old totals M 1.585923705745598, M_p 1.856305890954202; the scalar parts
  use the same full-grid rule, so old matter = old total - scalar = 1.611195139865338 (M),
  1.821445444044503 (M_p): matter rule change -1.5e-10 (M), -1.8e-10 (M_p) relative; J, T
  +1.3e-10. mass_s 0 (mask inactive), r_e byte-equal.

### Check 4': reach after the extension (rows on 9a7d910 vs 589d984, once)

Same scratch harness and lock. Differing stdout/properties lines, timing excluded:
- gr_uniform, gr_constj, gr_uryu, restart, f-mode relativistic: ADM Mass, Baryonic Mass
  (binding), Ang. Momentum (chi), Slow rot. I, T/W, all GH lines (gh_moments_mod.f90:31,:75 scale
  by the volume M); f-mode PHYSICAL_RESULT field 4 (T/|W|) only.
- st_uniform: Baryonic Mass binding, Slow rot. I; st_spherical: ADM Mass, Baryonic Mass, Slow
  rot. I (M, J, T moves below printed digits are not visible).
- Byte-equal in every row (fields untouched): Central rho, Central energy, Axial ratio, Central,
  Equator and Kepler Omega, Coord R, Areal R, Ham L2 (e.g. 3.3502865391683225E-03 gr_uniform),
  the solver iteration tables, GH status line; f-mode residuals (lambda, null, metric,
  continuity, surface) and coefficients; test_m0_rotating h_c, rho0_c; r_e in the ST driver.
- Shooting rows: none moved (test_m0_rotating FIX1='Mb_goal': only T/|W|, M, M_b, J columns of
  ROTATING_MODEL move: 2.31214146e-3 -> 2.31218950e-3, 1.64284349 -> 1.64285364, M_b as above,
  0.248060271 -> 0.248067354; second/third rows likewise at 1e-6-5e-6).
Re-pin commit 650e8c5, moved reference lines only (start HEAD -> lane; previous pin):
| file | quantity | start HEAD | lane | previous pin |
| --- | --- | --- | --- | --- |
| gr_uniform | ADM Mass | 1.886118323 | 1.886118321 | 1.886124897 |
| gr_uniform | Baryonic Mass | 2.111764919 | 2.111764917 | 2.111777475 |
| gr_uniform | Slow rot. I | 12.210864367 | 12.210864401 | 12.211543244 |
| gr_uniform | GH M2/M^3, S3/M^4, M4/M^5 | -1.177444095, -1.324245073, 3.075659475 | -1.177444098, -1.324245077, 3.075659489 | -1.177474410, -1.324278103, 3.075740647 |
| gr_constj | ADM Mass | 1.993898170 | 1.993897479 | 1.993868662 |
| gr_constj | Baryonic Mass | 2.268960219 | 2.268959313 | 2.268923821 |
| gr_constj | Ang. Momentum | 1.715367963 | 1.715367105 | 1.715306115 |
| gr_constj | Slow rot. I | 8.811183341 | 8.811192498 | 8.811807833 |
| gr_constj | GH M2/M^3, S3/M^4, M4/M^5 | -5.702947040e-1, -5.355106784e-2, -3.170224183e-1 | -5.702952967e-1, -5.355114205e-2, -3.170229674e-1 | -5.703114516e-1, -5.355106784e-2, -3.170224183e-1 |
| gr_constj | T/W | 0.063059540 | 0.063059558 | 0.063058824 |
| gr_uryu | ADM Mass | 1.995830689 | 1.995830248 | 1.995819636 |
| gr_uryu | Baryonic Mass | 2.261801473 | 2.261800906 | 2.261787651 |
| gr_uryu | Ang. Momentum | 1.968630150 | 1.968629483 | 1.968598152 |
| gr_uryu | Slow rot. I | 9.372937086 | 9.372943296 | 9.373240802 |
| gr_uryu | GH M2/M^3, S3/M^4, M4/M^5 | -7.306670155e-1, -2.228509849e-1, -6.750670061e-2 | -7.306674997e-1, -2.228511818e-1, -6.750677516e-2 | -7.306701594e-1, -2.228507624e-1, -6.750605763e-2 |
| gr_uryu | T/W | 0.078452077 | 0.078452089 | 0.078451665 |
| st_uniform | Baryonic Mass binding | -1.521854251e-1 | -1.521854250e-1 | -1.521854251e-1 |
| st_spherical | ADM Mass | 0.013183395 | 0.013183376 | 0.013183395 |
| st_spherical | Baryonic Mass | 0.013407377 | 0.013407355 | 0.013407377 |
All five regression rows PASS against the re-pinned files (check_regression.sh, tol 1e-4).
Not re-pinned: tests/reference/test_restart.ref is referenced by no test (test_restart is a
convergence check, tests/CMakeLists.txt:185-193) and already fails at start HEAD on the central
density (ref 6.8475e14 vs 7.3254e14: a different e_c), so it is stale; test_restart moved
M 1.886611563 -> 1.886610992, M_b 2.112404815 -> 2.112404586, J 2.144159586 -> 2.144153530,
I 12.124104714 -> 12.124115708, T/W 0.093148789 -> 0.093148473 (phase 2).

### Check 5 (after the extension)

test_m0_radial 21, test_m0_rotating 23, test_m0_tangent 19 passed; test_m0_tangent stdout
byte-equal to start HEAD. Mode file vs start HEAD: line 6 only, fields mass (3.485632222774106e33
-> 3.485652275038525e33 g), baryon_mass (3.826789656643834e33 -> 3.826813191847385e33) and T/|W|
(4.542949239874076e-2 -> 4.543006694087685e-2); md5 1aa93a23cb912ee25b15b9dc7aa37c8a ->
f581d7018558869df141903cd3822018 (M_b-only step: e85e81bbd7c86ed317111a2300afa427). PASS as
ruled (only header fields built from M_b, M, M_p, T). R_d check-2 gaps unchanged.

### Check 3 and check 9 (test_m0_radial, 401 x 41, once)

| rule | e_c root R_d | max M_b | max M | root-M_b | root-M | M_b-M |
| --- | --- | --- | --- | --- | --- | --- |
| start HEAD | 2.590575300304e15 | 2.590728914321e15 | 2.590756001642e15 | -5.93e-5 | -6.97e-5 | -1.05e-5 |
| M_b per ray | 2.590575298884e15 | 2.590596417147e15 | 2.590756001642e15 | -8.15e-6 | -6.97e-5 | -6.16e-5 |
| M_b and M per ray | 2.590575298884e15 | 2.590596417147e15 | 2.590592783821e15 | -8.15e-6 | -6.75e-6 | +1.40e-6 |
Against the 2b root 2.590575e15: max M_b +8.2e-6, max M +6.8e-6 (relative).
Check 9, first law |dM/dh - (h/u^t) dM_b/dh| / |dM/dh| (RADIAL_FIRST_LAW, E = h/u^t):
| e_c | start HEAD | M_b per ray only | both per ray |
| --- | --- | --- | --- |
| 2.0e15 | 5.64e-5 | 2.15e-4 | 3.92e-6 |
| 2.6e15 (near the maximum, dM/dh = -4.27e-3) | 2.73e-3 | 1.70e-2 | 5.38e-4 |
| 3.2e15 | 2.83e-5 | 2.99e-4 | 1.94e-5 |
Cost of the 4' rows: <= 61 s wall, peak RSS 801 MB, 0 swaps.
