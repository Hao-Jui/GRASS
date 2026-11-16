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
