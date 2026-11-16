# API and surface inventory

Historical step-1 inventory. The selector/refusals below are superseded by
Continuation 2; the authoritative tail-only review is
[eos_tail_inventory_tail_only.md](eos_tail_inventory_tail_only.md).

The complete initial `rg -n` output is in eos_tail_inventory_start_{1,2}.md.
It includes declarations, imports, comments, tests and every executable use;
paths are relative to this worktree. Search scope src/ and tests/, *.f90;
no Legacy_branches, backups or build directories. A final rerun is required.

## Initial classification and required changes

| Initial file:lines | Classification | Tail action / common route |
|---|---|---|
| core/eos_mod:24-25,32-115,344-515 | All public entry definitions | One analytic continuation body; wrappers select it; endpoint slope kernels reused; derivative clamp parameterised |
| main:35 | loadEos | Shared loader; mode echoed |
| core/starting_model_mod:33-34,41-42,71-72 | p_at_e,h_at_p,n0_at_h,e_at_h | Shared; regrid separately refused |
| core/shoot_solver_1d_hc_mod:183-184 | n0_at_h,e_at_h | Shared |
| core/shoot_solver_1d_r_ratio_mod:123-124 | n0_at_h,e_at_h | Shared |
| core/shoot_solver_2d_mod:208-209 | n0_at_h,e_at_h | Shared |
| utilities/MRcurve_mod:24,39-41 | n0_at_h,e_at_h,p_at_e | Shared |
| utilities/shoot_mod:164-165,181 | n0_at_h,e_at_h,p_at_e | Shared |
| utilities/constantJ_mod:27 | e_at_h | Shared |
| core/analysis_mod:280,286 | p_at_e_dual,pressure_derivative_n | Shared; tail derivative uses AD or existing Fornberg samples of shared EOS |
| core/analysis_mod:408-412 | e_surface cutoff then n0_at_e | Replace fixed cutoff with EOS-owned surface threshold; zero only at physical surface |
| tool/exporter_mod:75-76 | enthalpy_min mask then n0_at_e | Physical support mask already gets common surface; no row-1 floor under tail |
| theory/spin_integration_mod:656,675 | n0_at_e | Shared, including zeros; preserve scalar coupling conversion |
| theory/spin_updates_mod:60,78,288,293 | enthalpy_min radius/first integral | Already reads common surface value; no EOS evaluation formula |
| theory/spin_updates_mod:318-331 | support mask, reset H, pe_at_h | Mask remains physical surface; EOS inside entire tail through pe_at_h; no tail formula |
| core/sphere_mod:64,93-98 | fixed seed density; disk surface mask | Seed vacuum through common EOS in tail; disk refused before its old logic |
| core/sphere_mod:159-175 | fixed P_SURFACE TOV stop; e_at_p; tidal junction | EOS-owned pressure surface; junction uses same formula with common surface-limit e, zero in tail |
| core/sphere_mod:234-239 | fixed E_SURFACE, p_at_e,h_at_p,n0_at_e | EOS-owned energy surface; use H-Hsurface for lapse in tail |
| core/sphere_mod:266-269,287-290 | local P_SURFACE cutoff in TOV mass/pressure RHS | Common threshold; evaluate e_at_p through surface in tail |
| core/sphere_mod:329-336 | tidal EOS cutoff and division by cs2 | Common threshold; vacuum handling at/below zero; shared AD for fluid |
| core/set_disk:41-59,63 | hardcoded zero-H test plus enthalpy_min mask | Explicit tail refusal, no consumer-local formula |
| neutral/nonaxisymmetric/stationary_f_mode_mod:101-105 | surface density/interface refusal | Common EOS surface state is zero in tail; n_PT refusal retained |
| same:132-135 | physical support mask then pe_at_h,p_at_e_dual | Common surface already suffices |
| same:429-432,451 | surface root, clamp H to surface, EOS | Common surface already suffices; quadrature nodes interior |
| same:613-628 | nearest-inside surface and half-weight static tidal response | Keep half weight; common tail state replaces finite floor at inside neighbour; no redesign |
| neutral/axisymmetric/axisymmetric_neutral_mod:188-204,423,436-437 | surface-band margins/crossing checks | Common surface already suffices; geometrical admissibility, no EOS formula |
| same:790-798 | clamp H to surface then common p,e,n,cs2; positive-fluid refusal | Common zero state causes existing inactive-point refusal at surface; interior Gauss nodes remain fluid |
| neutral/axisymmetric/radial_neutral_mod:185-191 | surface endpoint n/cs2; requires cs2>0 | Explicit tail refusal in shared radial_background before either public route allocates fluid workspace |
| same:230-231 | surface boundary admissibility | Refused in tail; existing floor behaviour retained |
| neutral/neutral_constraint_mod:83 | central e_at_h,p_at_e_dual | Shared |
| tests/integration/test_{gr_uniform,gr_constj,gr_uryu,st_uniform,st_spherical,restart}: loader lines in raw inventory | loadEos, GR Uryu central p,h,n,e | Shared; default floor stays unchanged |
| tests/neutral/test_{neutral_dispatch,m0_tangent,m0_rotating,m0_radial,static_tide}: raw inventory | loader and public EOS calls | Shared; m0_radial's diagnostic E_SURFACE mask must use shared threshold |
| tests/neutral/physical_f_mode_driver:43,81 | loadEos,e_at_h | Shared; selector allowed in existing test namelist |
| tests/unit/test_tov_love:23,26 | loadEos,p_at_e | Shared; optional tail test namelist, full-precision sentinel |
| tests/unit/test_eos:23-121 | every public API, derivative orders | Extend existing suite, no separate generator or EOS implementation |
| tests/CI/para_panel:88 | enthalpy_min storage | Set by common loader; selector beside eos_file |

## Related routes (searched separately before edits)

- n_PT detection (eos_mod:63-80): retain detection, reject a transition in
  the first three rows used by endpoint slope. Later phase transitions remain
  loadable; existing neutral n_PT refusals still apply.
- Scalar-tensor first integral (spin_updates:288-293) already receives
  enthalpy_min; p/e/n route stays shared. Scalar conformal factors are consumers,
  not another EOS. Tail numerical ST coverage is UNVERIFIED.
- Restart binary has no EOS-mode provenance (spin_integration:700-753;
  regrid_mod:94-146). Refuse explicit tail write/read and MODE_REGRID loading;
  regular tail equilibrium output omits restart generation with a message.
- bh_toroid uses a different analytic EOS (bh_toroid/updates_mod), never a
  neutron-star table continuation. Refuse selector at shared loader family
  validation and at initialize_bh_toroid_solver; leave that EOS unchanged.

Standing verdict: HANDOFF 2026-11-15 / fullgr_design:154 says the original
positive floor is ineligible and no remedy was then designed. This explicitly
funded continuation changes the EOS; it does not establish all full-GR QNM
surface/metric/equilibrium hypotheses.

## Final shared-route review (2026-11-15)

The same complete API search now returns 325 lines, saved in
eos_tail_inventory_final_{1,2}.md. All executable uses, imports, definitions,
tests and enthalpy_min references are included. Routine callers in the table
above remain on eos_mod; changed final locations and all remaining surface
decisions are classified below. No consumer contains an analytic tail body.

| Final file:lines | Remaining surface logic and justification |
|---|---|
| core/eos_mod:430,501-630,639-791 | Single eos_tail_state; every public wrapper selects it below row one. Derivative order 1 uses common AD; higher orders reuse Fornberg on common EOS samples below the table. Table-only inverse domain bound at 386 is internal, not a second EOS cutoff. |
| theory/spin_updates_mod:60,288-293,318-331 | Common surface sets radius and first-integral constant. Physical support mask zeroes vacuum only; inside the entire tail calls pe_at_h at 327. |
| core/analysis_mod:408-412; tool/exporter_mod:75-76 | Vacuum support masks use common energy surface or enthalpy_min; positive-density evaluation remains n0_at_e. |
| core/sphere_mod:64-65 | Original floor seed preserved; tail vacuum comes from e_at_h(enthalpy_min). |
| core/sphere_mod:94-99; core/set_disk:18,41-65 | Disk's old support logic unreachable in tail: loader and set_disk explicitly refuse it. |
| core/sphere_mod:162-180 | TOV stops at common pressure surface. Single junction formula uses e_at_p(...,surface=.true.); correction is exactly zero in measured tail runs. |
| core/sphere_mod:243-253 | Common energy surface; surface n through common API. Lapse uses H-Hsurface; no EOS continuation formula. |
| core/sphere_mod:280-283,301-304,343-349 | Floor-only zero cutoffs preserved. Tail evaluates e_at_p even for negative pressure; vacuum tidal RHS avoids division by cs2=0. |
| neutral/nonaxisymmetric/stationary_f_mode_mod:101-105,132-134 | Surface density admissibility uses common surface state; tail fraction is zero. n_PT interface refusal retained. |
| same:419,429-432,451 | Surface-fitted root uses common enthalpy_min; physical vacuum clamp and common p,e,AD. |
| same:613-628 | Inside-neighbour evaluation and half-weight response unchanged. Tail samples common interior limit. Numerical static-tide tail coverage unverified. |
| same:353-355 (newly diagnosed) | Surface displacement divides by sigma_ut; vacuum point leaves it zero. Tail physical mode produces NaN constraints and currently returns generic failure. EOS-specific refusal or fluid kinematic limit remains UNFINISHED under the design-change stop. |
| neutral/axisymmetric/axisymmetric_neutral_mod:188-204,423,436-437 | Geometric support/margin/crossing criteria use common surface, not a row-one density cutoff. |
| same:790-798 | Clamp to physical surface, then common EOS/AD. Existing positive-fluid admissibility rejects vacuum points. Numerical axisymmetric tail coverage unverified. |
| neutral/axisymmetric/radial_neutral_mod:185-191,221,231-232 | Existing endpoint/margin logic is protected by explicit tail refusal at 221; n/cs2 surface compatibility is deferred. |
| core/regrid_mod:35; theory/spin_integration_mod:695-699,715 | Tail read/regrid/write refused for missing provenance. Normal equilibrium output explicitly omits restart. |
| bh_toroid/solver_mod:111; core/eos_mod:64 | Different EOS family refused; bh_toroid EOS unchanged. |
| tests/neutral/test_m0_radial:209 | Diagnostic density mask now uses EOS-owned energy surface; all n evaluations common. |
| tests/unit/test_eos:142-264 | Tail tests call the same body/API; exact parameters supply analytic fixture only. No second production tail or generator. |

Final routine routes and exact sites: main:35; starting_model_mod:33-42,71-72;
shoot_solver_1d_hc:183-184, 1d_r_ratio:123-124, 2d:208-209;
MRcurve:24,39-41; shoot_mod:164-165,181; constantJ:27;
analysis_mod:280,286; spin_integration:656,675; neutral_constraint:83.
All are direct common API calls, with no floor/clamp of their own.
Integration test loaders and neutral/unit calls are listed individually in
the final raw inventory; no separate EOS operation exists there.

Brent complete final executable callers: eos_mod:371,478;
tool/brent_mod:191,215; stationary_f_mode_mod:419;
test_brent:17,26; test_m0_radial:141; test_m0_rotating:102,268,270.
Only the two EOS callers request tighter relative_tol; the default expression
and all existing callers are unchanged. Three exact floor sentinels agree.

Structural shared-body result: verified by API and row-one/constant searches.
Overall consumer eligibility remains blocked by the newly diagnosed
stationary physical-mode endpoint; the brief's design-change stop applies.
Final rerun: 325 matches again; sorted-output cmp is exact. Raw rg traversal
order changed, but no match was added, removed or changed. Record generation
and the final rerun occurred after the last production edit.
