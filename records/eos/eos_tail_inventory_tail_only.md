# Tail-only shared EOS route — 2026-11-15

Authoritative final inventory, superseding the step-1 selector/refusal review.
Complete sorted API/enthalpy search: eos_tail_inventory_tail_only_{1,2}.md,
336 matches (includes imports, definitions, messages and tests).

Command, rerun after the final source/comment edit:
`rg -n -i -w 'e_at_p|p_at_e|p_at_e_dual|n0_at_e|n0_at_h|e_at_h|p_at_h|h_at_p|pe_at_h|pressure_derivative_n|loadEos|eos_tail_state|enthalpy_min' src tests -g '!**/Legacy_branches/**' -g '!**/build*/**' -g '!*.bak*' -g '!*.orig' -g '!*.save*' -g '!*~' | LC_ALL=C sort`.
No restricted file extension: all src/tests textual uses included.

## Common entry points

| Entry (eos_mod.f90) | Route |
|---|---|
| loadEos:38-151 | Runtime first-row Gamma from existing pchip_slopes(log_n0,log_p); existing endpoint_slope. Sets only physical Hsurface; table data unchanged. |
| eos_tail_state:409-498 | Sole continuation and analytic surface-response body; stable h-a inversion; existing Brent for energy inverse. |
| e_at_p:500-514 | Analytic below/at join; table above; optional energy response forwards common limit. |
| p_at_e:516-529; p_at_e_dual:531-549 | Common analytic inverse below join, join gap/overlap maps to join; table inverse above. Dual returns common fluid tangent at join. |
| n0_at_e:551-571; n0_at_h:573-581 | Common tail below join; ordinary table interpolation above. n0_at_e join interval collapses to n1. |
| e_at_h:583-587; p_at_h:589-593; pe_at_h:605-625 | Individual wrappers call pair; pair alone selects common tail/table; optional two responses forward same body. |
| h_at_p:595-603 | Common tail inverse below/at join; existing table inversion above. |
| pressure_derivative_n:634-783 | Order 0/1 common p/AD; high orders reuse existing Fornberg operator on common samples below row one, raw table samples above. High-order accuracy not newly certified. |

No eos_low_density_mode or eos_has_tail in src/tests. Common pressure/energy
surface constants are exactly zero (eos_mod:24); enthalpy_min assigned only
from tail_surface_h (:125). Existing log-h table coordinate requires h1>1;
that numerical table-domain guard is not a positive density floor.

## Every production consumer, classified

| Current file:line | Remaining own logic / common-route justification |
|---|---|
| main:35,53 | Shared loader, common zero energy surface printed. |
| starting_model_mod:33-42,71-72 | Common p,h,n,e calls; restart path uses existing regrid reader. |
| shoot_solver_1d_hc_mod:183-184; 1d_r_ratio_mod:123-124; 2d_mod:208-209 | Common central n/e, no local continuation or floor. |
| utilities/MRcurve_mod:24,39-41; shoot_mod:164-165,181; constantJ_mod:27 | Common central EOS, no local continuation or floor. |
| analysis_mod:330,336,458 | Common AD/high derivative/n; removed energy cutoff. |
| analysis_mod:234-268 | Dev matter quadrature roots H-Hsurface; surface integrand zero. Same Hsurface as every EOS caller. Existing zero support integration does not evaluate a second EOS. |
| exporter_mod:75-76 | Physical support mask H>Hsurface; n through common API. |
| spin_integration_mod:656,675 | Common n; scalar conformal conversion unchanged. Restart writes/reads no longer refuse or omit tail. |
| spin_updates_mod:60,288-293 | Radius and GR/ST first-integral offset use common Hsurface. |
| spin_updates_mod:318-327 | Arrays initialized to zero outside geometric support; H reset/clamped to physical Hsurface; active cells always common pe_at_h. No row-one cutoff. |
| sphere_mod:64,93 | Seed exterior vacuum and disk p/e through common route; artificial exterior density removed. |
| sphere_mod:153-154,227-229 | TOV stops at common p=0; p/e/n/h use shared route. H-Hsurface sets lapse. Pressure stopping condition is integration termination, not an EOS cutoff. |
| sphere_mod:255,272,308 | TOV mass/pressure/tide RHS always common e_at_p, including RK negative-pressure stages; tide requests common energy response, no 0/0. |
| sphere_mod:203-205 | k2 directly uses surface y; finite-density junction term deleted after byte proof; optional correction diagnostic is constant zero. |
| set_disk:39-58,60 | Bernoulli H anchored to common Hsurface; NaN/exterior H reset to that surface; geometry/velocity support checks retained; p/e from pe_at_h. No local tail state/formula. Numerical disk coverage unverified. |
| stationary_f_mode_mod:100-105,133-135 | Existing PT/interface guards use common zero surface state; grid fluid uses common EOS and response. |
| same:424,434-442,461 | Geometric surface root H-Hsurface; endpoint forced to exact common surface; EOS/response common at all quadrature nodes. |
| same:310-314,353-355 | Surface fluid kinematics prepared even at e=p=0 using existing circular_velocity/Euler matrix; finite sigma_ut removes previous 0/0. Common density response supplied. |
| same:622-642 | Static aligned surface uses exact common surface response. Half weight preserved, multiplying zero for Gamma<2 and finite a^2/(2K) for Gamma=2. |
| stationary_metric_mod:56-64,441-443 | Ordinary mock-state response division only for positive fluid; production passes EOS-owned response. No consumer-local analytic limit; new fluid flag distinguishes physical surface from exterior. |
| axisymmetric_neutral_mod:188-204,423,436-437 | Geometric support/band/crossing guards use Hsurface, no row-one threshold. |
| same:211-225,790-796 | Common EOS at quadrature/grid nodes; positive-fluid map guard before any n/cs2 division (:770). Inactive endpoint only serves Delta ln h diagnostic and is skipped; no local surface EOS formula needed. |
| radial_neutral_mod:185-192 | Common pe_at_h supplies n/cs2 response; unit conversion only. cs2=0 admitted, no local analytic limit. |
| same:216-234 | Existing spherical/GR/PT/aligned-surface geometry guards remain; enthalpy_min means vacuum surface. Undefined vacuum baryon normalization stays NaN; it is not a density cutoff. |
| neutral_constraint_mod:83 | Common central e/AD, no local EOS. |
| bh_toroid/* | `rg -n 'eos_mod|e_at_p|p_at_e|enthalpy_min|loadEos' src/bh_toroid` returns no matches. Independent analytic EOS in updates_mod untouched; constructor has no table selector. |

Tests: every call listed in raw inventory is a direct common API use. EOS
exact-parameter injection exercises the same analytic body, not a generator.
Tests/integration loaders at gr_uniform:30, gr_constj:30, gr_uryu:39,
st_uniform:36, st_spherical:36, restart:31. Neutral loaders at dispatch:51,
tangent:44, radial:49, rotating:60, static_tide:85, physical driver:43;
TOV unit loader:23 and EOS unit loader:28,143,314. Their other exact EOS
call sites appear individually in the raw list.
Legacy E_SURFACE/P_SURFACE declarations remain only in unchanged CI panel
(:183-184); executable references: none. No owner-panel edit/addition needed.

## Refusals and scope limits

| Site | Condition and coverage |
|---|---|
| eos_mod:63 | Fewer than three rows; guard retained, not separately invoked in this continuation. |
| eos_mod:68 | Table h1<=1 (log(log h) domain); retained, not separately invoked. |
| eos_mod:110 | First three rows inside detected PT; nonzero/message tested once. Later PT detection unchanged (:70-86). |
| eos_mod:114-116 | Nonfinite/Gamma<=1; Gamma>2 divergent responses; manufactured Gamma=.5,3 rejected. N1 Gamma=2 admitted, MPA1 Gamma=1.5842499728576338 admitted. No additional real-table survey. |
| eos_mod:120-121 | Nonfinite/a<=0; manufactured a<=0 rejected once with message. |
| eos_mod:59,62,67,72,149-150 | Existing file/row/NaN validation, unchanged. |
| eos_mod:421,435-436,476 | Unloaded/invalid explicit test parameters/unknown variable; existing body API guards. Production parameters come only from loader. |
| stationary_f_mode_mod:99-105; static tide:579 | Existing phase-transition/interface/GR eligibility, not tail-specific; PT refusal retained. |
| radial_neutral_mod:227-233 | Existing GR/spherical/no-PT/aligned-surface eligibility; refusal cases pass unchanged. |
| axisymmetric_neutral_mod:133-148 | Existing GR/uniform/no-PT/generated-polytrope/rotating eligibility; realistic tables still refuse pending prior owner ruling. Refusal cases pass. |

No tail-mode refusal remains in disk, restart/regrid, radial compatibility
or bh_toroid. The neutral restrictions above predate this EOS change.

Brent full callers certified by rg: eos_mod:350,472; brent_mod:191,215;
analysis_mod:258; stationary_f_mode_mod:424; test_brent:17,26;
test_m0_radial:138; test_m0_rotating:102,268,270. Only EOS callers request
tighter relative_tol; existing default route and callers unchanged.

Functions this continuation adds/removes: no new Fortran body; extends
existing eos_tail_state and wrappers. Deleted e_at_p surface override and
selector state; dev merge removes obsolete test-local truncated_baryon_mass.
Inherited eos_tail_state/callback/helper additions and nearest existing
bodies remain documented in eos_tail_results.md. No second tail operation.
Falsifier checked: any executable row-one clamp or tail formula outside
eos_mod, any use of enthalpy_min as a table floor; none found in searches.
