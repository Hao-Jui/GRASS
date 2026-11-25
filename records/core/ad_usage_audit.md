# AD usage audit (Codex sol, read-only, 2026-11-25)

Final message of the audit lane, verbatim. Nothing was built or run; every statement is from reading the code at dev 4e8cf94 plus the then-uncommitted closed-form `interp_dual`. Brief: `~/.celephais/briefs/brief_ad_usage_audit_sol_20261125.md`.

**No GRASS chain requires automatic differentiation.** [D] The only overloaded operations used by production code are `log` and `exp` around an already analytic Hermite slope. The current `interp_dual` uses `dual` only to carry the value and slope. `eos_mod.f90:346–360,428–437`, `toolkit_mod.f90:382–408`.

```sh
rg -in --hidden --no-ignore '\b(ad_mod|dual|dual_var|dual_const|[a-z][a-z0-9_]*_dual|add_[dr][dr]|sub_[dr][dr]|neg_d|mul_[dr][dr]|div_[dr][dr]|exp_d|log_d)\b|%\s*der\b' src tests
rg -in '\b(n0_at_e|e_at_p|pe_at_h|eos_tail_state|pressure_derivative_n|radial_interp_stencil|interp_pt_dual|interp_linear_segment_dual|test_ad)\b' src tests
rg -in '\b(interp_stencil|derivative_weights|eos_tail_state|n0_at_e|pressure_derivative_n|test_ad)\b' src tests
```

[D] `ad_mod.f90:8–11,39–51` defines `dual(val,der)`, `dual_const(x)` with seed 0, and `dual_var(x)` with seed 1. The table uses basenames and groups repeated calls through the same path.

| Seed and path [D] | `%der` consumer and quantity [D] | Class |
|---|---|---|
| `eos_mod.f90:581` seeds pressure inside `p_at_e_dual`. Scalar value path is `p_at_e` → `interp_eos` → `brent_core` → `interpolation_residual` → `find_cell` / `hermite_eval` / `hermite_basis` (366–404,550–583). Slope path is `interp_eos_dual` → `log_d` → `find_cell` → `hermite_eval_dual` → `hermite_basis` / `hermite_basis_deriv` → `exp_d` (301–360,428–437). | `eos_mod.f90:582` takes the reciprocal of \(dF/dp\), where \(F(p)=\exp H(\ln p)\) is the forward \(e(p)\) interpolant. | **REPLACEABLE**. \(dF/dp=(F/p)H'\), so \(\dot p=\dot e\,p/(F H')\). Reuse the slope at 358. |
| Pressure seed on the tail/join → `p_at_e_dual` → `eos_tail_state('e')`. For \(e>0\), `brent_core` → `energy_residual` → `eos_tail_state('n',parameters)` (502–530,570–578). | `eos_mod.f90:577` stores \(\dot p=c_s^2\dot e\). | **INTERFACE**. The scalar \(c_s^2=\Gamma p/(e+p)\) is already available at 518. |
| `analysis_mod.f90:335` → `p_at_e_dual` | 337–338, \(c_s^2=dp/de\) for equilibrium diagnostics | **REPLACEABLE** |
| `perturbation_grid_mod.f90:137` → `p_at_e_dual` | 138, fitted-quadrature \(c_s^2\) | **REPLACEABLE** |
| `axisymmetric_fluid_rows_mod.f90:208` → `p_at_e_dual` | 209, local fluid-map \(c_s^2\) | **REPLACEABLE** |
| `radial_neutral_mod.f90:247` → `p_at_e_dual` | 248, radial fluid-row \(c_s^2\) | **REPLACEABLE** |
| `stationary_f_mode_mod.f90:146` → `p_at_e_dual` | 147, stationary f-mode \(c_s^2\) | **REPLACEABLE** |
| `stationary_f_mode_mod.f90:536` → `p_at_e_dual` | 537, static-tide \(c_s^2\) | **REPLACEABLE** |
| `potential_qnm_mod.f90:669` → `p_at_e_dual` | 670–672, nodal \(c_s^2\) and density response | **REPLACEABLE** |
| `neutral_constraint_mod.f90:85` → `p_at_e_dual` | 86,101,112, central \(c_s^2\) checks and scales the mode residual | **REPLACEABLE** |
| `sphere_mod.f90:308` → `e_at_p` → seed at `eos_mod.f90:545` → `p_at_e_dual` | 546, \((e+p)de/dp\) for the Love ODE | **REPLACEABLE**. The forward slope is available at the original \(p\) on the regular table branch. |
| `pe_at_h` → `interp_eos_pair` → seed at `eos_mod.f90:661` → `p_at_e_dual` | 662–663, thermodynamic \(de/d\ln h\), \(dn_0/d\ln h\). Callers include `radial_neutral_mod.f90:246`, `stationary_f_mode_mod.f90:145,535`, `perturbation_grid_mod.f90:133,394,397`, `test_qnm_surface_moments.f90:472`. | **REPLACEABLE** |
| `pressure_derivative_n(n=1)` → seed at `eos_mod.f90:703` → `p_at_e_dual` | 704, \(dp/de\), tested at `test_eos.f90:118,199`. `analysis_mod.f90:342` requests order 2 and takes the real Fornberg path. | **REPLACEABLE** |
| `eos_tail_state('n')` above join → scalar inverse `interp_eos` and `pe_at_h` → seed at `eos_mod.f90:460` → `p_at_e_dual` | 461–463, \(c_s^2\) and optional responses. The sole in-tree caller on this route reads the enthalpy and overwrites `cs` before reading it (`test_eos.f90:191–199`). | **DEAD** derivative result in-tree |
| `n0_at_e` → seed at `eos_mod.f90:602` → `interp_eos_dual` → `log_d`, `find_cell`, `hermite_eval_dual` and its basis routines, `exp_d` | 603, \(dn_0/de\). Only `test_eos.f90:163,166,203` requests it. | **REPLACEABLE**. \(dn_0/de=(n_0/e)H'(\ln e)\), using the existing slope at 358. |
| `test_m0_rotating.f90:146` → `p_at_e_dual` | 147 → 82, \(c_s^2\) for the rotating-mode profile | **REPLACEABLE** |
| `test_static_tide.f90:166` → `p_at_e_dual` | 167 writes `sound_speed`, which the subsequent `moment_inertia` and its RHS never read (`analysis_mod.f90:484–515,555–609`). | **DEAD** derivative result |
| `test_eos.f90:92` → `p_at_e_dual` | 94 reads only `%val`. | **DEAD** derivative result |
| `test_eos.f90:99,162,165,197,234,248` → `p_at_e_dual` | 101,164,167,198,205,235,249, \(dp/de\) for finite differences, join \(\Gamma\), first law and vacuum checks | **REPLACEABLE** |
| `analysis_mod.f90:321` → `interp_dual` | 322, \(d\phi/ds\) at every radial node for scalar stresses | **INTERFACE** |
| `analysis_mod.f90:579–580` → `interp_dual` | 582,592–594, \(d\alpha/ds\) in the inertia ODE | **INTERFACE** |
| `analysis_mod.f90:579,581` → `interp_dual` | 583,602–604, \(d\phi/ds\) converted to \(d\phi/dt\) in the scalar ODE term | **INTERFACE** |
| `toolkit_mod.f90:372` → `interp_dual` | 373, slopes of interpolation weights. Only `test_qnm_surface_moments.f90:76–81` requests them. | **INTERFACE** |
| `test_interp.f90:66,69,72` → `interp_dual` | 68,70,74, sampled sine slope | **INTERFACE** |
| `test_interp.f90:75` → `interp_pt_dual` → `pt_interp_action` → `nearest_transition_point` → default `interp_dual` | 76, sampled sine slope | **INTERFACE** |
| Same phase-aware dispatcher, alternative branches at `toolkit_mod.f90:441–442` → `interp_linear_segment_dual` → `interp_linear_segment`, or `dual_const` | Secant times seed (157), or zero on a constant segment. No in-tree caller selects these branches. | **DEAD** in-tree branches |
| `perturbation_grid_mod.f90:323` → `hermite_eval_dual` → `hermite_basis` / `hermite_basis_deriv` | 325–326,477, \(-d\ln h/ds\) of the radial surface fit | **INTERFACE** |

[D] **Operator census.** `test_ad.f90:11–12` seeds `x,y`; expressions and result assertions are `add_dd` 13→15, `add_dr` 17→19, `sub_dd` 22→24, `neg_d` 26→28, `mul_dd` 31→34, `mul_rd` 36→38, `div_dd` 42→44, `div_dr` 46→48. Seed 52 feeds `exp_d` 53→55 and `log_d` 59→61. Seed 64 feeds `exp_d` → `log_d` 65→67. All are **REPLACEABLE** synthetic derivative checks using the elementary rules in `ad_mod.f90:53–172`. `add_rd`, `sub_dr`, `sub_rd`, `mul_dr`, `div_rd` are **DEAD**. EOS imports all four operators and `dual_const` without using them (`eos_mod.f90:6`).

**Hazards and reachability**

- [D] **CONFIRMED-BY-READING — EOS join.** `p_at_e` and `n0_at_e` return constant values over the printed-energy gap/overlap. Their derivative outputs give the nonzero fluid tangent there (`eos_mod.f90:553–577,590–597`). For a nonzero interval, the interior slope of the returned values is zero and the tangent convention changes at its edges. `test_eos.f90:162–174` samples the edges and checks midpoint values. The convention is recorded at `records/eos/eos_tail_results.md:332–333`.
- [D] **CONFIRMED-BY-READING — vacuum and guards.** \(p=dp/de=0\) for \(e\le0\) and the positive-side slope tends to zero for \(\Gamma>1\) (`eos_mod.f90:473,502–518`). The fitted surface explicitly reaches \(e=0\) (`perturbation_grid_mod.f90:129–138`). At \(e=0\), `n0_at_e` returns the fluid-side tangent and extends it to \(e<0\) even though \(n_0=0\) there (590–593). No in-tree caller requests that slope in vacuum. Order 1 `pressure_derivative_n` returns zero plus status 3 for nonfinite input (692–706), reached by `test_eos.f90:241–242`.
- [D] **CONFIRMED-BY-READING — inverse differentiation.** The reciprocal is correct at a regular, unclamped root, with the seed factor included (`eos_mod.f90:580–582`). The analytic tail likewise evaluates the tangent at the solved density (502–518). `pe_at_h` uses thermodynamic response identities with separately fitted \(e(h),p(h)\), so its responses are not in general the slopes of those fits (406–425,645–663). At \(\Gamma=2\), the finite fluid-side surface responses come from 483–488 and cannot be recovered from a surface `0/0`.
- [C] **POSSIBLE — inverse conditioning.** The lower clamp in the residual and returned pressure (384–402) can yield a floored root near the first row while 582 still supplies the reciprocal tangent. Flat or nearly flat forward Hermite slopes, repeated abscissae, or upper extrapolation can make the reciprocal or root solve ill-conditioned (213–241,259–265,382–386,582). Join-edge tests reach the vicinity (`test_eos.f90:165,197`); general diagnostics admit positive energies without an upper-range check (`analysis_mod.f90:334–336`). Brent can exit on residual tolerance or stop on bracket/iteration failure (`brent_mod.f90:77–88,114–121,155`). No table-wide incidence checked.
- [D] **CONFIRMED-BY-READING — analytic interpolation.** At a distinct node, the current formula has denominator \(w_k\) and slope \(\dot x\,q/w_k\) (`toolkit_mod.f90:393–408`), reached by `analysis_mod.f90:321`. The slope still belongs to the selected stencil. A stencil switch can change value and slope, and the scalar `nint` and dual `minloc` selectors can disagree at a midpoint (233–248,391–393). Off-node ODE calls can encounter switches (`analysis_mod.f90:574–581`). [C] **POSSIBLE** division by zero or invalid indexing with duplicate nodes or fewer than nine points; no such input identified on an in-tree derivative call.
- [D] **CONFIRMED-BY-READING — phase-aware interpolation.** The constant branch returns zero slope, the degenerate linear branch freezes the slope, and the nondegenerate linear slope can jump at a segment boundary (`toolkit_mod.f90:133–157,182–199,441–443`). At the upper transition node the dual dispatcher can select the lower value, while the scalar dispatcher snaps to the upper node (417–422). The only dual caller starts with `n_PT=0` and reaches none of those branches (`test_interp.f90:75`, `tests/CI/para_panel.f90:92`).
- [D] **CONFIRMED-BY-READING — Hermite surface slope.** Interior knots share the stored slope and the seed factor is applied (`eos_mod.f90:313–360`). PCHIP can set a knot slope to zero, which the surface fit refuses rather than using in its endpoint quotient (`perturbation_grid_mod.f90:313–326,476–480`). [C] **POSSIBLE** cancellation in `dh00*y(i)+dh01*y(i+1)` on near-flat cells. The equivalent `dh01*(y(i+1)-y(i))` avoids subtracting the two large products. Both the surface and EOS callers reach this evaluator.
- [C] **POSSIBLE — current interpolation assertions.** `test_interp.f90:69–70` allows an absolute \(10^{-8}\) change at a \(10^{-9}\) offset, but the sampled sine itself changes slope by \(25|\sin(19.9)|\,10^{-9}\approx2.2\times10^{-8}\) to first order. The comparison at `0.37` (71–73) is at the `0.36/0.38` stencil tie. Both assertions can reject a correct local slope.
- [D] No missing seed factor found in the live chains. The scalar ODE applies \(ds/dt=(1-s)^2/r_{\rm surf}\) (`analysis_mod.f90:574,604`). The primitive AD division and log have no zero/domain guard (`ad_mod.f90:129–171`). `test_ad` uses nonzero divisors and positive log inputs; the production log slope receives a positive pressure or energy on the regular table branch.

**What remains and what to change first**

1. [C] Resolve the two interpolation assertions first. Compare slopes with the reference at each actual coordinate, and test scalar/dual agreement away from a stencil tie or give both paths the same selector.
2. [C] Replace the EOS AD at the shared Hermite evaluator. Reuse `eos_mod.f90:346–360` as a real value-and-slope kernel, then apply the two short chain rules above. Keep the join tangent, vacuum limits and response formulas explicit. `pressure_derivative_n(n=1)` already delegates to the same pressure path and would otherwise create a cycle.
3. [C] Keep the analytic barycentric and surface Hermite slopes. Retire the unused derivative calculations separately. [D] After the EOS conversion, only `test_ad` uses overloaded arithmetic, `log` or `exp`. Retiring those primitive-only tests and their registrations (`tests/CMakeLists.txt:14`, `tests/Makefile:7`) leaves `dual` and its two convenience constructors. Structure constructors suffice for a type-only module.

**Not checked.** No edits, builds, test executions or numerical sweeps. Runtime accuracy, bitwise equivalence and the frequency of conditional hazards remain unverified.
