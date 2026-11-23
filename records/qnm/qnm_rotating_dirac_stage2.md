# Rotating Dirac stage II, step S1: harmonic rows and quadratic operator

_2026-11-22, detached lane `GRASS.wt/rd_stage2` from `8b62c3a`. Design: [R2](qnm_rotating_dirac_stage2_r2.md) with the rulings of "Continuation 1" to "Continuation 4" (amendment 1, acceptance ruling, R8) in the lane brief. Labels: [M] measured here, [P] read from code, [D] desk, [A] assumption._

**Status: S1 is implemented but not certified.** The identities, known answers, counts, restricted zero-spin steps, derivative and sentinels pass. Five registered measures are MISSED (section "Missed measures"). No bar or assertion was relaxed. S2 is withdrawn, so the outer rows are provisional and **no radiative or degree ≥ 2 number from this operator is physical**. The truncation discriminator (below) finds degree 2 non-convergent at 9 and 19 $r_e$ as well. The manufactured flat discriminator after it finds the truncation error convergent but D1 no pass, because the edge closure that R2:59 prescribes is ill-conditioned. **The bounded closure repair (Continuation 4, below) passes D1, D2 and D3 with attempt A1 and then fails the degree-2 star ladder: the source keeps the landed closure and the lane is stopped for the owner.** Nothing calls the module in production.

Rulings carried to S3–S4: stage II is one eigenvalue Newton step on the full 47-column pencil, with the frozen value reported, and $2E_c=2\omega_0^2x^T(G+M_\beta)x$ with $d\Omega=4\pi w_m$, which corrects W9's $C=1$ for the hemisphere normalisation of the pencil. R6 and R7 passed (dev `e6c5994`). R7 is conditional on W9's premise that the reduced conservative residual supplies the physical quadratic work, which stays open for the rotating pencil. R6 also corrects the lane's acceptance formula: the mixing term takes the inverse of the full complementary block rather than the stage-I gaps.

## What landed in the lane

- `de626d4`: `project_dirac_rows` also returns $\delta[n^aQ_{ai}]-\partial_iu$ and ${\rm TF}\{\delta[Q_{ij}-\gamma_{ij}Q^k{}_k/3]\}-L_\gamma W$, the latter through `pure_gauge_metric`. The maximal-slicing row gets reduced jets, without a change to `trace_variation`.
- `b81bece`: `src/qnm/quasiradial/dirac_harmonic_mod.f90`, the checks and the `harmonics` case of `test_dirac_qnm`.
- The following commit: this record, its TSV and the derivative check on the nonradial block.

Fields per degree are $(c,a,S_i=Nv_i,A,B,C,G,J,u,W)$. Using $S_i$ rather than $v_i$ as the radial unknown keeps the discrete monopole equal to stage I, whose $h_{tr}=\lambda b$ is $S_r$. Entries that time reversal and the order in time fix to be independent of $\lambda$ are evaluated at $\lambda=0$, as stage I does (`dirac_qnm_mod.f90`, `merge(one, zero, shift_field)`). [D] At finite $\lambda$ their cancellation error, of order $\epsilon\lambda^2$, would exceed the $1/r^2$ constraint rows in the far zone. The degree guard cannot test that substitution, so the frequency-structure check does.

Provisional outer rows: $rh'+(\ell+1)h=0$ on $c,a$ and the axial shift, $rS_E'+\ell S_E=0$, zero $u,W$, $K$ and the Dirac rows on the first-order fields, and the outgoing log-slope on $G,J$ (degree ≥ 2) only. **This provisional row phases no unknown**: `dirac_harmonic_mod.f90:503` evaluates `outgoing_phase` at the last node alone and only its log-slope enters those two rows. Every stored field, the last node's included, is unphased. The row therefore tests neither variant that the exterior amendment rejected (an outgoing factor on the TT fields carried to infinity, or on every field). On the compactified grid it radiates nothing: the imaginary part of the degree-2 trial response is 8e-20, against 1.0e-5 with the edge at 19 $r_e$ (401 nodes).

## Added procedures

Searches: `rg -n -i "tensor.harmonic|transverse.traceless|plgndr|trace_split|jet_product|jet_power|jet_matmul" src`, the R2 reuse search, and body reads of every hit.

| Procedure | Reuses | Nearest body and why it cannot serve |
|---|---|---|
| `dirac_tensor_harmonics` | `plgndr`, `angular_derivative_matrices`, `dposv` | `qnm_tensor_grid_mod.f90:64`: local cylindrical helicities, no harmonic dual |
| `dirac_frame_jets` | `jet_matmul` | `axisymmetric_fluid_rows_mod.f90:102`: four circular potentials, no trace-free tensor or meridional shift |
| `jet_product` (3 lines) | the product rule of `jet_matmul` | a scalar entry to that body, no new rule |
| `jet_power` | none | `ad_mod.f90`: first derivative only; `stationary_metric_mod.f90:330-337`: inline for $\sin^{-2}\theta$ only |
| `dirac_harmonic_rows` (with `row_components`) | `project_dirac_rows`, `displacement_point` | `qnm_tensor_grid_mod.f90:178`: ten phased helicities and Lorenz-reduced rows |
| `assemble_dirac_harmonic_operator` (with its internal sources and readout) | `qnm_radial_blocks`, `assemble_qnm_metric_band(radial_block=)`, `quadratic_block_terms`, `prepare_displacement_projection`, `displacement_grid_stress`, `displacement_projection_column` | `dirac_qnm_mod.f90:250`: five real collocated fields; `displacement_qnm_mod.f90:410,480`: forcing and readout in helicities |
| `restrict_spherical_operator` | `dirac_radial_profiles`, `dirac_pencil` (now public) | none: it selects the landed monopole pencil |
| `evaluate_dirac_pencil` | `quadratic_block_value`, `block_row_scale`, `solve_block_system`, `subtract_block_product` | `displacement_qnm_mod.f90:651`: ten helicities, phase on every field |

No tensor-grid, mode or displacement signature changed. `project_dirac_rows` gained optional arguments; its callers are `dirac_qnm_mod`, the new module and the Dirac test.

## Gates

N1 and SLy_SRq at $e_c=2\times10^{15}$, 401 nodes, 8 rays, MDIV 41, trials (8,2), degree 15 (width 107), one thread. Every row is in the [TSV](qnm_rotating_dirac_stage2.tsv).

| Check | Bar | N1 | SLy | Verdict |
|---|---:|---:|---:|---|
| [M] Landed Dirac pins, four cases | bitwise | identical | (N1 cases only) | pass |
| [M] Five-field against single-ray roots, worst | 1e-12 | 5.69e-13 (F, H1) | 2.00e-13 (F–H3) | pass |
| [M] Raw step, restricted, frozen / eigenvalue, worst | 1e-12 | 5.67e-13 / 5.78e-13 | 1.91e-13 / 1.79e-13 | pass |
| [M] Difference from the monopole pencil, worst | 1e-14 | 6.85e-16 | 6.13e-16 | pass |
| [M] Raw step, unrestricted, frozen / eigenvalue, worst | 1e-12 | **1.258e-12 / 1.255e-12** (F) | 7.67e-14 / 6.71e-14 | **N1 MISSED** |
| [M] Forbidden operator entries over their row | 1e-12 | **1.14e-11** | **1.75e-11** | **MISSED** |
| [M] Forbidden sources, row scaled, per node | 1e-12 | **1.90e-7** | 2.13e-14 | **N1 MISSED** |
| [M] Forbidden readout over its row | 1e-12 | 2.86e-14 | 6.03e-14 | pass |
| [M] Cross-degree pencil, unrestricted | 1e-12 | **3.01e-12** | 5.65e-13 | **N1 MISSED** |
| [M] Rows = columns, degree 0 / 1 / even / odd | 6/3/10/4 | all degrees | all degrees | pass |
| [M] Radial order, fluid and vacuum node | 8/4/14/6 ± 0.05 | max gap 0.0054 | max gap 0.0055 | pass |
| [M] Outer conditions | 4/2/7/3 | all degrees | all degrees | pass |
| [M] Full rank, column then row scaled, rcond at degree 2 | 1.42e-14 | **9.69e-16** | **5.80e-16** | **MISSED** |
| [M] Same, row scaling of the evaluation only (reported), worst | none | 5.29e-11 | 3.79e-11 | reported |
| [M] Wrong variant, free auxiliary constant | loses rank | 7.2e-21 | 1.1e-21 | pass |
| [M] Reciprocal quadrupole (nonzero control only) / its monopole response | >1e-6 / 0 | 19.1 / 0 | 34.6 / 0 | pass |
| [M] Flat R5 columns, worst / weakest wrong variant | 1e-11 / fails | 1.67e-15 / 0.0156 | as N1 | pass |
| [M] Axis 0.80: reconstruction / stage-I metric / Dirac / structure | 1e-12, last 64ε | 3.3e-16 / 1.6e-15 / 1.3e-15 / 1.2e-15 | not run | pass |
| [M] Degree guard, spherical / axis 0.80 | 1e-12 | 1.09e-16 / 6.94e-17 | 6.52e-17 / not run | pass |
| [M] $dS/d\omega$ against a centred difference, spherical / 0.80 | 1e-5 | 1.44e-8 / 2.59e-8 | 1.26e-8 / not run | pass |

The difference form is close to zero by construction, since R4 prescribes the identical block. It tests the identification of the radial trials against an independently prepared (8,0) pencil. The derivative's max-entry measure is set by the radial trials. At degree 5 the nonradial block on its own scale gives 5.2e-9 (sphere) and 9.5e-9 (axis 0.80).

The flat known answers cover degrees 0–3 at two radii and one complex frequency. No independent answer tests the curved rotating rows beyond the identities above.

## Missed measures

Each was tested against at least two candidates. No production fix was attempted.

1. **Rank at degree 2 under column scaling.** [M] The soft vector has $A=2B=2G$ constant from 0.02 to 100 $r_e$ and a shift linear in $r$, the form of a linear residual gauge vector. Its rcond is 9.7e-16 / 9.7e-14 / 5.8e-13 for outer gaps $1-s_{\max}$ of 1e-9 / 1e-7 / 1e-5, and 3.9e-15 / 9.7e-16 / 2.6e-16 at 201 / 401 / 801 nodes (degree 0 also drops below the threshold at 801, 1.02e-14). A true deficiency (the wrong variant) gives 3e-25 to 4.5e-23 under this scaling. With row scaling alone every degree has full rank at 401 and the wrong variant still fails. Exact rank is invariant under diagonal scaling. The estimate's column scaling (`tests/qnm/dirac_harmonic_checks.f90`, `assert_assembled_counts`) exposes that soft vector. Truncation lifts its rcond over the bar, yet it still falls 7.8–15× per doubling of the nodes (below), so neither the far zone nor the scaling alone accounts for it. Whether an exterior map removes the soft vector is unverified.
2. **Forbidden operator entries.** [M] The worst row is $E_{r\phi}$, degree 1, node 2, growing from 7.8e-13 at degree 5 to 1.1e-11 at 15. An exact flat shell at that radius gives 5.1e-12 and 1.2e-10 in a node-level measure, so the donor is not needed. Analytic angular jets give the same class (6.0e-12, 9.6e-11), so the derivative matrices are not the cause. The cause is cancellation in forming and projecting the pointwise rows near the coordinate centre (`dirac_harmonic_mod.f90:335-341`); those two stages were not separated.
3. **Forbidden sources, N1.** [M] The worst node is 202, the first dry node (at degree 5 the only one over the bar). The surface lies 5e-10 in $s$ outside node 201, and the resulting moment on node 202 (6.2e-14) differs between rays by 4.4e-7 relative, from a per-ray surface root spread of 1e-15 (`perturbation_grid_mod.f90:85,142`). Copying one ray's moment lowers the measure from 7.07e-8 to 5.7e-14 at degree 5. Against the equation row the forbidden source is 5.2e-16 (reported).
4. **Cross-degree pencil, N1.** [M] Removing forbidden operator entries lowers 3.01e-12 to 4.9e-14, while removing source or readout entries leaves it. Clearing only the radial trace-free row gives 4.0e-13, only nodes 2–7 gives 1.5e-13. Same class as item 2.
5. **Unrestricted raw step, N1 F.** [M] −1.258e-12 at degree 15 and −8.94e-13 at degree 5, against the seed's own gap of 5.69e-13. The analytic-jet variant gives −1.465e-13 at degree 5 and −1.790e-12 at 15, so it is not a fix. This is consistent with rounding in the unrestricted monopole rows; the contributing operation was not isolated.

Rulings (Continuation 2): all five stay MISSED under their registered definitions. Item 1 is not yet a design stop. Items 2 and 4 are recorded misses without a change of the row construction. Item 3 gets neither a redefinition nor a donor change, and its equation-row number stays a reported diagnostic. Item 5 is a recorded miss. Landing with any of them is the owner's decision.

## Degree-2 discriminator: truncated perturbation grids

[M] N1 sphere, degree 5, $\lambda=0.72532622350237363i$, the same provisional rows on prefixes of the perturbation grid ending at the nested nodes $s/s_{\max}=0.95$ and 0.90 (19 and 9 $r_e$). No prefix was refused (`displacement_qnm_mod.f90:211` accepts any shorter grid). Two ladders at 201 / 401 / 801: each resolution on its own equilibrium, and all three on one frozen 801 equilibrium (strides 4 / 2 / 1). A prefix differs from the full grid only by its edge rows and the one-sided background jets at its last three nodes.

**Correction of the S1 finding.** The S1 response $|(A^{-1})_{jj}|s_j$ is a unit nodal source times a row scale, hence of order $1/h$, and is no convergence measure. [M] On $u''+2u'/r-6u/r^2=b$, which the same stencils solve to 1.1e-7 / 1.9e-9 / 1.1e-11 relative, it returns 24.05 / 48.11 / 96.62 (ratios 2.000, 2.008). At degrees 3 and 5 its order is −1.00 to −1.01 on every grid. The reported 20.04 / 19.13 / 59.52 reproduce, but by themselves showed no divergence of the solution. The quoted 4.5 % endpoint shift changed the equilibrium with the endpoint and was no far-zone test either. The smooth response $\int bz\,dr$ replaces it as the well-posed measure, with $b=(1-\xi^2)^6$ on $s\in[0.60,0.72]$ in the shear row. The verdict is the same under both.

| Degree 2, edge, ladder | Order: point | Order: smooth | Last smooth change, relative | rcond column+row, 201 / 401 / 801 | rcond row only | Block residual |
|---|---:|---:|---:|---|---|---|
| [M] 19 $r_e$, own | −0.15 | 0.45 | 9.4e-3 | 2.7e-12 / 1.8e-13 / 1.61e-14 | 1.2e-9 / 1.7e-10 / 2.7e-11 | 1.2 / 1.9 / 5.5e-12 |
| [M] 19 $r_e$, frozen | 1.31 | −2.81 | 3.5e-2 | 2.2e-12 / 1.5e-13 / 1.61e-14 | 9.9e-10 / 1.5e-10 / 2.7e-11 | 1.2 / 2.2 / 5.5e-12 |
| [M] 9 $r_e$, own | −0.82 | 0.16 | 8.3e-2 | 2.9e-12 / 3.0e-13 / 3.5e-14 | 4.6e-10 / 7.5e-11 / 1.3e-11 | 2.5 / 4.6 / 12e-12 |
| [M] 9 $r_e$, frozen | −1.37 | −3.08 | 1.9e-1 | 2.5e-12 / 2.7e-13 / 3.5e-14 | 4.0e-10 / 6.9e-11 / 1.3e-11 | 2.6 / 5.2 / 12e-12 |
| [M] full grid, own | −5.55 | 1.07 | 5.5e-1 | 4.4e-15 / 8.9e-16 / 2.5e-16 | 6.7e-11 / 5.5e-11 / 5.4e-11 | 0.24 / 1.8 / 8.2e-12 |

| Smooth order, degree 4 / 3 / 5 | Own | Frozen |
|---|---|---|
| [M] 19 $r_e$ | 1.94 / 1.99 / 1.99 | 4.07 / 4.51 / 5.96 |
| [M] 9 $r_e$ | 2.39 / 1.99 / 1.99 | 5.47 / 5.16 / 5.95 |
| [M] full grid | 0.46 / 0.32 / 1.98 | 1.32 / 0.69 / 3.97 |

[M] The metric part of the pencil for the gradient degree-2 trial has order 2.42 / 2.56 (19 / 9 $r_e$) on the own ladder and 0.42 / 0.37 on the frozen one. At 401 nodes the two equilibria differ by 1.1e-5 in mass. The degree-2 smooth response moves by 4.5e-2 / 2.3e-1 between them, degrees 3–5 by about 2.8e-5.

**Verdict, by the pre-registered branches:** degree 2 converges at neither radius under either measure or ladder (bar 1.5), so **(c) interior rows are not excluded**. The registered rcond passes at both radii. At 801 nodes and 19 $r_e$ it is 1.61e-14 against 1.42e-14, a near-marginal pass, and it is falling with refinement. Branch (a) alone fails its convergence condition for degree 2. For degrees 3 and 4 the far zone is implicated, since truncation restores their convergence. [A] The sensitivity to the donor fits a soft vector amplifying input and rounding errors, which these runs do not separate from an interior defect.

## Manufactured discriminator: flat degree 2 (Continuation 3)

Exact flat vacuum, the production rows, stencils and assembly, prefixes at 19 and 9 $r_e$, 201 / 401 / 801, $\lambda$ as above. Definitions were fixed before the first run (`manufactured_plan.txt` in the bundle). The judged fields are ALL (the seven regular R5 columns, the smallest such sum with every field's exact maximum nonzero, as the scaling requires) and PAIR (gauge + wave, its zero fields scaled by its largest maximum). D1 puts exact values on the seven conditions and keeps $K,H_R,H_E$ collocated. D2 is the provisional rows with exact analytic data.

[M] Known answer: rows on exact jets ≤ 2.6e-15 at every node of every grid (bar 1e-11). The wrong coefficient gives ≥ 2.7e-7 there and errors of order one that do not converge. The assembled rows equal the node rows to 2.22e-16. Bold below: under the registered rank bar of 1.42e-14, which flat truncated grids also miss at 801 nodes.

| Closure, edge | Orders, every judged channel above 1e-9 | $A$ error, ALL, 201 / 401 / 801 | Voided by one refinement step | rcond row only | rcond column+row | error / truncation residual |
|---|---:|---|---|---|---|---|
| [M] D1, 19 | 4.39–6.37 | 5.1e-2 / 2.3e-3 / 6.1e-5 | PAIR $a$ | 7.3e-10 / 9.0e-11 / 1.2e-11 | 1.0e-12 / 6.6e-14 / **4.8e-15** | 1.0e3 / 2.1e3 / 4.1e3 |
| [M] D1, 9 | 4.23–6.98 | 3.6e-4 / 1.2e-5 / 2.7e-7 | PAIR $a,A,B,G,W_R,W_E$, smooth | 3.5e-10 / 5.3e-11 / 9.0e-12 | 1.3e-12 / 1.5e-13 / 1.8e-14 | 4.5e3 / 1.1e4 / 2.3e4 |
| [M] D2, 19 | 4.40–6.75 | 4.6e-2 / 2.0e-3 / 5.4e-5 | as D1 | 6.9e-10 / 8.5e-11 / 1.2e-11 | 8.0e-13 / 6.0e-14 / **4.5e-15** | 9.7e2 / 2.1e3 / 4.1e3 |
| [M] D2, 9 | 3.33–6.34 | 4.7e-4 / 1.6e-5 / 3.5e-7 | as D1 | 2.2e-10 / 3.4e-11 / 5.8e-12 | 8.0e-13 / 9.6e-14 / **1.2e-14** | 4.5e3 / 1.1e4 / 2.3e4 |
| [M] all ten edge values (reported), 19 | 5.03–6.99 | 2.2e-4 / 5.6e-6 / 8.5e-8 | PAIR $a$ | 1.6e-7 / 4.9e-8 / 1.6e-8 | 2.1e-10 / 3.6e-11 / 6.8e-12 | 12 / 14 / 17 |

**Verdict by the registered rules.** No channel fails the order bar in D1 or D2, and ALL passes both at both radii. PAIR cannot count as a pass: at 801 nodes and 9 $r_e$ one refinement step changes six channels by 18–22 % (working-precision and quad residual alike), and it removes the 1e-14 rounding in the identically zero $a$ at both radii. D1 is therefore no pass, which is the registered design stop, and D3 was not run. The label "interior discretisation" does not describe what failed: the truncation error converges, and with refinement every judged channel still does. D2 behaves as D1, so the provisional outer conditions are not the cause of this amplification.

**Attribution.**
- Failing fields: $A=2B=2G$ with equal relative errors (largest at the centre), and $W_R,W_E$ at the last node but one. [M] This is not the linear gauge vector, as first recorded here: that needs a constant $v_R/A$ error ratio, and the PAIR ratio at 19 $r_e$ falls 0.026 / 0.015 / 0.009.
- [M] The truncation part comes from $H_E,H_R$ (`dirac_harmonic_mod.f90:378-387`) on the one-sided outer stencils (`ope_eq_mod.f90:250-268`), the rounding part from the same two rows on the centred stencils (`ope_eq_mod.f90:272-277`).
- [M] The measured locus of the amplification, which is not by itself its cause, is the collocation of **both Dirac rows at the outer node** (`dirac_harmonic_mod.f90:507-508`, as R2:59 prescribes: "Retain K and Dirac"). Error over residual grows 1.9–2.5× per halving of $h$ and the row-scaled rcond falls as $h^p$, $p$ = 2.6–3.0. At 801, replacing either $H_R$ or $H_E$ there by its exact value raises rcond 217–546× (row) and 684–2063× (column+row) and cuts the $A$ error 455–4446×. Replacing $K$ changes neither.
- Those replacements add an eighth condition to R1's seven, so they locate the defect and are **not a fix**. Whether the repair moves a condition or a collocation, at the edge or at the centre, was not tested.
- [A] On the star the same amplifier acting on the jump of the matter coefficients at the surface would explain the non-convergence and the donor sensitivity. Continuation 4 finds that the closure which removes the growth from flat D1 reduces the donor sensitivity but does not restore convergence (below).

**What remained then:** a design ruling on which end each first-order row is collocated at, with the R1 / R5 counts rechecked, then D1 / D2 again and D3 (Continuation 4). An exterior map that retains both Dirac rows at its matching node as R2:59 says would inherit this closure, so it does not by itself remove the defect.

## Closure repair (Continuation 4, amendment 1)

A1 collocates $K,H_R,E_{r\theta}$ at the last node for polar degree ≥ 2, with $W_E=0$ in the slot of $H_E$ (`A1.patch` in the bundle: one changed and two added lines at `dirac_harmonic_mod.f90:507-523`, plus a comment). Scratch copy only. Under amendment 1 a refinement void is exempt per solve when that solve's three errors are ≤ 1e-9, and order is never exempt. On the stored logs the analyser returns D1ten 0, D1 6, D2 6, wrong variant 38 of 44, as required. The new harness reproduces the stored D1ten byte for byte, and the landed star ranks to every printed digit.

| Test | Failing of 44: order / old rule / amended | Orders, scalar; shift; tensor; $u$; $W$ | Error over residual, 19; 9 $r_e$ | rcond at 801, row / column+row, 19; 9 $r_e$ |
|---|---|---|---|---|
| [M] landed D1 | 0 / 8 / **6** | 4.23–6.98, all classes | 1.0e3→4.1e3; 4.5e3→2.3e4 | 1.21e-11 / 4.83e-15; 9.01e-12 / 1.82e-14 |
| [M] A1 D1 | 0 / 8 / 0 | 5.34–6.99; 5.35–6.41; 5.15–6.71; 5.22–6.38; 4.57–6.57 | 45→61; 231→288 | 1.14e-9 / 4.66e-12; 1.73e-9 / 1.28e-11 |
| [M] A1 D2 | 0 / 3 / 0 | 4.42–6.13; 4.84–7.27; 3.55–5.53; 5.22–6.38; 4.57–6.57 | 163→377; 313→899 | 2.61e-10 / 7.76e-13; 3.52e-10 / 2.16e-12 |
| [M] A1 D3, frozen 801 donor | 0 / 0 / 0 | 3.58–5.52; 4.65–5.69; 3.58–5.53; 5.23–6.40; 3.58–5.52 | 156→380; 317→1013 | 3.56e-10 / 1.42e-12; 4.23e-10 / 3.12e-12 |

- [M] Controls fail: D1wrong 40 of 44, D3wrong (flat right side on the curved operator) 44 of 44. D3 takes every production node row, ends included, on the exact jets, so it has one closure variant.
- [M] A1 cuts the $W_R$ error at 801 by 118–523× and the D1 tensor error by 268–674× (ALL). Scalars, shift and $u$ move at most 1.1× in D1 there. D1's amplification grows 1.11–1.20 per halving, against 1.92–2.45 landed and 1.14–1.20 with ten edge values. D2 and D3 still grow 1.45–1.96. The selector's $W$ flag is also set for D3 at 9 $r_e$, but there $W_R,W_E$ peak at two different nodes, $s=0.25$–0.28, not together at the edge. A1 passed, so A2 was not spent.
- [M] $H_E$, no longer collocated, has a raw edge residual that converges at order 4.2–5.9 and is 2.4–8.9× its value on exact nodal data. $H_R$ stays ≤ 4e-13.
- Mechanism: the unseen $W$ sawtooth is an inference whose flat D1 prediction held. R8 passed (dispatcher run): counts, centre ranks, stencil and envelope blocks. **Which three sawtooth envelopes the centre retains is OPEN**: six triples reproduce the stored replacements, two of them with no shift envelope, so "one envelope per block" is not supported. A1 and A2 have full leading edge rank on all six, a pure-eigenvector result that predicts neither amplification nor convergence. On those two triples both determinants are proportional to $\lambda$: **neither closure is shown admissible at the static limit.**

| Star ladder, degree 2 (bar 1.5) | 19 own | 19 frozen | 9 own | 9 frozen |
|---|---:|---:|---:|---:|
| [M] Smooth order, landed → A1 | 0.45 → **0.30** | −2.81 → **0.88** | 0.16 → **0.84** | −3.08 → **−1.62** |
| [M] Last relative change, landed → A1 | 9.4e-3 → 6.1e-4 | 3.5e-2 → 5.7e-4 | 8.3e-2 → 8.5e-4 | 1.9e-1 → 7.9e-4 |
| [M] Production forcing and readout (trial), order | 2.42 → 1.98 | 0.42 → 2.11 | 2.56 → 2.02 | 0.37 → 2.17 |

- [M] Degrees 3–5 pass at both radii and ladders (1.99–5.96; degree 4: 1.99–4.09). The degree-2 rank passes all ten checks (≥ 1.41e-12). The donor move at 401 falls from 4.5e-2 / 2.3e-1 to 1.2e-3 / 1.6e-3, still 41–58× degree 4's.
- [M] Degree 4 (reported), landed → A1 at 801, 19; 9 $r_e$: column+row 4.97e-12 → 4.53e-10; 3.94e-12 → 1.22e-9, row only 2.21e-9 → 2.14e-9; 9.05e-10 → 5.63e-9. The predicted defect shows under column scaling, only partly under row scaling.
- [M] On the full compactified grid A1 changes nothing: degree-2 rcond 4.37e-15 / 8.93e-16 / 2.47e-16 and order 1.07 as landed. [D] S1 miss 1 would stand under A1.

**Verdict: A1 passes D1, D2 and D3 and FAILS the star ladder (4 of 26 judged measures, all degree-2 orders). Stop: src, the R2 text and the S1 gate are untouched.** Continuation 3's branch for a passing D3 names forcing or readout. That label is not established: the failing response uses neither production body, and the trial that uses both now has order 1.98–2.17. The cause is open. [A] Candidates: (i) rounding of the unrefined star solve ($\epsilon$/rcond up to 1.6e-4 against changes of 5.7e-4), separated by one quad-residual refinement of the same five cases; (ii) error in the node coefficients, to which D3 is blind because its right side uses the same rows; (iii) the non-smooth response at the surface, which a smooth manufactured field lacks.

## Reach and sentinels

[M] Against an isolated `8b62c3a` build, 60 library objects (including every caller, `analysis_mod` among them) and 10 test objects are byte-identical. Only `dirac_qnm_mod` and its test differ, plus the new module. Outputs are byte-identical after removing timing fields for the four landed Dirac cases, static tide, neutral (`test_m0_rotating`), displacement, IL (`test_potential_qnm`) and the Lorenz $m=0$ block (`Cont/properties.dat`, rotating).

[M] A `-fcheck=all` build of the changed sources ran the harmonics case at 201 nodes, degree 5: no bound or argument error, 132 passed and the rank measure of item 1 failed.

## Resources and reproduction

| Job | Wall s | Peak RSS |
|---|---:|---:|
| [M] N1 degree 15 (sphere and axis 0.80) | 51.85 | 3.691e9 B |
| [M] SLy degree 15 (sphere) | 42.68 | 3.691e9 B |
| [M] N1 degree 5 | 26.37 | 6.46e8 B |
| [M] Analytic-jet discriminator, degree 15 | 35.69 | 3.625e9 B |
| [M] Base build, selected targets, `-j 2` | 38.07 | 5.62e8 B |
| [M] Truncation ladders, five runs (801: 56.32 s) | 143.41 | 1.511e9 B |
| [M] Manufactured ladders and attribution, four runs | 120.34 | 1.062e9 B |
| [M] A1 flat ladder, four runs (one stopped on a scratch assert) | 76.67 | 9.61e8 B |
| [M] A1 D3 and star ladder, five runs (801: 110.85 s) | 276.16 | 1.748e9 B |

No job reached 4 GiB or changed the host swapout counter. It read 164360 until Continuation 4 and rose to 164400 between two of its jobs, with other sessions active.

```sh
cmake -S . -B build-test/s1 -DCMAKE_BUILD_TYPE=Release -DGRASS_PARAMETER_PANEL="$PWD/tests/CI/para_panel.f90"
cmake --build build-test/s1 -j 2 --target test_dirac_qnm neutral_polytrope_table
ctest --test-dir build-test/s1 -R '^(neutral_polytrope_table|create_output_dirs)$'
build-test/s1/tests/test_dirac_qnm tests/qnm/dirac_qnm_five_field.nml harmonics   # exits 1 on the misses
build-test/s1/tests/test_dirac_qnm tests/qnm/dirac_qnm_sly.nml harmonics          # exits 1 on the misses
```

The logs, the disposable truncation, manufactured and closure probes and their commands are in `qnm_rotating_dirac_stage2_evidence.tar.zst` (md5 `7f6337baf01757d2a2d68b0ad07cc44a`, with a MANIFEST of per-file md5).

The SLy case needs the untracked `eos/SLy_SRq.dat` (SHA-256 `7b3478128ac365f4792a64cb7f9e7147c3cf6daeadaf6baf1f7e65fc2b93df48`), copied here from the stage-I worktree. The harmonics case has no CTest row while its measures are missed.

Harness corrections, inputs and tolerances unchanged: one endpoint scan ran a stale scratch binary (zsh did not split a flag variable), one varied `SMAX` after `DS` was formed, and one started after a refused build was stopped while waiting for the lock. None is reported, and the scan above is the valid repeat. The first SLy run stopped on the absent table. In Continuation 4 a new scratch assert demanded exactly zero centre residuals where the stored known answer is 6.2e-17. It was corrected to the registered 1e-11, with the original kept in the bundle.

Not run: T2–T5 and the zero-spin intercept (S3), the exterior map and matching radius (S2, withdrawn), the angular-cutoff qualification, the manufactured incoming field, rotating SLy or BU, attempt A2, the S1 gate and sentinels under A1, the landed closure on D3, refinement of the star solves, timing windows, the full label set.
