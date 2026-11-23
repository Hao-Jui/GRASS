# IL QNM mixed-derivative coefficient

_2026-11-22. Base `f39f467`. Proposal 4 of the [IL optimisation study](il_math_study_2.md#24-proposal-4--the-mixed-derivative-products-are-roundoff-off-the-surface-support). The local identity passes._

## Jet 5 in the IL operator

The ten reduced metric rows use the symmetric Hessian jet order `(1, r, theta, rr, rtheta, thetatheta)`.
The band assembly maps jet 5 to `Dr(i,ii)*Dt(j,jj,k)`. The potential trial coefficients supply a separate stress right-hand side.
[qnm_metric_rows_mod.f90:17–19](../../src/qnm/qnm_metric_rows_mod.f90#L17-L19), [132–140](../../src/qnm/qnm_metric_rows_mod.f90#L132-L140), [qnm_tensor_grid_mod.f90:467–491](../../src/qnm/qnm_tensor_grid_mod.f90#L467-L491), [potential_qnm_mod.f90:946–968](../../src/qnm/potential/potential_qnm_mod.f90#L946-L968)

| Code path | How it handles jet 5 |
|---|---|
| Pointwise curvature | `qnm_node_block` forms each unit jet, evaluates the reduced curvature, and projects back to helicity. Assembly adds the supplied matter block. [qnm_tensor_grid_mod.f90:199–228](../../src/qnm/qnm_tensor_grid_mod.f90#L199-L228), [469–476](../../src/qnm/qnm_tensor_grid_mod.f90#L469-L476) |
| Coefficient-form curvature | `vacuum_nodes` samples jets 4–6 at `lambda=1` and copies them for the other frequency samples. The reconstructed vacuum block is the base of `nodes`, which is supplied in full to assembly. [potential_qnm_mod.f90:1399–1436](../../src/qnm/potential/potential_qnm_mod.f90#L1399-L1436), [1687–1691](../../src/qnm/potential/potential_qnm_mod.f90#L1687-L1691), [1742–1747](../../src/qnm/potential/potential_qnm_mod.f90#L1742-L1747) |
| Lorenz subtraction | `complete_jets` supplies jet 5 to both Hessian slots. Both raw `ricci` and the symmetric gradient of `C` can contribute. The assembled rows use their difference, with no separate Lorenz rows. [qnm_metric_rows_mod.f90:54–72](../../src/qnm/qnm_metric_rows_mod.f90#L54-L72), [132–140](../../src/qnm/qnm_metric_rows_mod.f90#L132-L140), [stationary_metric_mod.f90:514–534](../../src/perturbation/stationary_metric_mod.f90#L514-L534) |
| Pointwise matter | `potential_node_sources` visits all six jets. For a pure jet 5, the metric value and first gradient are zero. The stress uses only these inputs and the first jets of the potential. [potential_qnm_mod.f90:1275–1306](../../src/qnm/potential/potential_qnm_mod.f90#L1275-L1306), [qnm_metric_rows_mod.f90:73–82](../../src/qnm/qnm_metric_rows_mod.f90#L73-L82), [potential_closure_mod.f90:168–193](../../src/qnm/potential/potential_closure_mod.f90#L168-L193) |
| Coefficient-form matter | The ordinary pointwise pole terms add only jets 1–3. The lambda-derivative application also adds the ordinary pole terms only to those jets. [potential_qnm_mod.f90:1708–1728](../../src/qnm/potential/potential_qnm_mod.f90#L1708-L1728), [1907–1934](../../src/qnm/potential/potential_qnm_mod.f90#L1907-L1934) |
| Outgoing phase | `chi=(1-s) exp[-lambda_phi (r-2M log(1-s))]` depends only on radius. Its mixed transform has `T(5,5)=1` and `T(5,3)=d_r log(chi)`. The latter maps a first angular jet into the mixed derivative of the phased field. The sign change for incoming phase affects the slope only. [qnm_tensor_grid_mod.f90:135–172](../../src/qnm/qnm_tensor_grid_mod.f90#L135-L172), [203–217](../../src/qnm/qnm_tensor_grid_mod.f90#L203-L217) |
| Compactification and regularity | `r=r_e s/(1-s)` gives `d_r=(1-s)^2/r_e d_s`. The angular map uses `z=cos^2(theta)` and `sin^q(theta) cos^p(theta)` with `q=abs(m-spin)` and IL's even sector. All radial powers in the metric frame enter through its Jacobian and `varpi=r sin(theta)`. Multiplication by these smooth factors and both separate coordinate maps preserves the zero mixed coefficient. Potential trials have separate radial factors and harmonics and supply only first jets. [perturbation_grid_mod.f90:612–655](../../src/perturbation/perturbation_grid_mod.f90#L612-L655), [qnm_tensor_grid_mod.f90:50–132](../../src/qnm/qnm_tensor_grid_mod.f90#L50-L132), [potential_qnm_mod.f90:605](../../src/qnm/potential/potential_qnm_mod.f90#L605), [626–634](../../src/qnm/potential/potential_qnm_mod.f90#L626-L634), [trial_functions_mod.f90:68–94](../../src/perturbation/trial_functions_mod.f90#L68-L94) |
| Surface moments | The first radial moment of the theta-jet stress coefficient adds `r_e/(1-s_i)^2 * first_moment(:,:,3,i)` to jet 5. The first moment includes the source-to-row phase ratio `chi(x)/chi(s_i)` at both product points and kernel subtraction nodes. Both assembly routes write on the same receiving interval. The coefficient form also writes the first and second lambda derivatives there. [potential_qnm_mod.f90:997–1046](../../src/qnm/potential/potential_qnm_mod.f90#L997-L1046), [1957–2045](../../src/qnm/potential/potential_qnm_mod.f90#L1957-L2045) |
| End rows | The centre uses a ray-averaged first radial derivative with the phase slope. The IL outer row uses the sixth radial difference. [qnm_tensor_grid_mod.f90:442–465](../../src/qnm/qnm_tensor_grid_mod.f90#L442-L465) |

The IL node set where the coefficient can be nonzero is `S = {(i,j) : surface_first(j) <= i <= surface_last(j)}`.
For each ray, `c = find_cell(s,cutoff(j))` and `b` is the first index found by scanning `c:1` downwards for the
tail-join enthalpy test, with fallback `b=1`. The bounds are `max(2,b-7)` and `min(n_s-1,c+6)`.
The interval includes receiving rows on the vacuum side and can contain individual zero blocks.
[perturbation_grid_mod.f90:193–195,211–236](../../src/perturbation/perturbation_grid_mod.f90#L193-L236), [potential_qnm_mod.f90:711–713](../../src/qnm/potential/potential_qnm_mod.f90#L711-L713)

## Caller verdict and proposed skip

Call sites enumerated with `rg -n -i 'call assemble_qnm_(field|metric)_band\b' src tests records/qnm`.
The metric wrapper forwards to the shared assembler. [qnm_tensor_grid_mod.f90:304–324](../../src/qnm/qnm_tensor_grid_mod.f90#L304-L324)

| Caller | Node set where jet 5 can contribute |
|---|---|
| IL pointwise and coefficient form | `S`. The local curvature and matter coefficients vanish by the identity. End rows contribute zero by construction. [potential_qnm_mod.f90:967](../../src/qnm/potential/potential_qnm_mod.f90#L967), [1746](../../src/qnm/potential/potential_qnm_mod.f90#L1746) |
| `m=0` displacement, both operator paths | Empty. The curvature is the same reduced operator. The displacement stress only fills jet 1 and surface density moments are right-hand-side terms. [displacement_qnm_mod.f90:329–330](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L329-L330), [349–383](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L349-L383), [397–405](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L397-L405), [424–440](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L424-L440), [787–788](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L787-L788) |
| Meridional Dirac | Raw radial momentum has a mixed shift jet at every `i=2:n_s-1` and ray. For the cylindrical radial shift the coefficient is `n^t g^{theta theta} r cos(theta)/2` in the row stored as `TRACE`. The alternate trace is first order. Assembly takes the mean-free radial momentum, which cancels it on a single ray. The centre and supplied outer rows have no mixed jet. [dirac_qnm_mod.f90:297–342](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L297-L342), [379–381](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L379-L381), [513–529](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L513-L529), [569–582](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L569-L582), [625–669](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L625-L669), [qnm_tensor_grid_mod.f90:493–498](../../src/qnm/qnm_tensor_grid_mod.f90#L493-L498) |
| Radial Dirac | Empty. The single-ray `radial_block` uses three jets `(value, d_r, d_rr)` and returns before the tensor stencil. [dirac_qnm_mod.f90:269–277](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L269-L277), [382–384](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L382-L384), [qnm_tensor_grid_mod.f90:425–440](../../src/qnm/qnm_tensor_grid_mod.f90#L425-L440) |
| Metric wrapper with no closure | Empty by the same reduced identity. The test callers also exercise a supplied value-jet-only block. [qnm_tensor_grid_mod.f90:469–476](../../src/qnm/qnm_tensor_grid_mod.f90#L469-L476), [test_qnm_tensor_grid.f90:148](../../tests/qnm/test_qnm_tensor_grid.f90#L148), [test_qnm_block_sweep.f90:133–149](../../tests/qnm/test_qnm_block_sweep.f90#L133-L149) |

Pass an optional caller-supplied logical node mask to `assemble_qnm_field_band`. At each node, form
`Dr(i,ii)*Dt(j,jj,k)` only if the mask enables it. Otherwise set `jet_map(5)=0` before the existing zero-map test.
Use the same map for the projected-row correction. IL enables `S`, displacement enables no nodes, and meridional
Dirac can leave the mask absent. The default keeps mixed products on for arbitrary supplied blocks.
The assembler cannot infer support from the argument flags, and exact equality on a numerically cancelled block
misses the roundoff entries. [qnm_tensor_grid_mod.f90:373–385](../../src/qnm/qnm_tensor_grid_mod.f90#L373-L385), [478–499](../../src/qnm/qnm_tensor_grid_mod.f90#L478-L499)

## Symbolic check and dispatcher result

On W2, the local coefficient of `d_r d_theta` is identically zero in all ten reduced helicity rows for every metric
unknown, in vacuum and matter. The independent potential column in matter also has zero mixed coefficient.
The local probe sets the field value and first derivatives to zero. Surface-package contributions and terms
of any derivative order other than two lie outside its scope. The off-diagonal metric recovers `-g^{r theta}`
on the physical jet diagonal with the mixed chart and regularity weight in the transformed unknowns.
[W2 specification](il_surface_package_design.md#L94-L96), [Wolfram check](../../wolfram/egal_il_mixed_coefficient.wl)

Reuse search `rg -n -i 'helicity|cylindrical|sourceAssignment|traceReversedVariation' wolfram` and the caller search above.
No new named functions. Reused held Einstein setup, Ricci, Lorenz, IL closure, and trace-reversal bodies.
The frame is the ten-column Fortran frame, including its `varpi` factors. The existing Wolfram spin-two projection
covers only two rows in an orthonormal frame. [egal_fullgr_einstein.wl:10–44](../../wolfram/egal_fullgr_einstein.wl#L10-L44), [egal_fullgr_pointwise.wl:60–67](../../wolfram/egal_fullgr_pointwise.wl#L60-L67), [93–125](../../wolfram/egal_fullgr_pointwise.wl#L93-L125), [egal_rotating_dirac.wl:283–288](../../wolfram/egal_rotating_dirac.wl#L283-L288)

Run `./wolfram/run_il_mixed_coefficient.zsh` from the checkout. Registered Wolfram wall limit 20 min. Estimated peak tree RSS
below 1 GiB for one in-memory four-dimensional tensor stage and 10-by-10 coefficient matrices. The seven held
sources total 206,018 bytes on disk and kernel history retains zero inputs and outputs. Formosa's watchdog caps
the tree at 2 GiB.

Run 1 import failure. The IL setup reset the loader's shared flag before the selector and gradient loaded.
The loader now uses a separate flag, matches held definitions directly, and prints four counts. [IL92 13–22](../../wolfram/egal_il92_full_gr.wl#L13-L22), [54–57](../../wolfram/egal_il92_full_gr.wl#L54-L57)

Run 1 exit handling. The watchdog reported exit 2 and the dispatcher's calling shell saw 0.
The runner now requires the exact `IL_MIXED=PASS` line and a successful watchdog command.

Run 2 lookup failure. `firstZ` ran under the gauge catalogue and `covUCov` resolved to zero candidates.
The gauge catalogue now receives the existing held definition. [Einstein 27–28](../../wolfram/egal_fullgr_einstein.wl#L27-L28), [Gauge 142–144](../../wolfram/egal_fullgr_gauge.wl#L142-L144), [IL92 25–36](../../wolfram/egal_il92_full_gr.wl#L25-L36)

The preflight checks 32 held lookups with the imported selector's owner rules and match filter. This includes
the two inventory lookups for `covUCov`. It also gathers failures from IL92 registration. It prints one line per
failing key with the counts for all affected inventories before releasing any stage body.

| Inventory | Held definitions used by the stage |
|---|---|
| Six-field geometry and curvature | `bg` 853, `gPerturbed` 188, `inversePerturbed` 189, `connectionSeries` 190, `connectionBackground` 193, `connectionVariation` 194, `ricciVariation` 31 (the selector rejects the cached variant at 29). [egal_six_field.wl](../../wolfram/egal_six_field.wl), [Selector 27–42](../../wolfram/egal_m0_general_omega.wl#L27-L42) |
| Six-field geometry extensions | `covUCov` 186 (nested in `firstZ`), `covH` 139, `metricVelocity` 135, `covMetricVelocity` 137. The shared `grad` helper used by the gauge and closure comes from `gradLogUt` 68 through IL92 39–44 and 54 and requests no keys. [verify_sf_velocity_discriminator.wls](../../wolfram/verify_sf_velocity_discriminator.wls), [egal_il92_full_gr.wl](../../wolfram/egal_il92_full_gr.wl) |
| Six-field trace reversal | `scalarBackground` 706, `raisedPerturbation` 716, `scalarChange` 717, `einsteinChange` 719, all requested by the trace-reversal body. [egal_six_field.wl](../../wolfram/egal_six_field.wl), [egal_fullgr_pointwise.wl:62–65](../../wolfram/egal_fullgr_pointwise.wl#L62-L65) |
| IL92 | `dh` 94, `enthalpy` 68, `huu` 91, `dMetricVelocity` 95, `forceUp` 97, `force` 99, `solvedSpatial` 287, `density28` 290, `pressure29` 293, `velocity` 91, `covVelocity` 111, `einsteinChange` 112, `einsteinBackground` 110. [egal_il92_full_gr.wl](../../wolfram/egal_il92_full_gr.wl) |
| Lorenz | `gaugeConstraint` 154, `firstZ` 142, `gaugeSubtraction` 158, plus the held `covUCov` at 186 above for `firstZ`. [egal_fullgr_gauge.wl:142–158](../../wolfram/egal_fullgr_gauge.wl#L142-L158) |

| Dispatcher check | Result |
|---|---|
| Imports, preflight and staging | Four imports, 32 held lookups, curvature and stress stages completed. |
| Chart, phase, helicity inverse and coefficient inputs | Five PASS, including stress dependence on metric and potential and both inverse-metric checks. |
| W2 vacuum and matter | Ten PASS each. All ten metric columns and the independent matter potential column are zero. |
| Off-diagonal metric control | Ten PASS. Diagonal in row order `{-1/12, -1/(12 Sqrt[2]), -1/12, -1/12, -1/(6 Sqrt[2]), -1/(12 Sqrt[2]), -1/12, -1/24, -1/6, -1/24}`. |
| Completion | `IL_MIXED=PASS`, runner exit 0. The log has 38 PASS markers, including 36 lines ending in `=PASS`, and zero FAIL markers. |
| Resources | `/usr/bin/time -l` reported 2.02 s and 94,011,392 bytes max RSS for the launcher. The watchdog printed `0 MiB`. Kernel wall time and peak RSS remain unmeasured. |

Dispatcher logs are `~/.celephais/logs/il_mixed_identity_run{1,2,3}.log`.
