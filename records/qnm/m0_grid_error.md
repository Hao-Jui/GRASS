# Nonrotating m=0 F grid error

2026-11-20. [P] Pinned source `f867260ef2bc4bd538891c05e778ef273f27154b`.
Fixed GR, uniform nonrotation, central energy density 2.0e15 g/cm³, 21 Legendre background angles,
8 displacement Gauss rays, (8,0) trials, coefficient form and equilibrium tolerance 1e-12 except named variants.
The EOS-lane seed/tolerance formula and sampled solver are shared by the full roots.
All runs require status 0, one certified root and pole/equator node counts 0/0.

[P] Commands run from `/private/tmp/grass-m0-grid-f867260.DcTTgz` unless stated.
`plan.md`, `patches/`, harness sources, and `logs/` reside there. Every configure, build, link
and solver run uses `/bin/zsh ./locked.zsh`, with `mkdir /tmp/GRASS-suite.lock.d`,
two build workers, one BLAS thread and `/usr/bin/time -l`. No production routines added.
[M] `md5 eos/{SLy_SRq,neutral_N1_K100}.dat` gives `ce6cc60a31ca995b20888d2f55ba76ce`
and `672a8a1fbbd060f0ac746c7d63fa1c2d`.
[M] Reused the EOS lane's matched OscillationTub output `SLy_SRq_radial_nominal.dat`,
1827.0550798716604 Hz (EOS record :107–116, :128–145). [P] Its GRASS seed is
1.405248354746930 using 7.69133e-4 per Hz. The archived converter/reference were reused
without re-solving the reference.

## D0. Known answer

[P] `/bin/zsh ./d0.zsh` builds the Release frozen-panel CI library (CMakeLists.txt:77–88)
and links the unchanged EOS-lane driver. `qnm_surface.f90:39–64` and `model_at.inc:3–9`
set up the background and one seeded root. The driver calls the landed sampler
(src/qnm/qnm_mode_mod.f90:257,318–343) and zero-node check
(src/qnm/quasiradial/displacement_qnm_mod.f90:818–836).

| n_s [P] | Re ω [M] | Im ω [M] | Real error [P] |
|---:|---:|---:|---:|
| 201 | 1.380906437876062 | +7.028900019773e-03 | -1.732215% |
| 401 | 1.399947831145861 | +1.452534528610e-03 | -0.377195% |

[M] `awk -f check-d0.awk logs/D0-201.log logs/D0-401.log` gives the complex replay gaps
stored in `logs/D0-replay.txt`. Both satisfy the [P] 1e-6 gate.

## D1. Trial truncation

[P] `patch -p0 < patches/D1.patch` and `/bin/zsh ./run-step.zsh D1`.
The harness changes only the first order passed at `qnm_surface.f90:53–64`.
The order enters `prepare_survey_trial` and the existing basis at
src/qnm/quasiradial/displacement_qnm_mod.f90:108,140–146,156–160,785–786.

| Orders [P] | cond₂ G [M] | Re ω [M] | Im ω [M] | ΔRe ω from (8,0) [P] |
|---|---:|---:|---:|---:|
| (8,0) | 607.28 | 1.399947831145861 | +1.452534528610e-03 | +0.000000000e+00 |
| (12,0) | 1931.33 | 1.399921440799675 | +1.458605146709e-03 | -2.639034619e-05 |
| (16,0) | 4929.96 | 1.399919049389638 | +1.459194102800e-03 | -2.878175622e-05 |

## D2. Equilibrium transfer

[P] `/bin/zsh ./stage-d2.zsh` (`patches/D2*.patch`) and `/bin/zsh ./run-step.zsh D2`.
Solve at the donor SDIV first (`qnm_surface.f90:39–53` and `model_at.inc:3–9`); call the landed
`prepare_qnm_grid` (src/qnm/qnm_tensor_grid_mod.f90:32–45) and fit donor surfaces on its
eight rays (src/perturbation/perturbation_grid_mod.f90:50–67).
`background_transfer.inc:1–71` recreates receiver nodes and arrays
(tests/CI/para_panel.f90:220–226,265–297; src/core/grid_mod.f90:15,22–25).
Since DS=SMAX/(SDIV−1), restriction takes donor indices 1,3,…,801 directly.
Prolongation uses order 2 of `regrid_fields` (src/core/regrid_mod.f90:168–203).
Transfer all ten restart-layout fields, preserve donor r_e, mass, h_center, r_ratio and Ω,
and pin each donor-fitted s_* in the scratch quadrature (`patches/D2.patch`).
Proceed directly to perturbation setup; the receiver's DS builds its own derivative
matrices and jets (src/perturbation/perturbation_grid_mod.f90:132–150,163–174).
The same pinned s_* is the cut-cell endpoint (src/qnm/quasiradial/displacement_qnm_mod.f90:147–150).

[P] Added scratch harness routine `transfer_background` only. Search
`rg -n 'regrid_(read|fields)|surface_fitted_quadrature|prepare_qnm_grid|allocate_fields' src tests`.
Nearest body `regrid_read` (src/core/regrid_mod.f90:59–80) regrids differing resolutions
and omits fitted ray surfaces, h_center and mass. The new adapter retains these and
reuses its interpolation and field layout (src/core/restart_format_mod.f90:9–13).

| Donor n_s [P] | F on 401 [M] | F on 801 [M] |
|---:|---:|---:|
| 401 | 1.399947831146 +1.452534529e-03i | 1.404726341419 +1.723284100e-04i |
| 801 | 1.399801712413 +1.455115514e-03i | 1.404582782484 +1.746170125e-04i |

[M] `awk -f check-transfer.awk logs/D2-b801-p401.log logs/D2-b401-p801.log` checks
the common nodes, all eight surface coordinates per transfer and the residual of
the recipient first integral at each pinned point. Output in `logs/D2-transfer.txt`:

```text
logs/D2-b801-p401.log radial gap 0.000000000000000E+00 shared field gap 0.000000000000000E+00 donor r_e 1.959987431312753E-01 donor h_center 5.521903078179602E-01
logs/D2-b401-p801.log radial gap 0.000000000000000E+00 shared field gap 0.000000000000000E+00 donor r_e 1.959950635107632E-01 donor h_center 5.521903078179602E-01
matching surfaces 2 rays sets, max first-integral residual 4.90364e-12
```

## D3. Cowling self-convergence

[P] `/bin/zsh ./stage-d3.zsh` and `/bin/zsh ./run-step.zsh D3`.
The scratch callback forwards `cowling=.true.` to the landed `drop_metric` path
(src/qnm/quasiradial/displacement_qnm_mod.f90:327–338,365–410,485–487) and skips
unused coefficient preassembly (ibid. :192–197). The spherical pencil has
μ(ω)+ω² constant on a fixed branch (tests/qnm/test_displacement_qnm.f90:248–261).
One real evaluation provides the Cowling seed; the existing sampler and zero-node test certify it.

[P] `awk -f self-convergence.awk` on the D0/D2 full and D3 Cowling logs.
Signed d₁=Re(ω₄₀₁−ω₂₀₁), d₂=Re(ω₈₀₁−ω₄₀₁), p=log₂(|d₁/d₂|),
Richardson 401 error = −d₂/(1−2⁻ᵖ). Each closure has its own continuum frequency.

| Closure | Re ω₂₀₁ [M] | Re ω₄₀₁ [M] | Re ω₈₀₁ [M] | d₁ [P] | d₂ [P] | p [P] | 401 error [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full | 1.380906437876 | 1.399947831146 | 1.404582782484 | +1.90413933e-02 | +4.63495134e-03 | 2.03851 | -6.12614354e-03 |
| Cowling | 3.503226758624 | 3.502828004833 | 3.502768900832 | -3.98753791e-04 | -5.91040011e-05 | 2.75417 | +6.93889565e-05 |

[M] Cowling imaginary parts at 201, 401 and 801 were -3.525e-31, 0.000e+00 and 0.000e+00.
[M] Donor 801 on Cowling grid 401 produced 3.502764828519 +0.000e+00i; [P] ΔRe ω = -6.31763137e-05.

## D4. Projection quadrature and surface source

[P] `/bin/zsh ./stage-d4.zsh` and `/bin/zsh ./run-step.zsh D4`.
`patches/D4.patch` separates n_q from ns=size(s) in the common routine
(src/perturbation/perturbation_grid_mod.f90:50–85). Allocate and call
`gauss_legendre(n_q)`, use nodes 1:n_q for fluid integration and n_q+1 for
the fitted endpoint. The same `interp(s,potentials,ns,...)` and surface
bracket remain (ibid. :58–64,69–72,95–101; src/tool/toolkit_mod.f90:188–220).
The displacement setup, Gram and weak-form projection use n_q
(src/qnm/quasiradial/displacement_qnm_mod.f90:147–179,394–423),
with the same 401-point metric solve and interpolation of its values (ibid. :365–410).
`diff -u` of the `QUAD` coordinates and `CUT` lines against native D3 at 401 is
empty [M] (`logs/D4-surface-cut.diff`). Gauss nodes per ray [M] were 401 and 802.

[M] Doubled-Gauss F = 1.399947899712627 +1.452530225171e-03i. [P] ΔRe ω = +6.856676582e-08, ΔIm ω = -4.303439395e-09.

[P] Separate weight scan changes `state%surface_source_weight` through
src/qnm/quasiradial/displacement_qnm_mod.f90:59,115–117,149–150,785–786.
The last two node weights are formed at src/qnm/potential/potential_qnm_mod.f90:415–434,438–455;
those weights enter the metric matter block and RHS (displacement_qnm_mod.f90:226–229,253–267,351–356,680).
Shifts use weight 1 minus 0.5 via `weight-scan.awk`.

| n_s [P] | F at 0.5 [M] | F at 1 [M] | ΔRe ω [P] | ΔIm ω [P] |
|---:|---:|---:|---:|---:|
| 201 | 1.380906437876 +7.028900020e-03i | 1.380906437876 +7.028900020e-03i | +1.27009514e-13 | -1.18047933e-15 |
| 401 | 1.399947831146 +1.452534529e-03i | 1.399947831146 +1.452534529e-03i | +8.88178420e-15 | -1.55517960e-15 |
| 801 | 1.404582782484 +1.746170125e-04i | 1.404582782484 +1.746170125e-04i | +1.11022302e-15 | -2.86717265e-16 |

[P] Magnitude orders for ΔRe ω, 201→401 and 401→801: 3.8379 and 3.0000.
[P] Corresponding ΔIm ω magnitude orders: -0.3977 and 2.4394.
[P] All SLy weight shifts are below the sampled root tolerance (1.255e-10 in the logs'
`SEED` rows). These apparent orders cannot resolve an O(h) contribution.

## D5. Denser EOS table

[P] Skipped under the brief's generator-argument condition. The argument parser
(eos/SR_Lindblom/spectral_eos.F90:95–122) exposes no row count. `num_points` is a
parameter (eos/SR_Lindblom/spectral_eos_mod.F90:25) used for crust and core sampling
(ibid. :418,434–438,475–487). The generator's internal step-halving call changes
integration subdivisions, with the same output rows (spectral_eos.F90:42–44,82–90).
D5 therefore gives no change in F or bound on the EOS interpolation contribution.

## D6. N=1 K=100 control

[P] `/bin/zsh ./run-step.zsh D6`; same D2 transfer and D4 weight paths,
at e_c=2.0e15 g/cm³. Reference sqrt(0.52590521661010) = 0.725193227085099
from the independent TOV + shooting column (records/qnm/m0_radial_qnm.md:107–119).
[M] `check-transfer.awk` gives exact shared nodes, fields and fitted surfaces and max first-integral residual 1.51208e-12 (`logs/D6-transfer.txt`).

| Donor n_s [P] | F on 401 [M] | F on 801 [M] |
|---:|---:|---:|
| 401 | 0.725291648076 -1.454561504e-06i | 0.725293997151 -5.841442936e-07i |
| 801 | 0.725210298178 -1.670423471e-06i | 0.725211099281 -7.924211048e-07i |

[P] Native 401 and 801 Re errors versus shooting: +9.842099072e-05 (+0.013572%) and +1.787219636e-05 (+0.002464%).
Finer donor on grid 401 shifts Re ω by -8.134989790e-05. Perturbation refinement at fixed 401 and 801 donors shifts it by +2.349075631e-06 and +8.011035375e-07.

| n_s [P] | F at 0.5 [M] | F at 1 [M] | ΔRe ω [P] | ΔIm ω [P] |
|---:|---:|---:|---:|---:|
| 201 | 0.725601669695 -4.074560622e-06i | 0.728665598304 -5.946324408e-04i | +3.06392861e-03 | -5.90557880e-04 |
| 401 | 0.725291648076 -1.454561504e-06i | 0.726827989839 -2.988583340e-04i | +1.53634176e-03 | -2.97403772e-04 |
| 801 | 0.725211099281 -7.924211048e-07i | 0.725980664165 -1.500720895e-04i | +7.69564883e-04 | -1.49279668e-04 |

[P] Magnitude orders for ΔRe ω, 201→401 and 401→801: 0.9959 and 0.9974.
[P] Corresponding ΔIm ω magnitude orders: 0.9897 and 0.9944.

## D7. Attribution at 401

[P] `/bin/zsh ./record-d7.zsh` compares paired logs. Fraction = ΔRe ω / (−5.30e-3). B uses the fixed-donor full shift minus Cowling's as a proxy.

| Component | ΔRe ω [P] | Fraction [P] | Verdict |
|---|---:|---:|---|
| A · equilibrium 401→801 on perturbation grid 401 | -1.461187328e-04 | +2.7570% | Minor |
| B · metric-dependent 401→801 shift, fixed donor | +4.776997759e-03 | -90.1320% | Dominant proxy |
| C · double Gauss nodes | +6.856676582e-08 | -0.0013% | Minor |
| C · surface-source weight 0.5→1 | +8.881784197e-15 | -0.0000% | Minor |
| C · jet interpolation order | — | — | Not tested |
| D · denser EOS table | — | — | Not tested |
| E · trial order 8→16 | -2.878175622e-05 | +0.5431% | Minor |
| Residual · observed native 801 versus reference | -6.655722627e-04 | +12.5580% | Measured remainder |

[P] 401 deficit -5.300523601e-03. Fixed-donor 801 full and Cowling shifts +4.781070071e-03 and +4.072312592e-06. Fixed-donor 401 full shift +4.778510273e-03.
Formal sensitivity sum leaves -6.983577647e-04 (13.18%), assuming additivity. The observed 801 residual uses joint refinement.

Separate the metric radial grid (src/qnm/qnm_tensor_grid_mod.f90:249–285,315–346) from the projection (src/qnm/quasiradial/displacement_qnm_mod.f90:338–393,399–419).
Confirm with one seeded F using donor 801 and metric grid 801, interpolating the metric onto unchanged 401 projection nodes with their original jets. Recovery of most of +4.781e-3 would support metric-grid refinement, while a small recovery would reopen projection attribution.

[P] `awk -f summarize-cost.awk logs/D[012346]-*.log` totals configure, build, link and solver costs, excluding lock waits. D5 and D7 ran no jobs.

| Step | D0 | D1 | D2 | D3 | D4 | D6 |
|---|---:|---:|---:|---:|---:|---:|
| Total wall s [P] | 46.73 | 28.07 | 78.41 | 4.22 | 73.89 | 132.31 |
| Total CPU s [P] | 61.84 | 27.80 | 79.54 | 4.01 | 75.20 | 132.11 |
| Peak RSS GiB [P] | 2.420 | 2.434 | 4.801 | 0.160 | 4.589 | 4.592 |
