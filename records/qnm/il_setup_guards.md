# IL coefficient setup guard coverage

Coverage references use `5b641b1`. The candidate was transplanted to landing base `c584c10`.
All three coded discrete identities and their wrong variants passed the dispatcher’s second Wolfram run.
`BAD_INPUT` is `NEUTRAL_BAD_INPUT` (1), `DEGENERATE` is `NEUTRAL_DEGENERATE` (6).

| Guard on base | Samples, cost and refusal | Node set and statement | Coverage and production ruling |
|---|---|---|---|
| `qnm_tensor_grid_mod.f90:631–641`, IL packing in `potential_qnm_mod.f90:1435–1470` | Fit at λ = 1, −1, 2 with 6/3/1 jets × 10 metric columns × each node. Full held-out pass at (1+i)/2 with 6 jets × 10 columns × each node. Max-entry relative gap ≤ `1e-12`, else `DEGENERATE`. Callback status propagates. | All `(n_s−2)n_mu` interior radial grid points including vacuum, bulk, tail/join and surface-support/cut-cell grid rows, both spins. 3,192 points at 401×8. Degree bounds by jet are 2/1/1/0/0/0 for the reduced metric block. Also catches a wrong block or nonfinite comparison. | **PROVEN** for all these points by `egal_il_vacuum_degree.wl:4–86`, with finite frozen geometry, nonzero radius scale and a regular helicity frame. Move the comparison to a test. Keep input admission, fit shape and stored-term finiteness. |
| Same shared guard, displacement and sweep | 3 full metric assemblies to fit, 1 full assembly to compare, usually 6 jets × 10 metric columns × every interior node per assembly, plus centre and outer rows. Same gap/status. No isolated displacement timing in the cited records. | Same reduced metric operator with fixed scatter. Displacement adds fixed matter in the value slot and assembles the centre/outer rows. Ordinary sweep has the same degree bound. The sweep deliberately supplies a cubic and nonfinite entries in its failure cases. | **PROVEN** for both normal assemblies, including the boundary rows. The planted cubic is outside the assertion and must still fail the test. Remove the shared production comparison, with no second entry point. Dirac does not reach it. |
| `potential_qnm_mod.f90:1530–1565` and `:1424–1425`, `source_node` on the native grid | Per node, 1 point probe at λ = 1, 1 gradient build and 2 closure passes per pole (Q=P and Q=0), then 3 direct passes at s=(i,−i,2i)c. The last 2 compare against the first after pole subtraction, with separate matter/RHS scales. Each closure pass has 30 computed metric first jets (30 additional stress inputs are zero) and `nt` trial stress evaluations. Relative gap ≤ `1e-12`, else `DEGENERATE`. | Native fluid nodes only, including bulk and any admitted tail/join or surface-support/cut-cell grid points. Both spins. Simple poles with the stored residues and a constant regular term for the unphased matter block and trial RHS. | **PROVEN** for every such node by `egal_il_source_pole_form.wl:2–104`, with finite frozen jets and admitted pole branch. Move the comparisons to a test. Retain each original sample's admission and all stored-coefficient finite checks. |
| Same `source_node` guard on surface product points, `potential_qnm_mod.f90:1401–1412,1517–1565` | Same passes, threshold and status, × six Gauss product points per nonzero support-cell part when the grid pole count is positive. | Table/crust and tail parts of surface support, including cut-cell product points on admitted rays, both spins. Geometry and pressure ratio are interpolated/prepared before λ is applied. Local unphased per-unit-enthalpy stress has the same constant-plus-poles form. | **PROVEN** by the same coded source identity. Move these comparisons to the same test. Retain the product-point input checks. The receiving surface moment row is a different map. |
| `potential_qnm_mod.f90:1604–1635` and `:1424–1425`, `quadrature_node` | Per quadrature node, 1 probe, 1 unit-jet build and 2 map passes per pole, then 3 admitted direct passes at s=(i,−i,2i)c. Each pass has 30 metric first-jet columns, 3 potential-jet columns and 3 outputs per column. Fit at the first 2, compare the third against the line on the direct-map scale. Relative gap ≤ `1e-12`, else `DEGENERATE`. | `quad_fluid` on all surface-fitted rays, including bulk, tail/join, cut-cell and near-surface points with one-sided solution stencils. Both spins. The local weak map has simple poles and an affine regular term. | **PROVEN** by `egal_il_weak_pole_form.wl:2–26` and its shared pole/jet checks. Move the comparison to the same test. Retain sample admission, the needed jet builds and stored-term finite checks. |
| `potential_qnm_mod.f90:1381–1386` and `qnm_tensor_grid_mod.f90:611–626`, `qnm_metric_rows_mod.f90:35–41,143–148` | Fit callback status at every required sample, same block count as at λ=1, finite geometry, frequency and unit jets. Bad count or input gives `BAD_INPUT`. Displacement assembly also checks bounds and finite blocks, `qnm_tensor_grid_mod.f90:404–424,525–537,566–583`. | All callback nodes as above, including displacement boundary stencil rows. Tests the assembly contract and numeric input, not polynomial degree. | **NOT PROVEN**, keep the input and storage checks. Explicitly check every stored coefficient, including real and imaginary parts, at the retained fit. |
| `potential_closure_mod.f90:55–66,101–141,163–202,207–230` | Each fluid point probe and each direct sample checks finite background and frequency, `r>0`, `abs(mu)<1`, `p>=0`, `e+p>0`, `cs2>0`, timelike flow, finite nonnegative `kappa2` and finite inverse. Real s with `s²<=kappa²` is `DEGENERATE`. Invalid/nonfinite input, used jets or used stress is `BAD_INPUT`. The synthetic pole passes check closure data with Q=P or Q=0. | All native, product and quadrature fluid samples, both spins, including corotation-adjacent points. A sampled pole also fails when the inverse is nonfinite. The admissible real interval is distinct from the determinant pole locations. | **NOT PROVEN**, keep point and frequency admission at the old samples, including the direct samples whose map evaluation can be discarded. Keep coefficient finiteness. A NaN or overflow that occurs solely in discarded arithmetic is outside that requirement. |
| `potential_qnm_mod.f90:1473–1481,1517–1527,1598–1601,1422–1425` | Reject zero pole count, disagreement with the common count or final `np<1` as `DEGENERATE`. Probe also constructs the pole hull and clearance. | One probe per native fluid node, product point and active quadrature node. Allowed branches are the exact zero-vector case or positive `rotation_dot`. The entire setup requires a common branch count. | **NOT PROVEN**, keep in full. A local partial-fraction identity cannot ensure a uniform count or admit a background. |
| `potential_qnm_mod.f90:638–640,648–683,690–717,745–807` | Setup wrapper rejects unsupported theory and phase transitions, invalid size/radius, geometry and nonfinite trial/Gram/product data. Trial, density-moment and product setup status propagates. Fluid masks exclude unsupported local states. | Background, trial construction and surface/quad inputs before any λ fit. Includes table-to-tail joins and corotation-adjacent rays whenever selected. | **NOT PROVEN**, keep in full. These are preconditions on background and discretisation. |
| `potential_qnm_mod.f90:1974–2102`, receiving surface moment rows | No setup degree check on these rows. Evaluation has its own nonfinite inverse-factor check at `:2004–2005`. | Moments mix product and nodal poles at different locations, and weight them with χ(y)/χ(node) or 1/χ(node). | Single-node pole form **NOT PROVEN**. Keep the current evaluation and its checks. Add no guard. |

The QNM angular rays are interior Gauss–Legendre nodes, so there is no exact axis or equator row in any
of the local checks. The nearest rays on both sides of the sampled hemisphere are included. The centre
and outer boundary of the scattered displacement and sweep operators are covered separately by the degree
identity. The IL packed node array has zero-filled boundary columns. Spatial support is set before sampling.
See `perturbation_grid_mod.f90:56–106,548–550`, `potential_qnm_mod.f90:650–683,745–790` and `qnm_tensor_grid_mod.f90:447–468`.

## Identities and call sites

The first run passed all five vacuum checks. Source and weak each failed `rotating-inverse`,
`pole-frequency-and-scale` and `residue-subtraction-and-fit`. `Cancel` left sums of fractions
uncombined, so `=== 0` compared their unreduced form to literal zero. The dispatcher replaced each
`Cancel[` with `Together[` in a scratch copy of `egal_il_source_pole_form.wl`. The second run passed
5/5 vacuum, 7/7 source and 7/7 weak, including rejection of the cubic vacuum, quadratic source and
cubic weak variants. The tracked script now has precisely that substitution. Each second-run proof
took 2.03 s on the loaded host. The largest timed maximum RSS was 189,497,344 bytes, with zero swaps.
[Original run](il_setup_guards_evidence/wolfram-run1.log) · [Common-denominator run](il_setup_guards_evidence/wolfram-run2-together.log)

- `egal_il_vacuum_degree.wl:4–53,55–86` uses the coded outgoing transform, scalar-diagonal jet
  product, Fourier completion and Lagrange weights. The frozen Ricci, Lorenz and helicity contractions
  preserve degree by linearity. The coded scatter, fixed value-slot matter, centre slope and outer
  difference preserve it as well. The wrong variant adds `λ³/100` to the value slot and must disagree
  at the old held-out frequency. EOS and spin enter only in fixed data. The separate χ factor is outside.
- `egal_il_source_pole_form.wl:2–20,22–75,77–104` uses the coded inverse numerator, determinant and
  projectors entry by entry. The three-pole branch uses `sigma²=2 rotation_dot>0` without replacing it by
  `kappa²`. The exact zero-vector branch gives `Q=q/s`. The coded force is at most affine in λ. Stress
  is affine in QW with constant coupling, so each numerator has degree at most 1 and subtraction of
  the Q=P minus Q=0 residue at the pole leaves a constant. A quadratic pole numerator must fail
  at both held-out samples. Frozen grid or product data include cold barotropes, including tabulated EOS
  and their polytropic tails, on the same rigid-rotation closure route.
  χ division, the separately assembled density RHS and the later surface moments are outside.
- `egal_il_weak_pole_form.wl:2–26` uses the same coded first jets, force, inverse and residue rule.
  The flux and two source terms give a Q-free polynomial and response coupling each of degree at most 1.
  The `λ F_t` coupling can therefore give a quadratic numerator. Subtracting the pole residue leaves an
  affine term. A cubic numerator must fail at `2ic`. The fixed cut/surface fits and tabulated/tail states
  enter through the nodal data and need no continuum identities. The later χ multiplication, solution
  interpolation (including one-sided stencils) and weak sum are outside (`potential_qnm_mod.f90:1883–1923`).
- `egal_il_rational_structure.wl:6–30` assumes the continuum rest-space relation `rotation_vector=vorticity/2`.
  Its `:32–36` gives the generic division but has no reusable coded construction or fit. Its solved-metric
  pole result `:38–44` is outside these maps. The chart-specific check in `egal_il_mixed_coefficient.wl:128–149,191–205`
  does not establish the general coded jet degree. The source and weak scripts reuse the coded transform and
  their shared force, inverse and sample rule. The proofs do not certify interpolation accuracy or rounding.
- Call search `rg -n '\bquadratic_block_terms\b|assemble_qnm_field_band|assemble_qnm_metric_band' src tests/qnm/test_qnm_block_sweep.f90`.
  IL takes the reduced block in `potential_qnm_mod.f90:1385,1435–1470`. Displacement computes its extra
  matter once at λ=0 and zero displacement, and then uses fixed coefficients and a fixed mixed-node mask
  (`displacement_qnm_mod.f90:295–332,351–385`). The shared scatter uses λ-independent weights and returns
  row scales separately (`qnm_tensor_grid_mod.f90:447–505,525–537`). Dirac calls the displacement setup
  without `coefficient_form` (`dirac_qnm_mod.f90:115`, `displacement_qnm_mod.f90:291–292`), then assembles
  its own projected or radial rows at λ=0 (`dirac_qnm_mod.f90:379–384`). Sweep uses the ordinary operator
  and test-only cubic/NaN/Inf inputs (`test_qnm_block_sweep.f90:101–126,133–157`).

## Candidate implementation

No new Fortran procedures. Reuse search `rg -n 'structure_check|check_projectors|jet_matmul|trace_reversed_stress' src tests wolfram records/qnm`.
`il_algorithm_evidence/il_bench_mod.f90:426–553` (`structure_check`) is the nearest all-node benchmark.
The existing sweep reconstruction (`test_qnm_block_sweep.f90:102–114` on base) supplies the gap calculation.
The pointwise projector check (`test_qnm_pointwise.f90:309–366`) covers projector refusal.

Wolfram definitions added are `ilOutgoingTransform`, `ilJetProduct`, `ilFourierJets`, `ilMetricUnitJets`,
`ilDegreeAtMost`, `ilFluidJetDegrees`, `ilVacuumFit` and `ilVacuumDegree` for the discrete metric map,
`ilCodedInverse`, `ilFluidForce`, `ilResponseDegrees`, `ilSamplePoleForm` and `ilSourcePoleForm` for the
discrete source map, and `ilWeakPoleForm` for the weak map. The nearest symbolic bodies are the chart
check and the continuum inverse and division cited above. The new definitions use the coded phase, residue
subtraction and sample fit, with the Fortran bodies cited at each expression.

Lane-only `8a3e1e5` removes the held-out pass at base `qnm_tensor_grid_mod.f90:631–641`, the source
comparisons at `potential_qnm_mod.f90:1545–1564`, and the weak comparison at `:1617–1635` (all `5b641b1`).
It retains residues, probes, hull, clearance and all original sample admissions and pole-count refusals.
It checks both stored complex components for finiteness. `gap` is zero on accepted fits. Surface moments stay unchanged.
`test_potential_qnm.f90:205–392` checks all active CI points and corrupts a vacuum term. The sweep checks held-out
blocks, cubic and nonfinite inputs. Geometry and frame still rebuild at each of the three retained vacuum samples
(`potential_qnm_mod.f90:1461`, `qnm_tensor_grid_mod.f90:207`).

Historical gross estimates for N1/MPA1 were 0.89/0.90 s vacuum, 0.285/0.30 s native source, 0.085/0.113 s
product and 0.19/0.20 s weak quadrature, totalling 1.45/1.52 s out of 4.2/5.0 s. Historical combined
gaps were 1.0e−15 on the sphere and 1.6–1.7e−15 rotating. [Stage walls](il_math_study.md#L59)
· [Pass counts](il_math_study_2.md#26-proposal-6--degree-guards-on-a-subsample-of-nodes) · [Prior gaps](il_phase1.md#L159)

## First setup byte gate on `5b641b1` before Taylor-2

Loaded wall (CPU) seconds were N1 4.210137 (4.207160) → 2.802597 (2.790806), MPA1 4.931213 (4.927548)
→ 3.519970 (3.515014), and SLy_SRq base only 4.195019 (4.193352). N1 bytes and refusal statuses matched.
MPA1 first differed at byte 92,411,303, `Re(matter_terms(4,1,1,1,2,1))`, zero → −1.7763568394002505e−15.
Changed real64 components were 25,206 grid matter constants, 6,663 product matter constants, and 4,663/916
weak constants/slopes. [Capture](il_setup_guards_evidence/setup-capture.log) · [Output](il_setup_guards_evidence/setup-gate.log)

## MPA1 byte mismatch on `c584c10`

GCC vectorised a branch of the matter and weak residue subtractions in the first candidate. Restoring scalar
component loops at `potential_qnm_mod.f90:1563–1576,1646–1656` made grid and product matter and weak slopes
byte-identical. Byte 190,942,282 first differs in `aimag(weak_terms(3,10,1,1,1))`, 4.850077034833628e−19
→ 4.850077034825740e−19.

For the imaginary part of the intercept product, the base at `potential_qnm_mod.f90:1642` rounds
`Re(slope)*Im(lambda1)` first and fuses `Im(slope)*Re(lambda1)` into it. The candidate at `:1660`
rounds `Im(slope)*Re(lambda1)` first and fuses `Re(slope)*Im(lambda1)` into it. Both then subtract
the product from the first residue-subtracted sample. The MPA1 sample pole returned 6 with zero LU in both.
[Byte output, compiler operations and resources](il_setup_guards_evidence/taylor-base-stop.log)

## Validation of `8a3e1e5` against archived `c584c10`

401×8, MDIV 41, one runtime thread. Loaded setup wall (CPU) in seconds.

| Background | Base | Candidate | Coefficient bytes |
|---|---:|---:|---|
| N1 sphere | 4.311111 (4.257130) | 2.803148 (2.788779) | Identical, 231,665,776 bytes |
| MPA1 axis 0.88 | 4.968847 (4.967346) | 3.500737 (3.499529) | 3,391 of 1,587,960 `weak_terms` entries differ, all constants |
| SLy_SRq sphere | 4.123698 (4.123492) | 2.725958 (2.725856) | Identical, 233,142,256 bytes |

MPA1 maximum weak coefficient gap was 1.1102e−16 and maximum array magnitude was 4.3022961e13.
The survey warm start gives 3,373 changed constants, the same max gap and magnitude 4.3022941e13.
Every other captured array matches on both warm starts. N1 refusal statuses 6/1/1/6/1/1 and MPA1 pole
status 6 with zero LU match. [Coefficient arrays and pencils](il_setup_guards_evidence/landing-setup.log)

MPA1 relative max-entry pencil gaps at ω = 0.3, 5.9, 11.5 were 6.0258e−22, 1.0540e−18, 1.3775e−18.
For m=+2, 10 roots, relative Re/absolute Im/relative complex gaps 1.3900e−14/6.2355e−14/1.4126e−14,
27+0 survey/floor LU. For m=−2, 8 roots, 1.6637e−14/3.4343e−13/4.6541e−14, 18+0 LU.
Node counts and signs of Im match for every root. N1 has 11 byte-identical root rows and 20+0 LU in both.
[Survey comparisons and classes](il_setup_guards_evidence/landing-surveys.log)
All 23 [G5 CTest entries](il_block_lu_impl.md#L93) passed in 354.26 s. The two CI all-node comparisons had
maxima of 9.49e−16 and 2.46e−15 and both detected a 1.00e−2 corruption. GR properties (1,400 B) and rotating
neutral rows (7,767 B) matched byte for byte. [CTest and sentinel evidence](il_setup_guards_evidence/landing-ctest.log)

The candidate is lane-only pending the owner's coefficient-byte ruling. No further operation-order repair.

## Resources

All jobs took `/tmp/GRASS-suite.lock.d` and ran under a watchdog with `/usr/bin/time -l`. The Wolfram
runner requires exact PASS and a successful import preflight, with 120 s and 2 GiB per proof and history
disabled. Shell stubs tested incorrect markers, failed runs, licence and import failure. No Wolfram rerun.
Release CI-panel builds used `-j 2`. Peak sampled RSS in KiB was 660,704 build, 267,888 setup, 754,784 survey
and 1,370,064 CTest. Zero swaps. Cap 10 GiB, budget 4 h. [Resource evidence](il_setup_guards_evidence/landing-resources.log)

## Landing (2026-11-23)
Landed on dev on the owner's ruling "land with measured bound on MPA1": the MPA1 axis 0.88 coefficient byte bar
is replaced by the measured bound above (`weak_terms` gap ≤ 1.11e-16 absolute on magnitude 4.30e13, pencil
≤ 1.38e-18 relative, roots ≤ 4.65e-14 relative, counts, classes and factorizations equal). At landing the three
scripts were collapsed into `wolfram/egal_il_setup_guards.wl` (sections 1–3 = the former vacuum, source and weak
files, in that order; line numbers cited above refer to the former files). The runner reads the one file; rerun
under the watchdog passed every row (`il_setup_guards_evidence/wolfram-collapsed.log`).
