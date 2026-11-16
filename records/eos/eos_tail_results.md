# EOS tail results — 2026-11-15

Current tail-only result: all ruling-independent work complete; 43/43 tests
pass, but dispatcher landing STOPPED on the unattributed Newtonian
projected-null deterioration (step 2.5 and the final ruling below).

Historical step-1 STOP, superseded by the owner's Continuation 2 rulings:
the accepted MPA1 energy inconsistency creates a non-injective join, and
stationary physical modes need a surface kinematic limit or explicit refusal.
No table was edited/reconciled and no numerical bar was weakened.

Start HEAD/dev: c30430899052dfba235c159feb55dbab15096ad9.
Implementation commits: 776cdd6 (exact identities/inventory), 197b440
(shared continuation/consumers/tests), af4e248 (inverse domain/refusal harness).
The following evidence commit contains no further production changes.

## Step-1 measured gates (historical)

| Gate | Measure | Result |
|---|---|---|
| G1, once | Nine exact Wolfram residuals | {0,0,0,0,0,0,0,0,0}; pass |
| G2 join | max relative p,n,H,e_identity,Gamma jump; bar 1e-12 | MPA1 2.877261e-15; N1 9.924768e-16; pass |
| G2 first law | max relative AD de,dp,nh residual; bar 1e-10 | 2.220446e-16; pass |
| G2 exponents | MPA1 fitted p,e vs N+1,N | 2.711596143148463,1.711596143177902; N=1.711596142844278; max error 3.33624e-10 <1e-6 |
| G2 inverses | MPA1 p-e-p,p-H-p,H-n-H; bar 1e-12 | 1.056044141e-11,1.554312e-15,1.607142e-15; FAIL p-e-p |
| G2 inverses | N1 p-e-p,p-H-p,H-n-H; bar 1e-12 | 8.215650e-15,3.330669e-16,2.023924e-15; pass |
| G2 derivatives | max relative dual/operator finite-difference error; bar 1e-8 | 1.325140e-10; pass; one-sided at discontinuous energy join |
| G2 edges | at/below surface, join, negative p/e/H, NaN, Inf, bad derivative order | all assertions pass; surface p=e=n=cs2=0; nonfinite state returns NaNs |
| G3 strict | exact Gamma=2,K=100,a=1 in same body; bar 1e-12 | max 2.220446e-16; pass |
| G3 printed fixture | Gamma-2,a-1 | both 0 in real64; input-precision report only |
| G4 | 11 explicit refusal invocations; nonzero+message | all pass; locations below |
| G5 | wrong-Gamma continuity error; bar 1e-12 | MPA1 3.848962384e-7; rejected. Consistently wrong tail still obeys first law |
| G6 bitwise | three cmp base/new floor outputs | 3/3 identical |
| G6 regression preservation | entire ctest once, unchanged references | 42/43 pass; sole failure new G2 inverse assertion; gate NOT passed |
| G7 | two paired equilibria and TOV/Love | globals below; N1 physical-mode continuation fails after converged equilibrium |
| Shared route | complete final API/row-one/surface-constant search | one EOS body; consumer eligibility blocked at stationary surface kinematics |

Printed-energy mismatches (tail n1*h1-p1 minus table e1, relative to e1):
MPA1 +6.663484744102958e-12; N1 +3.433122659521292e-15. Not barred.
MPA1 recovered Gamma=1.58424997285763380, a=1.00000000000189737,
K=3.94756013671502481. Its stored log-enthalpy surface is 1.8973184960340835e-12.
N1 printed fixture surface H=1.0238518539282724e-16 despite rounded a=1;
half-join H=1.620327318854808e-13. Relative analytic p,e offsets at this H:
-1.263358172094220e-3,-6.318777960188093e-4; generator unit factor
0.9999999981480558. This is the printed h-1 precision limitation, not a G3 bar.

## Commands and decisive output

G1 command and peak: eos_tail.md:71. Current diagnostic command:
`/usr/bin/time -l build-eos-tail/tests/test_eos` -> `eos_mod: 69 passed, 1 failed`.
No tail-join assertion was disabled to obtain a green test.

Serialized landing commands, after af4e248:
`bash build-eos-tail/resume-checks.sh` (remaining radial/constructor rows and
the three floor captures; first nine refusal rows already completed).
`bash records/eos/run_eos_tail.sh suite` -> exit 8;
`98% tests passed, 1 tests failed out of 43`;
`Total Test time (real) = 136.44 sec`; failed test 8, test_eos.
`bash records/eos/run_eos_tail.sh measure` -> N1 converged equilibrium,
then `PHYSICAL_STATUS 1 Physical-field continuation failed` and nonzero.
Its Cont/properties.dat was copied without rerunning the equilibrium;
`/usr/bin/time -l build-eos-tail/tests/test_tov_love build-eos-tail/landing/tov.nml`
completed the remaining independent measurement (4 passed, 0 failed).
Every run acquired the PID-owned /tmp/GRASS-suite.lock.d and released it.

Bitwise artifacts and SHA256 (base/new byte equality checked with cmp):
gr_uniform.properties c6668ee5677d6b4c6682f561e1128b28db30fd85c566f512d02e10163d47e7bb
neutral_physical.dat 05910cbc6079107e088eb65c567fdaa1b885c3fc820895d612e8ac1a767b4b0b
tov_love.full_precision 16ea987c0dabb3e6950efe4b7d8814c39b915ce474065e01ac8ff6620ff43106

## Step-1 explicit tail refusals (historical)

| Condition | Current file:line | Observed message prefix/detail |
|---|---|---|
| Gamma <=1 | src/core/eos_mod.f90:134 | loadEos: tail Gamma must be > 1 |
| a <=0 | src/core/eos_mod.f90:139 | loadEos: tail a must be > 0 |
| first three rows in detected PT | src/core/eos_mod.f90:129 | loadEos: tail first rows lie in a detected phase transition |
| bh_toroid family via loader | src/core/eos_mod.f90:64 | loadEos: tail unavailable for bh_toroid EOS |
| bh_toroid direct constructor | src/bh_toroid/solver_mod.f90:111 | bh_toroid: tail selector unavailable for this EOS family |
| disk via loader | src/core/eos_mod.f90:66 | loadEos: tail unavailable for set_disk |
| disk direct route | src/core/set_disk.f90:18 | set_disk: tail unavailable with the hardcoded zero-enthalpy disk test |
| regrid mode via loader | src/core/eos_mod.f90:65 | loadEos: tail restart/regrid lacks EOS mode provenance |
| regrid read direct route | src/core/regrid_mod.f90:35 | regrid_read: tail restart/regrid lacks EOS mode provenance |
| restart write direct route | src/theory/spin_integration_mod.f90:715 | write_restart_file: tail restart lacks EOS mode provenance |
| radial compatibility | src/neutral/axisymmetric/radial_neutral_mod.f90:221 | radial_neutral: tail compatibility requires the n/c_s^2 surface limit |

Normal tail equilibrium output skips restart and prints the reason at
spin_integration_mod:695-699. Invalid selector and fewer-than-three-row tables
also refuse (eos_mod:59,80); those extra validation branches were not invoked.
Direct-body guards also refuse: unloaded tail state (eos_mod:440), explicit
Gamma<=1 (:452), explicit a<=0 or K<=0 (:453), unknown state variable (:482).
These body-argument guards were not separately invoked; G4 exercised loader
parameter refusals and the consumer refusals listed above.
Later PTs retain existing detection and neutral interface refusals.

## Newly diagnosed stationary endpoint stop

Candidates: vacuum endpoint kinematics; nonfinite interior projected matrix.
Discriminator: conditional LLDB breakpoint at prepare_stationary_point inside
project_stationary_trials, then find_projected_mode. Command:
`/usr/bin/time -l lldb --batch -s build-eos-tail/diagnostics/neutral-surface.lldb build-eos-tail/tests/physical_f_mode_driver`.
Key output: e=0,p=0,cs2=0 at the first breakpoint; constraints' first eight
values NaN at the second; sampled A and gram entries finite.
Source cause: stationary_metric_mod:51 zeroes vacuum velocity/gradient/sigma_ut;
stationary_f_mode_mod:353-355 divides 0/0 at the displacement surface row;
f_mode_continuation_mod:34 rejects nonfinite constraints. The shared EOS is
already returning the specified surface state. A kinematic surface limit is
separate from that EOS body. No fix attempted: design-change stop.
Proposed ruling: explicit tail physical-mode refusal and defer the kinematic
limit, or separately authorise it. Current generic status failure is NOT
claimed as an EOS-specific refusal. Reopen only on that ruling; another
resolution sweep cannot replace the missing endpoint definition.

## G7 paired measured globals [M]

Only existing printed globals; relative changes use the printed values.
Zeros mean unresolved at that output precision, not proven exact invariance.
Units: Omega Hz, masses solar masses, radii km, central densities g/cm^3;
remaining outputs retain the program's native units. Fixed central input and
axial ratio; no optimisation. Full global lists include all printed GH moments
and their spread diagnostics, because one improved channel cannot hide another.

MPA1 surface coordinate shift +6.6656e-5 km; areal shift +5.7077e-5 km.
N1 surface coordinate shift -1e-9 km (printed resolution); areal shift unresolved.
MPA1 binding: -0.2256465963 -> -0.2256460947; chi 0.6025 in both printed outputs.
N1 binding -0.1715678053 and chi 0.4140 unchanged at printed precision.
The N1 physical-mode failure occurs after these equilibrium globals are written.

### MPA1, CI GR uniform

| Printed global | floor | tail | (tail-floor)/floor |
|---|---:|---:|---:|
| [M] Central rho | 7.325401985000e+14 | 7.325401986000e+14 | 1.365112797970e-10 |
| [M] Central energy | 7.999999998000e+14 | 8.000000000000e+14 | 2.500000000625e-10 |
| [M] Axial ratio | 7.000000000000e-01 | 7.000000000000e-01 | 0.000000000000e+00 |
| [M] Central Omega | 1.020875850039e+03 | 1.020872226104e+03 | -3.549829296017e-06 |
| [M] Equator Omega | 1.020875850039e+03 | 1.020872226104e+03 | -3.549829296017e-06 |
| [M] Kepler Omega | 1.403108804032e+03 | 1.403098621402e+03 | -7.257192008833e-06 |
| [M] ADM Mass | 1.886118323000e+00 | 1.886114939000e+00 | -1.794161033658e-06 |
| [M] Baryonic Mass | 2.111764919000e+00 | 2.111761034000e+00 | -1.839693407619e-06 |
| [M] Ang. Momentum | 2.143316422000e+00 | 2.143299023000e+00 | -8.117793444435e-06 |
| [M] Slow rot. I | 1.221086436700e+01 | 1.221086119400e+01 | -2.598505645685e-07 |
| [M] T/W | 9.315828500000e-02 | 9.315747000000e-02 | -8.748550920483e-06 |
| [M] Coord R | 1.174789776400e+01 | 1.174796442000e+01 | 5.673866196350e-06 |
| [M] Areal R | 1.482696935600e+01 | 1.482702643300e+01 | 3.849539216719e-06 |
| [M] GH M2/M^3 | -1.177444095000e+00 | -1.177436984000e+00 | -6.039352551977e-06 |
| [M] GH S3/M^4 | -1.324245073000e+00 | -1.324231770000e+00 | -1.004572361359e-05 |
| [M] GH M4/M^5 | 3.075659475000e+00 | 3.075626184000e+00 | -1.082402010719e-05 |
| [M] GH M2 spread | 2.976550332000e-05 | 2.976505494000e-05 | -1.506374661909e-05 |
| [M] GH S3 spread | 6.946821696000e-05 | 6.946702072000e-05 | -1.721996118997e-05 |
| [M] GH M4 spread | 1.368915197000e-04 | 1.376204473000e-04 | 5.324855780675e-03 |
| [M] GH asym M/M | 1.000008946000e+00 | 1.000008948000e+00 | 1.999982273639e-09 |
| [M] GH asym J/M^2 | 6.025481378000e-01 | 6.025454104000e-01 | -4.526443331195e-06 |
| [M] GH B0/M^2 | -2.061599159000e-01 | -2.061603790000e-01 | 2.246314459301e-06 |
| [M] GH B2/M^4 | 1.131337548000e-01 | 1.131334781000e-01 | -2.445777570850e-06 |
| [M] GH nu20/M^3 | 1.118984162000e+00 | 1.118977667000e+00 | -5.804371697667e-06 |
| [M] GH nu40/M^5 | -2.854037813000e+00 | -2.854008152000e+00 | -1.039264436688e-05 |
| [M] GH omega30/M^4 | -8.405605183000e-01 | -8.405522869000e-01 | -9.792751171214e-06 |

### N1 neutral equilibrium fixture

| Printed global | floor | tail | (tail-floor)/floor |
|---|---:|---:|---:|
| [M] Central rho | 1.655740136000e+15 | 1.655740136000e+15 | 0.000000000000e+00 |
| [M] Central energy | 2.099668199000e+15 | 2.099668199000e+15 | 0.000000000000e+00 |
| [M] Axial ratio | 8.113479243000e-01 | 8.113479243000e-01 | 0.000000000000e+00 |
| [M] Central Omega | 9.543836248140e+02 | 9.543836248240e+02 | 1.047797517982e-11 |
| [M] Equator Omega | 9.543836248140e+02 | 9.543836248240e+02 | 1.047797517982e-11 |
| [M] Kepler Omega | 1.607884066969e+03 | 1.607884066983e+03 | 8.707003341840e-12 |
| [M] ADM Mass | 1.752921705000e+00 | 1.752921705000e+00 | 0.000000000000e+00 |
| [M] Baryonic Mass | 1.924489510000e+00 | 1.924489510000e+00 | 0.000000000000e+00 |
| [M] Ang. Momentum | 1.272103055000e+00 | 1.272103055000e+00 | 0.000000000000e+00 |
| [M] Slow rot. I | 8.360717452000e+00 | 8.360718308000e+00 | 1.023835579525e-07 |
| [M] T/W | 4.542949200000e-02 | 4.542949200000e-02 | 0.000000000000e+00 |
| [M] Coord R | 1.025461406900e+01 | 1.025461406800e+01 | -9.751708606601e-11 |
| [M] Areal R | 1.306300192900e+01 | 1.306300192900e+01 | 0.000000000000e+00 |
| [M] GH M2/M^3 | -4.910902899000e-01 | -4.910902899000e-01 | 0.000000000000e+00 |
| [M] GH S3/M^4 | -4.091878924000e-01 | -4.091878924000e-01 | 0.000000000000e+00 |
| [M] GH M4/M^5 | 7.020518198000e-01 | 7.020517910000e-01 | -4.102261275904e-08 |
| [M] GH M2 spread | 1.523961276000e-05 | 1.523961240000e-05 | -2.362264751266e-08 |
| [M] GH S3 spread | 2.206634497000e-05 | 2.206633862000e-05 | -2.877685456749e-07 |
| [M] GH M4 spread | 3.329269104000e-05 | 3.328079728000e-05 | -3.572483818058e-04 |
| [M] GH asym M/M | 1.000005666000e+00 | 1.000005666000e+00 | 0.000000000000e+00 |
| [M] GH asym J/M^2 | 4.140449870000e-01 | 4.140449870000e-01 | 0.000000000000e+00 |
| [M] GH B0/M^2 | -2.252323583000e-01 | -2.252323583000e-01 | 0.000000000000e+00 |
| [M] GH B2/M^4 | 4.783642853000e-02 | 4.783642853000e-02 | 0.000000000000e+00 |
| [M] GH nu20/M^3 | 4.580628031000e-01 | 4.580628031000e-01 | 0.000000000000e+00 |
| [M] GH nu40/M^5 | -6.490585904000e-01 | -6.490585616000e-01 | -4.437195728926e-08 |
| [M] GH omega30/M^4 | -2.563821828000e-01 | -2.563821828000e-01 | 0.000000000000e+00 |

### TOV/Love [M]

| N1 model | compactness floor -> tail | k2 floor -> tail | relative k2 change | junction floor -> tail |
|---|---|---|---:|---|
| epsilon_bar=0.144384 | 0.146070064513716152 -> 0.146070064513974918 | 0.0738861155288207255 -> 0.0738820074942182492 | -5.559954766974e-5 | 6.38526041791271227e-5 -> 0 |
| epsilon_bar=0.0101 | 0.0189332962367035097 -> 0.0189332962367034612 | 0.226995900968909398 -> 0.226901629293519702 | -4.153012234464e-4 | 4.70540589656783719e-4 -> 0 |

The same junction formula remains; zero common surface energy makes its tail
value zero. No branch waives the junction formula. Static tide half-weight
handling remains unchanged; its numerical tail result is unverified.

## Resources, functions, parameter placement, limits

| Timed class | wall s | user+sys s | peak RSS bytes |
|---|---:|---:|---:|
| Base build, -j 2 | 23.96 | 42.41+5.47 | 295010304 |
| First completed new build, -j 2 | 15.37 | 26.57+4.26 | 297172992 |
| Full ctest, -j 1 | 136.46 | 132.24+2.04 | 852918272 |
| Wolfram identities | 2.02 | 0.80+0.09 | 188923904 |
| N1 tail equilibrium + failed physical mode | 5.24 | 5.17+0.06 | 799932416 |
| Largest LLDB diagnostic | 7.78 | 7.26+1.31 | 1055391744 |

All timed jobs recorded zero swaps. System swap stayed 2538.25 MiB during
landing/diagnostics; no new Jetsam event was observed. No performance tuning.
No Wolfram kernels or lane solver/debugger processes remain; suite lock released.
Build flags matched: Release -O3, project -march=native/-ffree-line-length-none;
both builds use tracked CI panels. Build/source archives and raw outputs ignored.

Functions added: eos_tail_state (src/core/eos_mod:430); internal callbacks
interpolation_residual (:381), energy_residual (:492); unit helpers tail_checks
(test_eos:133), analytic_checks (:248), refusal_case (:268). Reuse search and
all callers are in eos_tail.md:44 and eos_tail_inventory.md. Nearest bodies:
endpoint_slope (:222) and pchip_slopes (:183) already reused, not duplicated;
interp_eos_pair (:393) cannot evaluate log(0) or analytic inverses at vacuum;
make_gamma_tab (eos/Polytrope:81-83) is an offline generator with printed-unit
conversion, not a runtime state route. Residual callbacks call existing
Hermite/same-tail bodies and existing brent_core; no second solver/interpolant.

Tracked tests/CI/para_panel.f90:5 adds the exact required owner-panel line:
`character(len=5) :: eos_low_density_mode = 'floor'` beside eos_file.
Owner's untracked production panel untouched. No environment selector.

UNFINISHED: G2 inverse ruling, whole-suite pass, EOS-specific stationary
physical-mode refusal or its kinematic surface limit, dispatcher landing.
UNVERIFIED: scalar-tensor tail, static-tide tail, axisymmetric tail,
high-order tail derivative accuracy, full-GR QNM admission. Reopen only for
an authorised decision/test that changes eligibility; no extra sweep proposed.

## Continuation 2 — 2026-11-15 — implementation plan

The owner's new rulings supersede the STOP above: tail only; join-cell
inverse bar twice each table's measured printed-energy mismatch; common
surface density responses; no selector-dependent consumer refusals.
Start HEAD 3071fd86c2419ec0d78e1060f85706d23aea71d5; owner-tree dev read once:
5c5f6ec3d6749fd24add28ea53fc9146625271ff. Detached, no branch/agents/push.
Owner tree remains read-only; no HANDOFF edit.

Ordered changes and serial rows (one commit per completed numbered step):
0. Merge dev, retain its production matter quadrature and remove the obsolete
   test-local baryon integral; build and whole ctest in floor mode. Apply the
   accepted join-cell assertion ruling to the inherited new tail unit test.
1. Remove selector/floor scaffolding; extend the existing shared body with
   only needed density responses; exact surface-limit Wolfram section; update
   consumers without local EOS formulas. Runtime loader refuses Gamma > 2.
2. Before step 1, build comparison tree once in build-eos-pre; capture tail
   GR uniform properties, TOV full-precision compactness/k2, N1 equilibrium
   properties. Compare bytes with tail-only outputs once.
3. Capture TOV output with correction, remove identically zero junction
   correction, compare bytes once.
4. Commit, whole tail-only ctest once; attribute moved bars/references and
   re-pin in one commit. STOP at unattributed or >1e-4 relative shift.
5. Reuse suite outputs for physical f modes, static tide, m=0, ST rows;
   report previous/new values, no redundant runs.
6. Final complete API/surface inventory; no consumer-local continuation.

Resource estimates: builds <1 GiB (prior peak 297 MB); suite <2 GiB
(prior peak 853 MB). First new build/full suite timed with /usr/bin/time -l.
Builds wait for other builders; runs take PID-owned /tmp/GRASS-suite.lock.d.
Wolfram through Formosa watchdog -m 4, estimated <0.5 GiB; own PID only.
Final full inventory: eos_tail_inventory_final_{1,2}.md; classification and
remaining own-surface logic: eos_tail_inventory.md. No consumer-local tail.

### Step 2.0 — merged floor-mode regression preservation

Merge 32fe5f131492ce57454750f86ae4c3d077d9f12b, parents 3071fd8 and
5c5f6ec. Conflict only in tests/neutral/test_m0_radial.f90: dev's removal
of its duplicate integral retained; no remaining tail-specific test call
was lost. Production surface_truncated_integrals already roots H-Hsurface
(analysis_mod:258-260), with Hsurface set by loadEos; no extra surface formula.
`bash build-eos-tail/step2/merge-check.sh`:
`100% tests passed, 0 tests failed out of 43` (135.80 s).
Build 7.95 s wall, 14.04+2.62 s CPU, RSS 295682048 bytes; suite
135.81 s wall, 131.41+2.02 s CPU, RSS 850755584 bytes; 0 swaps each.
MPA1 join-cell inverse 1.056044141023449e-11 <= 1.332696948820592e-11;
outside-cell inverse maximum 2.664535259100376e-15 <= 1e-12.
N1 join-cell inverse 8.215650382226158e-15 <= 1e-12. EOS 72 passed.
Logs in ignored build-eos-tail/step2/; suite stdout retained as merge-LastTest.log
for the previous/new metrics. Falsifier checked: merged floor suite failure.

### Step 2.1 — tail-only source and exact surface responses

Final merge hash after recording its evidence: 2bcbd43e91fc2087ccef65be40d9b8056e481cc5
(the earlier 32fe5f1 identifier above predates that documentation amend).
Comparison binary built from this merge once, original source path, same Release
flags, three targets; 12.71 s wall, 19.37+1.94 s CPU, RSS 285835264 bytes, 0 swaps.
Pre-removal tail capture command: `bash build-eos-tail/step2/pre-capture.sh`.
SHA256: GR properties 4eb0eac4fcd263cd53dbcfc9ba294e7a5bb2c5549025823e1991c5ad9c821836;
TOV 2749a9307df1110125b172b9eeb079bb8176d07b9815d0791f6edb77385e6b7c;
N1 properties 5f33bb95b09c473c5961fc2e7f5129b23351a536e3f7e7bafc6c292cd0e36148.
N1 completed equilibrium, then reproduced the known physical-mode failure.

Reuse search before extending shared bodies:
`rg -n 'de/dp|n0/cs2|density_response|cs2.*surface|surface.*cs2' src -g '*.f90'`.
Nearest operations: eos_tail_state (same analytic EOS, extended in place),
radial_neutral_mod:191 (n/cs2 division without the limit), stationary_metric_mod:433
(dp/cs2 without the limit). No new Fortran function/body added. Existing
pe_at_h and e_at_p forward optional responses; common analytic formulas live
only in eos_tail_state. Number response uses the existing n0 number-density units.
All prior API callers are listed in eos_tail_inventory.md; new shared-point
callers certified by `rg -n 'prepare_stationary_point|stationary_response|surface_fitted_quadrature' src tests -g '*.f90'`:
stationary_f_mode_mod (grid, quadrature, static tide); test_stationary_metric
(all mock/point tests). Generic mock states retain the ordinary fluid division;
production callers supply the common EOS response. Vacuum surface kinematics
reuse circular_velocity and the existing Euler matrix, with an explicit surface
flag; exterior vacuum keeps no fluid response. No second surface EOS formula.

`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_eos_tail.wl`:
EOS_TAIL_EXACT {0,0,0,0,0,0,0,0,0};
EOS_SURFACE_RESPONSE_EXACT {0,0,0,0,0,0};
EOS_SURFACE_RESPONSE_GAMMA_GT_TWO {Infinity,Infinity}; exit 0.
2.02 s wall, 0.87+0.11 s CPU, RSS 208666624 bytes, 0 swaps;
no remaining WolframKernel. Loader refuses Gamma >2; Gamma=2 is admitted.

Selector and its test namelists/refusals removed. CI panel restored to dev schema;
owner production panel needs no new line. Legacy P_SURFACE/E_SURFACE declarations
remain in that unchanged panel but have no executable consumers. TOV stops when
p reaches the common zero surface; this is integration termination, not a cutoff.
Seed exterior e comes from the common vacuum. Disk first integral is anchored
at Hsurface instead of hardcoded H=0; its EOS calls remain common. Restart
provenance refusal removed per ruling; binary format unchanged. bh_toroid's
independent analytic EOS is untouched; no table-EOS imports in that subtree.
Printed-energy gap/overlap maps to join p,n; dual returns its fluid tangent
there (one-sided, rather than the derivative of the collapsed input interval).
No table reconciliation. Pending: build, byte comparisons, full tail-only suite.

### Step 2.2 — scaffolding-removal proof

`bash records/eos/run_eos_tail.sh compare` at 652362c, serialized:
`BITWISE scaffolding removal: 3/3 named outputs identical`.
All three SHA256 values exactly match the pre-removal values above (cmp exit 0).
TOV output remains C=0.146070064513974918, k2=0.0738820074942182492;
C=0.0189332962367034612, k2=0.226901629293519702. Both junction corrections 0.
N1 physical mode now completes: PHYSICAL_STATUS 0 (previous tail: status 1);
T/W 0.04543006694110049, Omega_bar 0.2953733215205608, surface residual
0.001217281321224632. This comparison's endpoint fix changes no equilibrium
properties. Complete previous/new physical fixtures reported from the suite.
Build 21.26 s wall, 38.42+4.41 s CPU, RSS 295796736 bytes, 0 swaps.
Falsifiers checked: any cmp difference; reproduction of the stationary 0/0.

### Step 2.3 — remove the zero junction term

Refusal rows at 5f23cea, `bash records/eos/run_eos_tail.sh checks`: all four
exited nonzero with the exact intended loadEos message (Gamma<=1, Gamma>2,
a<=0, first rows in PT). No consumer-specific EOS refusal remains.
The finite-surface-density correction's common EOS energy is exactly zero
in both pre/post captures. Removed its formula and surface-energy evaluation;
TOV's existing optional surface_correction diagnostic remains identically zero
for compatibility. Removed e_at_p's now-unused surface override argument.
Search `rg -n 'junction|finite surface density|surface_energy|4\*pi\*r.*\*\*3.*\/m|surface=\.true\.' src tests -g '*.f90'`
found no other finite-density correction. Static-tide half weight retained:
the exact response limit is zero for Gamma<2; a^2/(2K) for Gamma=2, where
that endpoint weight is still needed. Byte comparison pending rebuild.

`bash records/eos/run_eos_tail.sh junction`: `BITWISE junction removal: TOV
compactness/k2 identical`; cmp exit 0 for both full-precision C/k2 rows above.
Rebuild 11.88 s wall, 21.27+3.14 s CPU, RSS 289079296 bytes; 0 swaps.
Falsifier checked: any byte difference after deleting the junction formula.

### Step 2.4 — tail-only suite and reference pins

`bash records/eos/run_eos_tail.sh suite`, at 7d5c93e, one serialized full run:
`100% tests passed, 0 tests failed out of 43`;
`Total Test time (real) = 138.62 sec`.
Time 138.64 s wall, 134.62+1.80 s CPU, RSS 850984960 bytes, 0 swaps.
No unexpected test failure. EOS 87 passed, 0 failed. Maximum join jump
2.877260939094729e-15; first-law error 2.220446049250313e-16;
strict inverse maximum 4.551914400963142e-15; MPA1 join-cell
1.056044141023449e-11 <= 1.332696948820592e-11; derivative FD
1.740747546108423e-10 <= 1e-8. Exact N1 error 2.220446049250313e-16.
The G5 MPA1 wrong-Gamma continuity error is 3.848962383955433e-7 >1e-12.

Five integration references re-pinned together to captured suite output.
No tolerance or reference label removed/relaxed; no test deleted. Old GR
pins already differed from the measured 2.0 floor output within 1e-4, so
both old-pin and actual floor values are shown below. The measured MPA1
uniform shifts reproduce step 1: M -1.79363e-6, Mb -1.83969e-6,
Omega -3.54983e-6, coordinate radius +5.67387e-6; the surface-truncated
quadrature changes their last printed digits only. Differential-rotation
and scalar-tensor rows retain the same EOS call route and common Hsurface.
Maximum old-pin shift 5.833073777657e-5 (GR Uryu GH M4);
maximum measured floor->tail reference shift also 5.833073777657e-5.
The >1e-4 reference/bar stop is not triggered. Historical G7 GH-spread and
low-compactness TOV k2 shifts remain report-only diagnostics, not re-pins.

Preparation: `perl build-eos-tail/step2/repin.pl --write` (disposable evidence
script retained with logs); it refuses any pin or measured shift >1e-4
before writing. Validation on the captured outputs, without rerunning models:
`for model in gr_uniform gr_constj gr_uryu st_uniform st_spherical; do bash tests/check_regression.sh "build-eos-tail/step2/post/test_$model.stdout" "tests/reference/test_$model.ref" || exit; done`:
PASS 16,16,16,16,12 values; default tol=1e-4, overrides=0 in every row.

Floor-specific scaffolding tests removed/updated in step 2.1: test_eos
selector setup and eight obsolete consumer refusals (the new Gamma>2
loader refusal remains); GR/TOV selector namelists and bh_toroid selector
refusal dispatch. Same EOS assertions now run only on the production tail;
new join-gap and finite surface-response assertions added. The accepted
join-cell bar was applied in step 2.0, not weakened after observing this run.
No neutral benchmark, static-tide, axisymmetric or scalar-tensor bar changed.

Re-pin values (first numeric quantity per existing reference label; secondary
printed binding/unit annotations copied with the corresponding output line):

test_gr_uniform: reference old -> tail; measured floor -> tail relative change
Central rho: 7.325401651E+14 -> 7.325401986E+14; 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10)
Central energy: 8.000000000E+14 -> 8.000000000E+14; 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01; 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00)
Central Omega: 1020.878393051 -> 1020.872226104; 1020.875850039 -> 1020.872226104 (-3.549829296017e-06)
Equator Omega: 1020.878393051 -> 1020.872226104; 1020.875850039 -> 1020.872226104 (-3.549829296017e-06)
Kepler Omega: 1403.129508851 -> 1403.098621402; 1403.108804032 -> 1403.098621402 (-7.257192008833e-06)
ADM Mass: 1.886118321 -> 1.886114938; 1.886118321 -> 1.886114938 (-1.793630846203e-06)
Baryonic Mass: 2.111764917 -> 2.111761032; 2.111764917 -> 2.111761032 (-1.839693409362e-06)
Ang. Momentum: 2.143343064 -> 2.143299023; 2.143316422 -> 2.143299023 (-8.117793444435e-06)
Slow rot. I: 12.210864401 -> 12.210861228; 12.210864401 -> 12.210861228 (-2.598505638450e-07)
GH M2/M^3: -1.177444098E+00 -> -1.177436987E+00; -1.177444098E+00 -> -1.177436987E+00 (-6.039352536589e-06)
GH S3/M^4: -1.324245077E+00 -> -1.324231775E+00; -1.324245077E+00 -> -1.324231775E+00 (-1.004496843596e-05)
GH M4/M^5: 3.075659489E+00 -> 3.075626198E+00; 3.075659489E+00 -> 3.075626198E+00 (-1.082402005778e-05)
T/W: 0.093157868 -> 0.093157470; 0.093158285 -> 0.093157470 (-8.748550920483e-06)
Coord R: 11.747771304 -> 11.747964420; 11.747897764 -> 11.747964420 (+5.673866196350e-06)
Areal R: 14.826867191 -> 14.827026433; 14.826969356 -> 14.827026433 (+3.849539216719e-06)

test_gr_constj: reference old -> tail; measured floor -> tail relative change
Central rho: 7.325401651E+14 -> 7.325401986E+14; 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10)
Central energy: 8.000000000E+14 -> 8.000000000E+14; 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01; 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00)
Central Omega: 4189.811286404 -> 4189.771112767; 4189.787458834 -> 4189.771112767 (-3.901407209958e-06)
Equator Omega: 442.709975593 -> 442.705936899; 442.706834919 -> 442.705936899 (-2.028475571620e-06)
Kepler Omega: 1701.577906615 -> 1701.544151800; 1701.551467535 -> 1701.544151800 (-4.299449731379e-06)
ADM Mass: 1.993897479 -> 1.993897364; 1.993897479 -> 1.993897364 (-5.767598443672e-08)
Baryonic Mass: 2.268959313 -> 2.268958997; 2.268959313 -> 2.268958997 (-1.392708975142e-07)
Ang. Momentum: 1.715367105 -> 1.715370127; 1.715367105 -> 1.715370127 (+1.761722019275e-06)
Slow rot. I: 8.811192498 -> 8.811195966; 8.811192498 -> 8.811195966 (+3.935903114092e-07)
GH M2/M^3: -5.702952967E-01 -> -5.702969005E-01; -5.702952967E-01 -> -5.702969005E-01 (+2.812227295767e-06)
GH S3/M^4: -5.355114205E-02 -> -5.355276362E-02; -5.355114205E-02 -> -5.355276362E-02 (+3.028077344242e-05)
GH M4/M^5: -3.170229674E-01 -> -3.170216660E-01; -3.170229674E-01 -> -3.170216660E-01 (-4.105065354461e-06)
T/W: 0.063059558 -> 0.063059742; 0.063059558 -> 0.063059742 (+2.917876462126e-06)
Coord R: 9.946067070 -> 9.946243670; 9.946205938 -> 9.946243670 (+3.793607354837e-06)
Areal R: 13.189696019 -> 13.189920730; 13.189884361 -> 13.189920730 (+2.757340322677e-06)

test_gr_uryu: reference old -> tail; measured floor -> tail relative change
Central rho: 7.325401651E+14 -> 7.325401986E+14; 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10)
Central energy: 8.000000000E+14 -> 8.000000000E+14; 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01; 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00)
Central Omega: 1744.468324721 -> 1744.454501492; 1744.459330035 -> 1744.454501492 (-2.767930966859e-06)
Equator Omega: 523.340497416 -> 523.336350448; 523.337799010 -> 523.336350448 (-2.767929247237e-06)
Kepler Omega: 1656.996294237 -> 1656.973428775; 1656.980713815 -> 1656.973428775 (-4.396575010924e-06)
ADM Mass: 1.995830248 -> 1.995830265; 1.995830248 -> 1.995830265 (+8.517758396191e-09)
Baryonic Mass: 2.261800906 -> 2.261800878; 2.261800906 -> 2.261800878 (-1.237951581945e-08)
Ang. Momentum: 1.968629483 -> 1.968631635; 1.968629483 -> 1.968631635 (+1.093146282000e-06)
Slow rot. I: 9.372943296 -> 9.372945848; 9.372943296 -> 9.372945848 (+2.722730650527e-07)
GH M2/M^3: -7.306674997E-01 -> -7.306689297E-01; -7.306674997E-01 -> -7.306689297E-01 (+1.957114556972e-06)
GH S3/M^4: -2.228511818E-01 -> -2.228507479E-01; -2.228511818E-01 -> -2.228507479E-01 (-1.947039259476e-06)
GH M4/M^5: -6.750677516E-02 -> -6.751071288E-02; -6.750677516E-02 -> -6.751071288E-02 (+5.833073777657e-05)
T/W: 0.078452089 -> 0.078452204; 0.078452089 -> 0.078452204 (+1.465862814628e-06)
Coord R: 10.196527453 -> 10.196653824; 10.196614403 -> 10.196653824 (+3.866087158177e-06)
Areal R: 13.459758622 -> 13.459907345; 13.459869211 -> 13.459907345 (+2.833162744811e-06)

test_st_uniform: reference old -> tail; measured floor -> tail relative change
Central rho: 7.325401985E+14 -> 7.325401986E+14; 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10)
Central energy: 7.999999998E+14 -> 8.000000000E+14; 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01; 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00)
Central Omega: 991.074925615 -> 991.070018149; 991.074925615 -> 991.070018149 (-4.951659933196e-06)
Equator Omega: 991.074925615 -> 991.070018149; 991.074925615 -> 991.070018149 (-4.951659933196e-06)
ADM Mass: 1.585923706 -> 1.585920280; 1.585923706 -> 1.585920280 (-2.160255242390e-06)
Baryonic Mass: 1.738109131 -> 1.738105380; 1.738109131 -> 1.738105380 (-2.158092339118e-06)
Ang. Momentum: 1.638184652 -> 1.638166355; 1.638184652 -> 1.638166355 (-1.116907057923e-05)
Coupling B: 3.000000000E+01 -> 3.000000000E+01; 3.000000000E+01 -> 3.000000000E+01 (+0.000000000000e+00)
Scalar mass: 2.000000000E-01 -> 2.000000000E-01; 2.000000000E-01 -> 2.000000000E-01 (+0.000000000000e+00)
varphi(0): 5.232732637E-01 -> 5.232722432E-01; 5.232732637E-01 -> 5.232722432E-01 (-1.950223852149e-06)
varphi_max: 5.232750142E-01 -> 5.232739937E-01; 5.232750142E-01 -> 5.232739937E-01 (-1.950217327897e-06)
donutization: 6.119660007E-02 -> 6.119573637E-02; 6.119660007E-02 -> 6.119573637E-02 (-1.411352916684e-05)
T/W: 0.085016415 -> 0.085015348; 0.085016415 -> 0.085015348 (-1.255051744999e-05)
Coord R: 12.334569115 -> 12.334645665; 12.334569115 -> 12.334645665 (+6.206134911206e-06)
Areal R: 14.855610061 -> 14.855678505; 14.855610061 -> 14.855678505 (+4.607283020961e-06)

test_st_spherical: reference old -> tail; measured floor -> tail relative change
Central rho: 7.325401985E+14 -> 7.325401986E+14; 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10)
Central energy: 7.999999998E+14 -> 8.000000000E+14; 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10)
Axial ratio: 1.000000000E+00 -> 1.000000000E+00; 1.000000000E+00 -> 1.000000000E+00 (+0.000000000000e+00)
ADM Mass: 0.013183376 -> 0.013183376; 0.013183376 -> 0.013183376 (+0.000000000000e+00)
Baryonic Mass: 0.013407355 -> 0.013407356; 0.013407355 -> 0.013407356 (+7.458592699368e-08)
Coupling B: 5.000000000E+02 -> 5.000000000E+02; 5.000000000E+02 -> 5.000000000E+02 (+0.000000000000e+00)
Scalar mass: 2.000000000E-01 -> 2.000000000E-01; 2.000000000E-01 -> 2.000000000E-01 (+0.000000000000e+00)
varphi(0): 1.150213607E+00 -> 1.150213642E+00; 1.150213607E+00 -> 1.150213642E+00 (+3.042913055134e-08)
varphi_max: 1.150213829E+00 -> 1.150213864E+00; 1.150213829E+00 -> 1.150213864E+00 (+3.042912467829e-08)
donutization: 4.098045263E-02 -> 4.098032301E-02; 4.098045263E-02 -> 4.098032301E-02 (-3.162971409017e-06)
Coord R: 3.169353516 -> 3.169365804; 3.169353516 -> 3.169365804 (+3.877131389009e-06)
Areal R: 2.909880686 -> 2.909894815; 2.909880686 -> 2.909894815 (+4.855525543617e-06)

Maximum old-pin relative change 5.833073777657e-05

### Step 2.5 — previously unverified consumers, report-only [M]

All rows below reuse the single 2.4 suite and the 2.0 floor suite; no extra
model run or optimization. `perl build-eos-tail/step2/metrics.pl` extracts
paired existing output. Values are printed precision, not exact invariance.
Requested physical T/W/Omega_bar changes max 3.927350358792e-5 (Newtonian
T/W); relativistic/fixed-mass quantities change <=2.36e-11 relative.
All four mode files' `# EOS floor / central energy density:` now print
0.000000000000000E+00 (`rg -n 'EOS floor / central energy density' Cont -g '*.dat'`).
Previous fractions, same order: 1.619303470000265e-5, 4.762657264873932e-13 (step-1
relativistic sentinel), 5.169695883889238e-13, 4.762657264873932e-13.
Surface density is exactly zero; the legacy output label is retained.

Qualification: the Newtonian fixed-axis fixture passes its existing 1.5%
T/W/Omega benchmark but projected_null deteriorates 1.201764998520278e-8 ->
1.116763009553357e-4; lambda -39.25156524596825 -> 367233.0930409939.
This is NOT evidence of a tail neutral root. It is a do_shoot=.false. fixture
(tests/neutral/newtonian.nml:3); its driver only checks finite completion,
normalization and those two benchmarks (physical_f_mode_driver:78-95).
A projected-null shooting check is separate (neutral_constraint_mod:224-226).
Physical benchmark/ref-pin shifts are the 1e-4 stop comparison; near-zero
residual ratios are reported separately, with no residual bar re-pinned.
Attribution of the large Newtonian lambda change between the EOS change and
surface-response change, and its new neutral root, remain UNVERIFIED. Reopen
only if certification of that approximate fixed-axis fixture as a neutral
root is required; one paired projected operator comparison would discriminate
EOS/background change from endpoint response before any root search.

Static tide: both 201/401 rows in both compactness tests pass unchanged bars;
max k2 relative change 3.435e-9. Half-weight response retained at exact
Hsurface: zero for Gamma<2, finite for Gamma=2 (the N1 benchmark).
Axisymmetric: tangent, radial, rotating rows and refusal discriminators pass;
radial neutral root relative shift +1.355e-10, rotating root -4.526e-9.
Scalar-tensor integrations both pass; uniform M/Mb shifts -2.16026e-6/
-2.15809e-6, spherical M unresolved at printed precision, Mb +7.45859e-8.
Their independent physical accuracy is not established by this regression.
All monitored residual channels follow, including deteriorations.
Physical fixtures: columns epsilon_bar, r_ratio, Omega_bar, T/W, lambda, projected_null, linear, continuity, surface.

[M] physical_f_mode_newtonian (floor -> tail):
epsilon_bar: 9.999999999999967E-09 -> 1.000000000000004E-08 (+7.279189390467e-15 relative)
r_ratio: 6.844775902000000E-01 -> 6.844775902000000E-01 (+0.000000000000e+00 relative)
Omega_bar: 6.700239090825326E-05 -> 6.700147057264145E-05 (-1.373586224813e-05 relative)
T/W: 7.968016836318639E-02 -> 7.967703904380830E-02 (-3.927350358792e-05 relative)
lambda: -3.925156524596825E+01 -> 3.672330930409939E+05 (-9.356884045381e+03 relative)
projected_null: 1.201764998520278E-08 -> 1.116763009553357E-04 (+9.291690425569e+03 relative)
linear: 4.383285772472686E-13 -> 4.493803575483696E-13 (+2.521346057450e-02 relative)
continuity: 3.946962451580823E-03 -> 3.908533277708700E-03 (-9.736392059350e-03 relative)
surface: 1.652064829697706E-03 -> 1.524491813540542E-03 (-7.722034502757e-02 relative)

[M] physical_f_mode_relativistic (floor -> tail):
epsilon_bar: 3.399999999880577E-01 -> 3.399999999960561E-01 (+2.352480955217e-11 relative)
r_ratio: 8.113479243000000E-01 -> 8.113479243000000E-01 (+0.000000000000e+00 relative)
Omega_bar: 2.953733215172180E-01 -> 2.953733215205608E-01 (+1.131710368314e-11 relative)
T/W: 4.543006694087685E-02 -> 4.543006694110049E-02 (+4.922743143081e-12 relative)
lambda: -5.171942474160529E-08 -> -5.036158144805987E-08 (-2.625402931934e-02 relative)
projected_null: 3.758699467758443E-11 -> 3.660017536083877E-11 (-2.625427558682e-02 relative)
linear: 3.267468555866275E-14 -> 3.272142522315155E-14 (+1.430454913021e-03 relative)
continuity: 1.029660515468285E-02 -> 1.029660515200708E-02 (-2.598692503847e-10 relative)
surface: 1.217281305022527E-03 -> 1.217281321224632E-03 (+1.331007459984e-08 relative)

[M] physical_f_mode_fixed_mass (floor -> tail):
epsilon_bar: 3.132299280982142E-01 -> 3.132299280913009E-01 (-2.207101762326e-11 relative)
r_ratio: 8.077289851532954E-01 -> 8.077289851555033E-01 (+2.733467003977e-12 relative)
Omega_bar: 2.880881879603285E-01 -> 2.880881879558709E-01 (-1.547304312121e-11 relative)
T/W: 4.652588671588564E-02 -> 4.652588671526097E-02 (-1.342622417107e-11 relative)
lambda: 2.973829017570312E-07 -> 2.974392559455017E-07 (+1.895004323971e-04 relative)
projected_null: 2.627463764270772E-09 -> 2.627961666991243E-09 (+1.894993671241e-04 relative)
linear: 7.989784293004396E-15 -> 8.058303879361198E-15 (+8.575899404042e-03 relative)
continuity: 1.869282570000429E-02 -> 1.869282569643410E-02 (-1.909924877273e-10 relative)
surface: 4.558968539632433E-03 -> 4.558968551239002E-03 (+2.545876090964e-09 relative)

[M] physical_f_mode_weighted_normalization (floor -> tail):
epsilon_bar: 3.399999999880577E-01 -> 3.399999999960561E-01 (+2.352480955217e-11 relative)
r_ratio: 7.300000000000000E-01 -> 7.300000000000000E-01 (+0.000000000000e+00 relative)
Omega_bar: 3.416532179487052E-01 -> 3.416532179514031E-01 (+7.896596078294e-12 relative)
T/W: 6.409581398755544E-02 -> 6.409581398717588E-02 (-5.921720513877e-12 relative)
lambda: -8.266849751865523E+00 -> -8.266849752347746E+00 (+5.833204625651e-11 relative)
projected_null: 3.068565543660103E-04 -> 3.068565542780041E-04 (-2.867991801756e-10 relative)
linear: 6.427579850209848E-14 -> 6.493361388037797E-14 (+1.023426225126e-02 relative)
continuity: 9.856494361743157E-02 -> 9.856494363263295E-02 (+1.542270635185e-10 relative)
surface: 6.943097696270688E-03 -> 6.943096513855908E-03 (-1.703007551378e-07 relative)

Static tide: SDIV C k2_first k2_second y benchmark_relative_error; floor -> tail.
[M] test_static_tide row 0: STATIC_RESULT SDIV C k2(2) y relative_error:   201   1.461367589980271E-01   7.388910469167101E-02   7.392770909003674E-02   8.662634430704624E-01  -2.213773930792584E-05
 -> STATIC_RESULT SDIV C k2(2) y relative_error:   201   1.461367589984097E-01   7.388910443784394E-02   7.392770883645136E-02   8.662634559158557E-01  -2.214117447540964E-05
[M] test_static_tide row 1: STATIC_RESULT SDIV C k2(2) y relative_error:   401   1.461303626655898E-01   7.385413579106342E-02   7.387296420959441E-02   8.661717989831016E-01  -4.953891966248403E-04
 -> STATIC_RESULT SDIV C k2(2) y relative_error:   401   1.461303626659557E-01   7.385413558447790E-02   7.387296400329067E-02   8.661718001569885E-01  -4.953919924491901E-04
[M] test_static_tide_low_compactness row 0: STATIC_RESULT SDIV C k2(2) y relative_error:   201   8.926287848489180E-02   1.290623295374514E-01   1.290921142631528E-01   5.792452683512841E-01   6.487866208648718E-05
 -> STATIC_RESULT SDIV C k2(2) y relative_error:   201   8.926287848477639E-02   1.290623295460269E-01   1.290921142711490E-01   5.792452730821118E-01   6.487872853577770E-05
[M] test_static_tide_low_compactness row 1: STATIC_RESULT SDIV C k2(2) y relative_error:   401   8.925798938564909E-02   1.289959715259464E-01   1.290064333057311E-01   5.791230115960716E-01  -4.493094589692603E-04
 -> STATIC_RESULT SDIV C k2(2) y relative_error:   401   8.925798938554445E-02   1.289959715296791E-01   1.290064333124817E-01   5.791230124956408E-01  -4.493094300458411E-04

m=0 diagnostics: each existing printed row, floor -> tail.
[M] TANGENT_DEFECT nonrotating central enthalpy dp, D_rel, per block rho gama alpha ww:   2.4396E-06  8.3453E-08  8.3453E-08  5.9488E-09  3.8795E-08  0.0000E+00
 -> TANGENT_DEFECT nonrotating central enthalpy dp, D_rel, per block rho gama alpha ww:   2.4396E-06  8.7466E-08  8.7466E-08  6.4195E-09  4.0492E-08  0.0000E+00
[M] TANGENT_DEFECT rotating central enthalpy dp, D_rel, per block rho gama alpha ww:   2.4396E-06  1.2934E-07  1.2934E-07  9.0858E-09  7.3247E-08  2.8722E-08
 -> TANGENT_DEFECT rotating central enthalpy dp, D_rel, per block rho gama alpha ww:   2.4396E-06  1.3864E-07  1.3864E-07  9.7660E-09  7.4639E-08  3.3623E-08
[M] TANGENT_DEFECT rotating axis ratio dp, D_rel, per block rho gama alpha ww:   7.0000E-06  6.1434E-07  3.1468E-07  2.2299E-08  1.2190E-07  6.1434E-07
 -> TANGENT_DEFECT rotating axis ratio dp, D_rel, per block rho gama alpha ww:   7.0000E-06  5.0770E-07  5.0770E-07  2.2532E-08  2.4242E-07  3.6566E-07
[M] TANGENT_FROZEN_OMEGA rotating axis ratio D_rel:   6.0978E-01
 -> TANGENT_FROZEN_OMEGA rotating axis ratio D_rel:   6.0977E-01
[M] RADIAL_KERNEL sigma_1, lowest three / sigma_1:   3.6136E+01  8.5663E-04  2.0475E-03  3.7046E-03
 -> RADIAL_KERNEL sigma_1, lowest three / sigma_1:   3.6136E+01  8.5663E-04  2.0475E-03  3.7046E-03
[M] RADIAL_KERNEL 1-|overlap|, sine of the angle to the family tangent:  -4.4409E-16  1.1152E-08, family surface delta_s H:   7.0642E-10
 -> RADIAL_KERNEL 1-|overlap|, sine of the angle to the family tangent:   2.5535E-15  2.2598E-08, family surface delta_s H:   7.0994E-10
[M] RADIAL_KERNEL without the r_e column sigma_min/sigma_max:   3.5427E-04
 -> RADIAL_KERNEL without the r_e column sigma_min/sigma_max:   3.5427E-04
[M] RADIAL_TANGENT_DEFECT nonrotating family D_rel:   7.1910E-08
 -> RADIAL_TANGENT_DEFECT nonrotating family D_rel:   1.2244E-07
[M] RADIAL_EULER_ROW max|d_r delta E| r_e/(E |U|), nodes 2..surface-4:   3.1690E-11  last four nodes:   1.1180E-02
 -> RADIAL_EULER_ROW max|d_r delta E| r_e/(E |U|), nodes 2..surface-4:   3.2802E-11  last four nodes:   1.1180E-02
[M] RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:   3.657241151E-01  3.657226797E-01  7.739966845E-01  3.9249E-06
 -> RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:   3.657241140E-01  3.657223785E-01  7.739966845E-01  4.7452E-06
[M] RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:  -4.272731731E-03 -4.270432438E-03  7.554984917E-01  5.3813E-04
 -> RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:  -4.272732233E-03 -4.270486032E-03  7.554984917E-01  5.2571E-04
[M] RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:  -2.131138480E-01 -2.131097191E-01  7.428221060E-01  1.9374E-05
 -> RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap:  -2.131137881E-01 -2.131094228E-01  7.428221060E-01  2.0483E-05
[M] RADIAL_FIXED_S_VARIANT R [Msun]:   6.370528497E+00 gap:   1.2482E+01
 -> RADIAL_FIXED_S_VARIANT R [Msun]:   6.370528493E+00 gap:   1.2482E+01
[M] RADIAL_NEUTRAL e_c root R_d, max M_b, max M [g/cm^3]:   2.590575298884E+15  2.590596417147E+15  2.590592783821E+15
 -> RADIAL_NEUTRAL e_c root R_d, max M_b, max M [g/cm^3]:   2.590575299235E+15  2.590596418470E+15  2.590592785231E+15
[M] ROTATING_ROOT delta   1.000E-02 e_c   2.585803625390E+15 gap to the 2b root  -1.8419E-03
 -> ROTATING_ROOT delta   1.000E-02 e_c   2.585803613687E+15 gap to the 2b root  -1.8419E-03
[M] ROTATING_MODEL h_c   4.919523183385E-01 rho0_c [Msun units]   3.17723690E-03  T/|W|, M, M_b [Msun], J   2.31218950E-03  1.64285364E+00  1.80471588E+00  2.48067354E-01
 -> ROTATING_MODEL h_c   4.919523169215E-01 rho0_c [Msun units]   3.17723689E-03  T/|W|, M, M_b [Msun], J   2.31218950E-03  1.64285364E+00  1.80471588E+00  2.48067354E-01
[M] ROTATING_DEFECT lambda   1.4324E-09  projected null   4.5582E-10  rank 13 of 13
 -> ROTATING_DEFECT lambda   1.1893E-09  projected null   3.7847E-10  rank 13 of 13
[M] ROTATING_DEFECT metric response true, implicit   2.8609E-08  9.5161E-09  max GMRES matvecs per trial 14
 -> ROTATING_DEFECT metric response true, implicit   2.8695E-08  9.5161E-09  max GMRES matvecs per trial 14
[M] ROTATING_DEFECT baryon, Delta j (pointwise, term-scaled)   3.4988E-16  4.9519E-16
 -> ROTATING_DEFECT baryon, Delta j (pointwise, term-scaled)   3.9559E-16  4.9667E-16
[M] ROTATING_DEFECT Euler rows 5:6 interior, four-node surface band   7.5674E-03  9.9255E-01
 -> ROTATING_DEFECT Euler rows 5:6 interior, four-node surface band   7.5674E-03  9.9255E-01
[M] ROTATING_DEFECT surface Delta ln h (reported)   3.3236E-12
 -> ROTATING_DEFECT surface Delta ln h (reported)   0.0000E+00
[M] ROTATING_DEFECT symmetry |A-A^T|/|A|, metric part, local identity   7.7278E-02  1.9770E-01  4.1160E-15
 -> ROTATING_DEFECT symmetry |A-A^T|/|A|, metric part, local identity   7.7278E-02  1.9770E-01  3.1472E-15
[M] ROTATING_DEFECT lowest three eigenvalues   1.432360E-09  5.089622E-01  6.933836E-01
 -> ROTATING_DEFECT lowest three eigenvalues   1.189308E-09  5.089622E-01  6.933836E-01
[M] ROTATING_GUARD scaled |grad j| min, cylindrical slope min   6.6246E-01  6.6243E-01  pinned, crossing nodes      1     0
 -> ROTATING_GUARD scaled |grad j| min, cylindrical slope min   6.6246E-01  6.6243E-01  pinned, crossing nodes      1     0
[M] ROTATING_DEFECT background frozen-map residual   6.2276E-13
 -> ROTATING_DEFECT background frozen-map residual   4.3823E-13
[M] ROTATING_MODEL h_c   4.765465512058E-01 rho0_c [Msun units]   3.05223278E-03  T/|W|, M, M_b [Msun], J   4.75399278E-02  1.76429503E+00  1.93812289E+00  1.31659750E+00
 -> ROTATING_MODEL h_c   4.765465521623E-01 rho0_c [Msun units]   3.05223278E-03  T/|W|, M, M_b [Msun], J   4.75399278E-02  1.76429503E+00  1.93812289E+00  1.31659750E+00
[M] ROTATING_MODEL h_c   4.764663550147E-01 rho0_c [Msun units]   3.05158708E-03  T/|W|, M, M_b [Msun], J   4.75410084E-02  1.76429885E+00  1.93812712E+00  1.31662070E+00
 -> ROTATING_MODEL h_c   4.764663544724E-01 rho0_c [Msun units]   3.05158708E-03  T/|W|, M, M_b [Msun], J   4.75410084E-02  1.76429885E+00  1.93812712E+00  1.31662070E+00
[M] ROTATING_GUARD rigid point scaled, cylindrical   9.3075E-01  9.3070E-01
 -> ROTATING_GUARD rigid point scaled, cylindrical   9.3075E-01  9.3070E-01
[M] ROTATING_GUARD manufactured j-constant point scaled, cylindrical   5.4177E-17  5.0605E-17
 -> ROTATING_GUARD manufactured j-constant point scaled, cylindrical   5.4177E-17  5.0605E-17
[M] ROTATING_DISPATCH direct, entry   -8.561537543091498E-03  -8.561537543091498E-03
 -> ROTATING_DISPATCH direct, entry   -8.561537381618361E-03  -8.561537381618361E-03

All integration printed globals (includes unpinned diagnostics), floor -> tail.

[M] test_gr_uniform:
ADM Mass: 1.886118321 -> 1.886114938 (-1.793630846203e-06 relative)
Ang. Momentum: 2.143316422 -> 2.143299023 (-8.117793444435e-06 relative)
Areal R: 14.826969356 -> 14.827026433 (+3.849539216719e-06 relative)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00 relative)
Baryonic Mass: 2.111764917 -> 2.111761032 (-1.839693409362e-06 relative)
Central Omega: 1020.875850039 -> 1020.872226104 (-3.549829296017e-06 relative)
Central energy: 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10 relative)
Central rho: 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10 relative)
Coord R: 11.747897764 -> 11.747964420 (+5.673866196350e-06 relative)
EOS data is in with log(h_min): 1.0436494553743547E-006 -> 1.8973184960340835E-012 (-9.999981820347e-01 relative)
Equator Omega: 1020.875850039 -> 1020.872226104 (-3.549829296017e-06 relative)
GH B0/M^2: -2.061599163E-01 -> -2.061603794E-01 (+2.246314454942e-06 relative)
GH B2/M^4: 1.131337553E-01 -> 1.131334785E-01 (-2.446661469605e-06 relative)
GH M2 spread: 2.976550339E-05 -> 2.976505502E-05 (-1.506341062418e-05 relative)
GH M2/M^3: -1.177444098E+00 -> -1.177436987E+00 (-6.039352536589e-06 relative)
GH M4 spread: 1.368915203E-04 -> 1.376204479E-04 (+5.324855757336e-03 relative)
GH M4/M^5: 3.075659489E+00 -> 3.075626198E+00 (-1.082402005778e-05 relative)
GH S3 spread: 6.946821721E-05 -> 6.946702098E-05 (-1.721981717762e-05 relative)
GH S3/M^4: -1.324245077E+00 -> -1.324231775E+00 (-1.004496843596e-05 relative)
GH asym J/M^2: 6.025481389E-01 -> 6.025454115E-01 (-4.526443322932e-06 relative)
GH asym M/M: 1.000008947E+00 -> 1.000008949E+00 (+1.999982049597e-09 relative)
GH nu20/M^3: 1.118984165E+00 -> 1.118977670E+00 (-5.804371682106e-06 relative)
GH nu40/M^5: -2.854037826E+00 -> -2.854008165E+00 (-1.039264431938e-05 relative)
GH omega30/M^4: -8.405605214E-01 -> -8.405522900E-01 (-9.792751135098e-06 relative)
Kepler Omega: 1403.108804032 -> 1403.098621402 (-7.257192008833e-06 relative)
Slow rot. I: 12.210864401 -> 12.210861228 (-2.598505638450e-07 relative)
T/W: 0.093158285 -> 0.093157470 (-8.748550920483e-06 relative)

[M] test_gr_constj:
ADM Mass: 1.993897479 -> 1.993897364 (-5.767598443672e-08 relative)
Ang. Momentum: 1.715367105 -> 1.715370127 (+1.761722019275e-06 relative)
Areal R: 13.189884361 -> 13.189920730 (+2.757340322677e-06 relative)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00 relative)
Baryonic Mass: 2.268959313 -> 2.268958997 (-1.392708975142e-07 relative)
Central Omega: 4189.787458834 -> 4189.771112767 (-3.901407209958e-06 relative)
Central energy: 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10 relative)
Central rho: 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10 relative)
Coord R: 9.946205938 -> 9.946243670 (+3.793607354837e-06 relative)
EOS data is in with log(h_min): 1.0436494553743547E-006 -> 1.8973184960340835E-012 (-9.999981820347e-01 relative)
Equator Omega: 442.706834919 -> 442.705936899 (-2.028475571620e-06 relative)
GH B0/M^2: -2.316926888E-01 -> -2.316926371E-01 (-2.231404032259e-07 relative)
GH B2/M^4: 6.981317430E-02 -> 6.981337399E-02 (+2.860348379747e-06 relative)
GH M2 spread: 2.031780654E-05 -> 2.031780051E-05 (-2.967840052386e-07 relative)
GH M2/M^3: -5.702952967E-01 -> -5.702969005E-01 (+2.812227295767e-06 relative)
GH M4 spread: 8.702860581E-06 -> 8.361517331E-06 (-3.922196004670e-02 relative)
GH M4/M^5: -3.170229674E-01 -> -3.170216660E-01 (-4.105065354461e-06 relative)
GH S3 spread: 2.040112224E-05 -> 2.040118761E-05 (+3.204235494128e-06 relative)
GH S3/M^4: -5.355114205E-02 -> -5.355276362E-02 (+3.028077344242e-05 relative)
GH asym J/M^2: 4.315140259E-01 -> 4.315148361E-01 (+1.877575122488e-06 relative)
GH asym M/M: 1.000003184E+00 -> 1.000003185E+00 (+9.999966767063e-10 relative)
GH nu20/M^3: 5.458833480E-01 -> 5.458848825E-01 (+2.811040134449e-06 relative)
GH nu40/M^5: 3.473556622E-01 -> 3.473545100E-01 (-3.317061229759e-06 relative)
GH omega30/M^4: -2.305988371E-02 -> -2.306090514E-02 (+4.429467263785e-05 relative)
Kepler Omega: 1701.551467535 -> 1701.544151800 (-4.299449731379e-06 relative)
Slow rot. I: 8.811192498 -> 8.811195966 (+3.935903114092e-07 relative)
T/W: 0.063059558 -> 0.063059742 (+2.917876462126e-06 relative)

[M] test_gr_uryu:
ADM Mass: 1.995830248 -> 1.995830265 (+8.517758396191e-09 relative)
Ang. Momentum: 1.968629483 -> 1.968631635 (+1.093146282000e-06 relative)
Areal R: 13.459869211 -> 13.459907345 (+2.833162744811e-06 relative)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00 relative)
Baryonic Mass: 2.261800906 -> 2.261800878 (-1.237951581945e-08 relative)
Central Omega: 1744.459330035 -> 1744.454501492 (-2.767930966859e-06 relative)
Central energy: 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10 relative)
Central rho: 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10 relative)
Coord R: 10.196614403 -> 10.196653824 (+3.866087158177e-06 relative)
EOS data is in with log(h_min): 1.0436494553743547E-006 -> 1.8973184960340835E-012 (-9.999981820347e-01 relative)
Equator Omega: 523.337799010 -> 523.336350448 (-2.767929247237e-06 relative)
GH B0/M^2: -2.251997203E-01 -> -2.251996410E-01 (-3.521318759970e-07 relative)
GH B2/M^4: 8.680752793E-02 -> 8.680766235E-02 (+1.548483215653e-06 relative)
GH M2 spread: 2.540307187E-05 -> 2.540328695E-05 (+8.466692575636e-06 relative)
GH M2/M^3: -7.306674997E-01 -> -7.306689297E-01 (+1.957114556972e-06 relative)
GH M4 spread: 3.043814291E-05 -> 3.517785274E-05 (+1.557161303833e-01 relative)
GH M4/M^5: -6.750677516E-02 -> -6.751071288E-02 (+5.833073777657e-05 relative)
GH S3 spread: 1.801269997E-05 -> 2.492930953E-05 (+3.839851644406e-01 relative)
GH S3/M^4: -2.228511818E-01 -> -2.228507479E-01 (-1.947039259476e-06 relative)
GH asym J/M^2: 4.942605186E-01 -> 4.942610469E-01 (+1.068869513432e-06 relative)
GH asym M/M: 1.000002394E+00 -> 1.000002390E+00 (-3.999990532940e-09 relative)
GH nu20/M^3: 6.975987851E-01 -> 6.976001117E-01 (+1.901666155974e-06 relative)
GH nu40/M^5: 1.256066203E-01 -> 1.256109062E-01 (+3.412160911404e-05 relative)
GH omega30/M^4: -1.289540295E-01 -> -1.289536578E-01 (-2.882422530282e-06 relative)
Kepler Omega: 1656.980713815 -> 1656.973428775 (-4.396575010924e-06 relative)
Slow rot. I: 9.372943296 -> 9.372945848 (+2.722730650527e-07 relative)
T/W: 0.078452089 -> 0.078452204 (+1.465862814628e-06 relative)

[M] test_st_uniform:
ADM Mass: 1.585923706 -> 1.585920280 (-2.160255242390e-06 relative)
Ang. Momentum: 1.638184652 -> 1.638166355 (-1.116907057923e-05 relative)
Areal R: 14.855610061 -> 14.855678505 (+4.607283020961e-06 relative)
Axial ratio: 7.000000000E-01 -> 7.000000000E-01 (+0.000000000000e+00 relative)
Baryonic Mass: 1.738109131 -> 1.738105380 (-2.158092339118e-06 relative)
Central Omega: 991.074925615 -> 991.070018149 (-4.951659933196e-06 relative)
Central energy: 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10 relative)
Central rho: 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10 relative)
Coord R: 12.334569115 -> 12.334645665 (+6.206134911206e-06 relative)
Coupling B: 3.000000000E+01 -> 3.000000000E+01 (+0.000000000000e+00 relative)
EOS data is in with log(h_min): 1.0436494553743547E-006 -> 1.8973184960340835E-012 (-9.999981820347e-01 relative)
Equator Omega: 991.074925615 -> 991.070018149 (-4.951659933196e-06 relative)
Scalar mass: 2.000000000E-01 -> 2.000000000E-01 (+0.000000000000e+00 relative)
Slow rot. I: 17.179592976 -> 17.179568779 (-1.408473415647e-06 relative)
T/W: 0.085016415 -> 0.085015348 (-1.255051744999e-05 relative)
donutization: 6.119660007E-02 -> 6.119573637E-02 (-1.411352916684e-05 relative)
varphi(0): 5.232732637E-01 -> 5.232722432E-01 (-1.950223852149e-06 relative)
varphi_max: 5.232750142E-01 -> 5.232739937E-01 (-1.950217327897e-06 relative)

[M] test_st_spherical:
ADM Mass: 0.013183376 -> 0.013183376 (+0.000000000000e+00 relative)
Ang. Momentum: 0.000000000 -> 0.000000000 (+0.000000000000e+00 relative)
Areal R: 2.909880686 -> 2.909894815 (+4.855525543617e-06 relative)
Axial ratio: 1.000000000E+00 -> 1.000000000E+00 (+0.000000000000e+00 relative)
Baryonic Mass: 0.013407355 -> 0.013407356 (+7.458592699368e-08 relative)
Central Omega: 0.000000000 -> 0.000000000 (+0.000000000000e+00 relative)
Central energy: 7.999999998E+14 -> 8.000000000E+14 (+2.500000000625e-10 relative)
Central rho: 7.325401985E+14 -> 7.325401986E+14 (+1.365112797970e-10 relative)
Coord R: 3.169353516 -> 3.169365804 (+3.877131389009e-06 relative)
Coupling B: 5.000000000E+02 -> 5.000000000E+02 (+0.000000000000e+00 relative)
EOS data is in with log(h_min): 1.0436494553743547E-006 -> 1.8973184960340835E-012 (-9.999981820347e-01 relative)
Equator Omega: 0.000000000 -> 0.000000000 (+0.000000000000e+00 relative)
Scalar mass: 2.000000000E-01 -> 2.000000000E-01 (+0.000000000000e+00 relative)
Slow rot. I: 15636.109289492 -> 15636.027580143 (-5.225682904081e-06 relative)
T/W: 0.000000000 -> 0.000000000 (+0.000000000000e+00 relative)
donutization: 4.098045263E-02 -> 4.098032301E-02 (-3.162971409017e-06 relative)
varphi(0): 1.150213607E+00 -> 1.150213642E+00 (+3.042913055134e-08 relative)
varphi_max: 1.150213829E+00 -> 1.150213864E+00 (+3.042912467829e-08 relative)

### Step 2.6 — final shared route and scope

Final classification: eos_tail_inventory_tail_only.md; complete raw uses in
its _1/_2 companions (182/158 lines including headers). All 12 public EOS
entries plus eos_tail_state and every enthalpy_min use searched across all
src/tests files, excluding legacy/backups/build trees. Final rerun after
last source edit: 336 matches, sorted-output `cmp` exit 0, identical.
Row-one/constant/refusal searches find no executable EOS floor, selector,
consumer-local tail formula or below-row-one clamp outside eos_mod.
Remaining geometric support masks clamp to the common vacuum surface only;
TOV p>0 is the integration stopping condition (sphere_mod:153).
Dev's surface-truncated matter quadrature uses this same Hsurface
(analysis_mod:256-268). No quadrature body duplicated.

Loader tail refusals remaining, with nonzero/message checked once:
first-row PT eos_mod:110; Gamma<=1/nonfinite :114-115; Gamma>2 :116;
a<=0/nonfinite :120-121. N1 Gamma=2 is admitted (not refused);
MPA1 Gamma=1.5842499728576338. Manufactured Gamma=3 is refused;
no extra real-table survey. Domain/format/explicit-body guards and unchanged
neutral GR/PT/generated-polytrope restrictions listed in final inventory.
No EOS-tail refusal remains in disk, radial, restart/regrid or bh_toroid.
Static-tide half weight remains (stationary_f_mode_mod:640-642).
The only post-suite source edit was a comment replacing the obsolete
"zero EOS floor" description at axisymmetric_neutral_mod:219; no arithmetic
changed after the 43/43 run. Reference updates were checked on captured output.

Parameter placement as landed: `git diff 5c5f6ec -- tests/CI/para_panel.f90`
is empty. Exact owner-panel addition: NONE. No environment EOS switch,
no parameter-file comments added. Owner tree/panel untouched; production
local-panel build itself not run. Restart binary format unchanged; new
write/read restart test passes. Old floor-era restart/regrid physics remains
unverified; no migration or silent table reconciliation introduced.

Functions added by this continuation: none. Existing eos_tail_state extended
in place (eos_mod:409); e_at_p/pe_at_h optional responses forward it.
Inherited production addition: that one shared state body, plus existing
interpolation_residual (:360) and energy_residual (:491) callbacks reusing
Hermite/Brent and the same state body. Test helpers tail_checks (:132),
analytic_checks (:260), refusal_case (:296). Reuse searches and nearest
existing pchip_slopes (:162), endpoint_slope (:201), interp_eos_pair (:372),
and generator make_gamma_tab:81-83 are recorded above; no new generator or
second EOS operation. Removed selector state/branches/refusals and e_at_p's
surface override; merged dev removes the test-local truncated_baryon_mass.

Final resources: continuation peak build RSS 295796736 bytes; peak suite
850984960 bytes (~0.793 GiB); Wolfram 208666624 bytes. Build -j2, suite
serial/one BLAS thread. All timed jobs zero swaps; system swap unchanged
2538.25 MiB; no Jetsam newer than this continuation's start (latest retired
file 2026-11-15 19:35). No WolframKernel, solver or ctest process remains;
PID-owned suite lock removed. Blob scan command:
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
returned no objects. No branch/push/HANDOFF edit. No performance tuning.
Ignored build/capture logs retain reproducibility evidence named here.

Verified result: runtime tail-only EOS, exact identities/surface responses,
join/inverse bars under the owner's ruling, four intended EOS refusals,
3/3 scaffolding byte sentinels, two TOV C/k2 rows byte-identical after junction
removal, merged floor suite 43/43, tail-only suite 43/43, all requested
consumer rows measured. No reference/physical benchmark shift exceeds 1e-4.
UNVERIFIED: Newtonian fixed-axis lambda deterioration's attribution/new
neutral root (see 2.5); disk numerical equilibrium; old floor restart/regrid;
high-order tail derivative accuracy; broader EOS tables; full-GR QNM admission;
independent scalar-tensor accuracy. No new sweep proposed: these require a
specific eligibility/use decision to reopen, not more of the passed rows.

Start HEAD 3071fd86c2419ec0d78e1060f85706d23aea71d5; merged dev
5c5f6ec3d6749fd24add28ea53fc9146625271ff, merge 2bcbd43.
Continuation commits before final inventory commit: 652362c, 5f23cea,
7d5c93e, 327dc5f, 784a7f9. Final commit/HEAD printed in dispatcher end report.

Final landing STOP under the brief's unattributed-shift rule: Newtonian
projected_null 1.201764998520278e-8 -> 1.116763009553357e-4, lambda
-3.925156524596825e1 -> 3.672330930409939e5. Two candidate causes remain:
changed low-density EOS/background at fixed axis, or changed surface response
in the projection. Discriminating observations checked: all three tail
scaffolding sentinels exact (2.2); unit analytic surface responses exact and
MPA1/N1 finite-difference checks pass (2.4); source confirms this Newtonian
fixture does not shoot the new neutral point (newtonian.nml:3), whereas
physical_f_mode_driver:78-95 checks completion/normalization/TW/Omega only.
These distinguish a benchmark pass from a verified projected null, but do
not isolate those two numerical causes. No diagnosed implementation bug or
formulation-change requirement established; no speculative fix attempted.

Proposed owner ruling: retain this row explicitly as a fixed-axis benchmark,
with its changed projected residual recorded, rather than certify a tail
neutral root from it. If a tail neutral point must be certified, authorize
a separate bounded attribution/recertification task; the cheapest observation
that changes that decision is the paired projected-operator comparison named
in 2.5, before any shooting/sweep. All other numbered work and evidence is
complete; no remaining independent run would change this ruling.

## Dispatcher attribution of the Newtonian fixed-axis shift — 2026-11-15

Supersedes the "Final landing STOP" and the UNVERIFIED Newtonian item above.
Six runs of `physical_f_mode_driver` on `tests/neutral/newtonian.nml` with
only `axis_ratio` changed (floor = base build c304308, tail = tail-only tree):

| axis_ratio | lambda floor | lambda tail |
|---|---:|---:|
| 0.6844575902 | 2.066933677905161E+05 | 5.740699189301303E+05 |
| 0.6844775902 | -3.925156524596825E+01 | 3.672330930409939E+05 |
| 0.6844975902 | -2.066995349793439E+05 | 1.603232300907617E+05 |

Slope d lambda/d axis_ratio: floor -1.0335e10, tail -1.0344e10 (0.09 % apart).
Predicted tail root 0.6845131; run there: lambda -1.082538101681417E+02,
projected_null 3.292496328039982E-08 (floor fixture: 1.2e-8). Cause: the
neutral point moved by +3.55e-5 in axis ratio (5.2e-5 relative) because the
background changed (the old floor was 1.6e-5 of the central density in this
near-Newtonian model); the projected operator is unchanged. Falsifier
(different slope, or no nearby root) checked, absent. The fixture's
`axis_ratio` is re-pinned to 0.6845131. Final tree: ctest 43/43, 147 s wall,
853 MB peak RSS, 0 swaps.
