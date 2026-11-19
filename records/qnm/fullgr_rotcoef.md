# Full-GR first-order rotation of the quadrupole f-mode

Disposable Wolfram evidence. Start HEAD 4d4b252dcdd288b45474c8ae93e3e5bfbd82d6b6 (dev).
The planned validation is restricted to this reference. No GRASS calculation is used.

Stage 4 starts both positive-frequency branches at the spherical 401 x 8
root, with m=+2 retrograde and m=-2 prograde
([lane 4, lines 14–22](fullgr_qnm_lane4.md#L14), [sequence, lines 7–18](fullgr_qnm_lane4_2.md#L7)).
The rigid equilibrium sets Omega_c=Omega_e=Omg in
[src/theory/spin_updates_mod.f90:127](../../src/theory/spin_updates_mod.f90#L127)
and restores the inverse code length in
[src/theory/rotation_solver_mod.f90:175](../../src/theory/rotation_solver_mod.f90#L175).
Both omega and Omega_e are angular frequencies in the same code time unit.
The common convention is exp(i omega t+i m phi), outgoing exp(-i omega R_*),
with positive Im omega for decay ([contract, lines 20–26](fullgr_contract.md#L20)).
The target is c_m=-D_Omega/D_omega at the outgoing, nonrotating f-mode
root of the matching determinant, S=Re(c_+2-c_-2), and C_eff=1+c_m/m.
At fixed central energy density the Hartle metric changes at linear order
through g_tphi. The spherical matter and diagonal metric have no linear change.
With M fixed at this order, d(M omega)/d(M Omega) is exactly c_m.

Planned order and walls, estimates below 2 GiB per kernel:

1. Project the held Einstein and IL92 equations with Hartle inputs and
   explicit l=2, m=±2 harmonics. Derive the background dragging equation
   from the held background rows. Stage the projected row jets once
   (600 s). Test the static axial l=3 to polar l=2 block explicitly.
2. Reduce to first-order radial evolution using the held DL variables and
   match to a vacuum two-component system. Check reduction against the
   projected held rows including static and first-order residuals, exactly
   (1200 s, C1). A nonzero C1 residual stops this reference.
3. Anchor to the independent Newtonian barotrope f-mode and Ledoux
   integral at e_c=2e14, 2e13, 2e12 g/cm^3 (each at most 1200 s, C2).
   Require decreasing absolute gaps and final gap <=5M/R, with the
   registered one Newtonian rerun on a failure.
4. C3 is conditional on an available rotating horizon treatment and the
   held Kerr Leaver recurrence within 1200 s.
5. Integrate the determinant and its rotation derivative at two complex
   contour angles and two numerical settings separately for each m
   (1200 s per setting, C4). Require relative spread <=1e-6 and independent
   signed mirror defect <=1e-8. Stop if two setting changes fail to reach
   the bar. Evaluate both C5 variants once each with the same match
   definition, and report C6 without a further run.

Held geometry and fluid bodies have one owner
([Einstein, lines 10–65 and 83–108](../../wolfram/egal_fullgr_einstein.wl#L10),
[IL92, lines 112–149 and 272–307](../../wolfram/egal_il92_full_gr.wl#L112)).
The 1-D reference provides the held spherical setup, centre/surface
variables, vacuum normalisation, and root and contour machinery
([reference, lines 19–91 and 105–188](../../wolfram/egal_fullgr_reference1d.wl#L19)).
A DL extension by transcription would still require the full C1
comparison. Evaluating the generic 2-D operator at finite spin would
introduce unrequested higher-order structure and would need a numerical
angular solve. The projected jets retain only the exact tangent before
1-D matching.

Reuse search before edits:

```sh
rg -l -i 'Lane.Emden|Ledoux|Kojima|Detweiler.Lindblom|Hartle.?Thorne|frame.dragging|Zerilli' wolfram /Users/horay/ptmp/Celephais/wolfram -g '*.wl' -g '*.wls'
rg -n 'sourceAssignment|ricciVariation|connectionSeries|einsteinChange|tovFirst|vexpr|h0expr' wolfram/egal_m0_general_omega.wl
rg -n 'Kerr|small|aSpin|LeaverFraction' /Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl
```

The new body list and nearest held implementations are recorded with the
checks. The estimated cost of the first symbolic dispatch is under 600 s
and 1.5 GiB, based on the small projected radial jet inventory and the
spherical reference. Preflight memory free 50%, swap 1137.56 MiB, last
Jetsam 01:41:40 local versus 12:42 dispatch, foreign kernel PID 2582.

Projection attempt 1 exited 2 before geometry. The alternatives were a
selector bootstrap failure and an empty source inventory. The selector
guard passed and ReadList printed `sourcePath is not a string`, followed
by `SOURCE_ASSIGNMENT=FAIL bg count=0`. The bootstrap's held
`egal_m0_general_omega.wl:19` is executed before the corresponding
sourcePath assignment at :18. The harness now binds that path before
release. No geometry, equation or bar changed.

Projection attempt 2 reached the fluid harness and exited 2. A malformed
metric contraction and a missing azimuthal basis were candidates for the
`Outer::heads` message. The held qInv at `egal_il92_full_gr.wl:142`
contains the only mixed Dot/List Outer in this stage. Its phiVector
input at :128 was absent. The stress selector also printed
`SOURCE_ASSIGNMENT=FAIL einsteinChange count=0`: the generic reference
importer assigns only the geometry key, while its selector looks up
einsteinChange under the curvature key (m=0 source :30–39). Import the
held phiVector and use the existing Einstein `ilObject` at :27–28 to
select stress. A successful projection with no Outer message is the
discriminating rerun.

Projection attempt 3 completed. Exact axial-to-polar static block, in
the order tt,tr,rr,tA,rA,sphere trace,sphere TF,radial Euler,angular
Euler,energy, is `{0,0,0,0,0,0,0,0,0,0}` (`project.log`).
The axisymmetric axial l=1 Hartle field couples to polar l=2 and
axial l=1,3 by angular momentum and parity.
For |m|=2 the l=1 harmonic vanishes. In the polar equation the
axial forcing block starts at O(Omega) and the induced axial l=3
amplitude starts at O(Omega) on the branch with a spherical polar
f-mode. Their product contributes at O(Omega^2). The zero block was
tested on arbitrary radial axial metric and fluid amplitudes.
Differentiating the polar equation confirms both axial terms vanish,
the zero-order block times the first-order axial amplitude and the
first-order block times the zero-order axial amplitude.

Next dispatch reduces the row jets using U=sqrt(f)W to remove
radicals. The static solutions are furnished by the held DL formulas,
which give the source evaluation on the spherical solution.
Nine selected equations including the radial derivative of the
trace-free equation determine the tangent evolution and constraints;
verification then compares against the full projected equations.
Peak estimate 1.5 GiB, one kernel.

The first radial attempt stopped at the static DL regression before
solving any tangent. Competing causes were a DL field convention
mismatch and an angular-input error. The staged-row discriminator
printed tt's X coefficient `10 Pi r^2 lapse/cs` (DL `8 Pi r^2 lapse/cs`)
and energy's X coefficient `-5 I omega r^2/(4 cs lapse^2)` (DL
`-I omega r^2/(cs lapse^2)`). The radial pressure input at
`egal_fullgr_rotcoef.wl:135` omitted the scalar harmonic on X only.
The scalar moment of 1 against Y divided by the norm of Y for
Y=sin^2(theta) is (4/3)/(16/15)=5/4. Apply Y to that input, as the held
DL pressure definition already does at `egal_m0_general_omega.wl:292`.
This repairs the projection harness. The held equations and bars are unchanged.

| Section / attempt | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| project 1 | 85903 | 2 | 2.03 | 0 sampled | 93995008 |
| project 2 | 89355 | 2 | 2.02 | 0 sampled | 94076928 |
| project 3 | 89618 | 0 | 12.15 | 224 | 238993408 |
| reduce 1 | 91441 | 1 | 16.20 | 454 | 93913088 |
| static-discriminator | 91750 | 0 | 2.03 | 0 sampled | 191987712 |

The static discriminator reads the previous stage and takes under 3 s.
The corrected projection must replace that stage before reduction.

The corrected projection, both static DL regressions and all 20
interior tangent residuals completed exactly. The radial derivatives of
both auxiliary metric amplitudes also agree in each sign, and the
background t-phi row gives the Hartle dragging rate exactly.
The independent vacuum reduction now takes the seven source tensors at
zero matter, with the same algebraic elimination and the held static
Zerilli normalisation. It checks the entire vacuum tangent and the
asymptotic phase before numerical matching. Peak estimate 1.5 GiB.

| Section / attempt | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| project 4 | 93392 | 0 | 12.16 | 240 | 241876992 |
| reduce 2 | 94373 | 0 | 115.65 | 772 | 93978624 |
| verify-rows | 573 | 0 | 80.98 | 930 | 93782016 |

Vacuum dispatch 1 gave zero for the seven tangent rows, both auxiliary
jet relations and the held Zerilli map for m=+2. It then stopped on a
stronger provisional harness condition, namely that the full 1/r
tangent matrix vanish. Competing readings of the observed matrix were
a spin phase shift and a change of far-field eigenvectors. The printed
matrix has zero diagonal and entries B21=omega^2 B12, with
B12=-inertia omega/3. Its expectation between left/right eigenvectors
(sign i omega,1) and (1,sign i omega) is zero for both signs. Phase
depends on those expectations, whereas the original matrix-wide
zero test at the vacuum normalisation implementation tested both
eigenvectors as well. Rerun checks the actual phase condition exactly;
the equations, radial maps and the C1 row zero bars are unchanged.
Vacuum dispatch 1 PID and resources are included in the next table.

C1 PASS, including vacuum. All four checks used the held general-m tensor
bodies with the Hartle chart inputs, then exact angular moments. The
first-order IL92 Euler and energy rows are the held equations before
inversion, and the pressure/potential reconstruction gives the held
stress. The static angular blocks were evaluated before any first-order
mode correction. In vacuum the phased Schwarzschild generator agrees
exactly with the held Zerilli generator. Both first-order eigenvalue
corrections at order 1/r vanish. Selected interior rows and auxiliary
jets verify the differential reduction. Every omitted row was then
substituted and verified separately.

| Section / attempt | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| exterior-symbolic 1 | 3807 | 1 | 2.03 | 0 sampled | 93968640 |
| exterior-symbolic 2 | 5180 | 0 | 4.05 | 227 | 93929472 |

All commands used the prefix
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_rotcoef.wl`
and the section in the first column. The owned kernels all terminated.
Peak 930 MiB tree. No extension to finite rotation is claimed.

C1 functions and nearest held bodies (search above, with
`rg -n 'polar|angular|harmonic|connectionSeries|ricciVariation|Zerilli' wolfram/egal_*.wl`):

- `spinJet`, `angularMoment`, `polarProject`, `projectedRows` specialise
  and integrate the spin jet of the held tensor equations. The nearest
  `sphericalTensor` in `egal_m0_general_omega.wl:76` is a pointwise
  static pullback, so it cannot project Hartle corrections or test the
  axial-to-polar block. All geometry and stress formulas are held imports.
- `radialSimplify`, `radialReduction`, `verifyRadialTangent` extend
  the held DL constraint, radial rates and derivative substitutions
  at `egal_m0_general_omega.wl:263–283` to a forced tangent. The held
  body has no forcing derivative or tangent jet map.
- `vacuumPhaseMatrix` extends the held spherical surface transform in
  `egal_fullgr_reference1d.wl:166–169` to a matrix on the exterior
  tangent. The numerical reference has a stationary scalar potential,
  so applying that potential alone would omit the spin matrix.

Owner work moved HEAD to ef8f7e6 during C1, touching only HANDOFF.md.
C1 committed by explicit path as 56649ae. The first Newtonian dispatch
(8862) printed a parse error and no final marker despite launcher exit 0.
Candidates were a malformed held-source expression and mismatched
delimiters in this script. A comment- and string-aware delimiter scan
showed the numericImports body opened with "(" at :330 and closed with
"]" at :350. Use the matching closing parenthesis. This was before
the Newtonian check ran. Wall 2.02 s, peak tree 0 sampled, time(1)
max RSS 94044160 B.

Newtonian dispatch 2 (11403) exited 1 with match residual
`-1.1988482930784162e8`. The alternatives were convergence to a
different eigenvalue and symbolic evaluation before shooting. The
printed centre values, in particular U=1e-10+4.76190476e-22 at x=1e-5,
identify a=0 through the centre coefficient (2/3-a)/14. FindRoot's
symbolic pass evaluated `First[shoot[a]]` to a because the numeric-only
shoot had not fired. Send FindRoot a NumericQ objective that returns
the first shoot result only after integration. The Newtonian equations
and root and C2 bars are unchanged. Wall 2.03 s, peak tree 0 sampled,
time(1) max RSS 93765632 B.

Newtonian known answer completed (11814, exit 0, 4.05 s, peak tree
184 MiB, time(1) 93962240 B). The Euler–Poisson frequency parameter
a=omega^2/(4 Pi rho_c) is 0.15253006786855418, the Ledoux integral
is 0.49909453369058042 and the determinant residual is 2.16e-17.
In the co-rotating coordinate the frequency is sigma=omega+m Omega.
For exp(i sigma t), first-order Coriolis projection gives
delta sigma=i<xi,Omega cross xi>/<xi,xi>. With exp(i m phi) the
angular contraction is -i m Omega times the numerator of C;
integration of the angular derivative uses the vanishing m=2 pole
values. Thus delta sigma=m Omega C, and the inertial slope is
-m(1-C), or -1.0018109326188392 for m=+2.

The weak-field runs integrate the stellar tangent with the same radial
operator and the vacuum Riccati tangent, using the Newtonian eigenvalue
only for the spherical root seed. Each density is a separate
1200 s section. Estimated peak is below 1.5 GiB.
