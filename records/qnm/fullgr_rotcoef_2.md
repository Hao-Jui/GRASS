# Full-GR rotation coefficient, numerical checks

Continuation of [the projected equations and Newtonian benchmark](fullgr_rotcoef.md).

Weak-14 dispatch 1 (12118) exited 2 before the numerical body.
A missing interpolation default and an ambiguous held assignment were
candidates. The selector printed `starInterpolation count=2` and
`rg -n starInterpolation wolfram/egal_fullgr_reference1d.wl` located
the default at :114 and the independent crosscheck's Block override at
:348. Exclude only that override when importing the default. Wall
2.03 s, peak tree 0 sampled, time(1) max RSS 94060544 B.

Weak-14 dispatch 2 reached the interior cut (46.29 s interior) and
failed the exterior coverage guard. The contour discriminator would
distinguish a failed IVP from a domain-start comparison. Its first
launch (19160) stopped at a parser error. The named comment line
contained the Wolfram closing-comment token inside the written
tortoise-coordinate subscript. Replace that notation in the comment
only. 2.03 s, launcher exit 0 without the final marker, peak tree 0
sampled, time(1) max RSS 94011392 B.

The exterior-domain discriminator (22605) returned a valid
InterpolatingFunction on [0.4874065486705655,3679.999182222495]
without a convergence message. Matching at t=0 would extrapolate.
This is the endpoint case reproduced by the held reference at
`fullgr_reference1d.md:161–166`. The tangentExterior call had requested
exactly t=0 at its inner endpoint. Use the held reference's negative
padding and matching at t=0 with a strict coverage check. Scale the
padding as max(1,(r_s-2)/8) for weak stars whose surface is far out in
units of M. The contour, equations, root and C2 accuracy bars remain
the same. The discriminator took 2.02 s, launcher exit 1, peak tree
0 sampled, time(1) 93896704 B. Weak-14 dispatch 2 (12760) took 50.60 s,
peak tree 208 MiB, time(1) 209584128 B, exit 1.

Weak-14 dispatch 3 (24083) certified M omega at
0.015151946919427787+7.162432930729207e-7 i with matching residual
2.11e-17+4.55e-21 i. It then hit 1200 s inside the interior tangent,
before reaching the exterior. The preceding ten spherical shots took
46–62 s each. The two alternatives for the tangent time are the cost of
evaluating the extended system throughout the star and a concentration
of accepted steps near an endpoint. Preserve the certified root from
`weak-field.log:198–200`, checkpoint successful spherical roots before
the tangent, and report accepted steps at fixed radius milestones.

Weak-14 dispatch 4 (68524) used the displayed root at its reported input
precision and the new progress monitor. Failure candidates were the
monitor and the reduced precision of the fixed frequency argument.
The IVP accepted steps but emitted `NDSolveValue::ndstf` by r/R=1.74e-6.
The `precw` message shows approximately five significant digits in a
centre datum computed through a cancelling expression, compared with
more than twenty in the previous launch. Evaluate the same fixed root
at the IVP's working precision, following the held root input at
`egal_fullgr_reference1d.wl:208–213`. This fixes numerical evaluation of
the argument. The already measured root residual remains the bound on
its accuracy as a root.

| Section / attempt | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| newtonian 1 | 8862 | 0, parse failure | 2.02 | 0 sampled | 94044160 |
| newtonian 2 | 11403 | 1 | 2.03 | 0 sampled | 93765632 |
| newtonian 3 | 11814 | 0 | 4.05 | 184 | 93962240 |
| weak-14 1 | 12118 | 2 | 2.03 | 0 sampled | 94060544 |
| weak-14 2 | 12760 | 1 | 50.60 | 208 | 209584128 |
| exterior-domain 1 | 19160 | 0, parse failure | 2.03 | 0 sampled | 94011392 |
| exterior-domain 2 | 22605 | 1 | 2.02 | 0 sampled | 93896704 |
| weak-14 3 | 24083 | 124 | 1201.14 | 201 | 200589312 |
| weak-14 4 | 68524 | 1 | 20.24 | 167 | 93978624 |
| weak-14 5, stopped for timing | 70617 | 137 | 273.45 | 171 | 188792832 |
| matrix-runtime 1 | 80641 | 1 | 2.03 | 0 sampled | 93749248 |
| matrix-runtime 2 | 81077 | 1 | 2.02 | 0 sampled | 198508544 |
| matrix-runtime 3 | 81609 | 0 | 4.05 | 183 | 94027776 |
| weak-14 6 | 81723 | 0 | 612.95 | 198 | 94044160 |
| weak-root-13 | 93686 | 0 | 400.39 | 188 | 191250432 |
| weak-13 1 | 2551 | 1 | 4.05 | 185 | 94060544 |
| weak-centre-13 | 4331 | 0 | 12.13 | 194 | 93831168 |
| weak-13 2 | 4637 | 1 | 4.04 | 185 | 93782016 |
| weak-start-13 | 7202 | 0 | 8.08 | 190 | 189087744 |
| weak-13 3 | 8332 | 0 | 707.37 | 210 | 210190336 |
| weak-root-12 | 37949 | 0 | 301.26 | 206 | 93814784 |
| weak-12 | 45887 | 0 | 928.24 | 200 | 93863936 |
| weak-report | 56471 | 0 | 2.02 | 0 sampled | 93749248 |

To keep the remaining independent solves inside the wall budget, test
the exact common-expression evaluator used in Celephais
`egal_geometry_tangent.wl:353–354` on the three existing matrices.
`rg -n -i 'optimizeexpression|common subexpression|HornerForm|expression optimization' wolfram /Users/horay/ptmp/Celephais/wolfram -g '*.wl' -g '*.wls'`
found that held route and the existing compiler export path. Keep the
matrix calculation and numeric precision identical. Require exact
equality of the held and shared-expression evaluations at three exact
inputs, covering centre-like, bulk and surface-like radial jets, before
using the faster expression. The timing measures one batched evaluation
at the same inputs and determines whether it can reduce the remaining
section walls. Cap 1200 s, estimated under 10 s and 1 GiB.

The padded-frequency run reproduced the centre residue 2.12114e-9
and reached r/R=0.00101 at 104 s and 0.01005 at 209 s. This rules out
stagnation at the starting radius as the cause of the long run. Shut
down the unshared-expression solve after obtaining that diagnostic.
TERM to the owned 70617 did not terminate it while it evaluated, and
the first 2.03 s matrix attempt overlapped before 70617 was stopped
by KILL. Subsequent launches check that the owned kernel has exited
before dispatch.

Matrix-runtime attempts 1 and 2 failed the evaluator comparison.
Changed algebra and failed binding were candidates. The diagnostic
selected the first entry at the first point and printed `rad`, `mas`
and other free inputs in the optimised value, while the original
entry contained only exact constants. The Function was in the
right side of the substitution rule, so lexical capture prevention
renamed its intended formal arguments. Assemble its held body under
an inert template head, then replace the head with Function.
Attempt 3 gives exact zero after Together on every entry at the three
points. The batch time drops from 0.904464 s to 0.491129 s, 1.84 times
faster. Retain the shared-expression evaluator. No ODE method, centre
data, setting or accuracy threshold changed.

For C4, the held TSV has identical M omega strings within each pair
`base_a`/`base_b` and `fine_a`/`fine_b` (`roots.tsv:3–6`). Stellar
coefficients and their IVP take no contour-angle input. Save each
completed interior jet under its m and precision setting, keyed by
the frequency and all its numerical inputs. Run both contour IVPs
and both matching guards separately. Recompute the interior when any
input differs and compute the minus sequence independently. This
removes four repeated interior IVPs while preserving all eight angle
and setting comparisons.

The weak-field root and tangent can each take several minutes. Dispatch
the remaining spherical roots as separate 1200 s checkpoint sections
before their 1200 s tangents. The checkpoint holds the same fixed root
that would be used in a combined run. This prevents the spherical shots
from consuming time allocated to the rotational IVP.

Weak-14 dispatch 6 completed in 612.95 s, with 605.01 s in the
interior and the recovered-root mismatch
(-1.53e-17+5.90e-18 i). The accepted step at r/R=0.01005
coincides with the unoptimised reference step, at 108 s versus 209 s.
The tangent returns c_+2=-1.0804722272531581-0.0002588954737012 i,
M/R=0.05328457790518990 and Newtonian gap 0.07866172068047733.
This is the first point of the decreasing-gap check.

Weak-root-13 certified M omega=0.0006200128423165330
+1.841440770655280e-10 i (residual 2.23e-18 in magnitude). Its
first tangent dispatch printed `ndstf` exactly at the first radius
1.2422131587e-5, before an accepted step. Candidates are the centre
regular solution's differential stiffness and cancellation in the
matrix evaluated at the integrator's 34-digit radii. The centre
seed already shows loss of twelve digits in the pressure amplitude.
Use a short solve to twice the starting radius, with the same IVP
and tolerances, using 12 guard digits in the coefficient evaluation.
An accepted march would distinguish arithmetic from the suggested
physical stiffness. Budget 1200 s, estimated under 60 s, below 1.5 GiB.

The guarded short probe reached exactly 2r_start in 12.13 s and
reproduced the initial scaled rate 5.80650e-8. The full-length solve
with identical guarded centre data still stopped at r_start. The
earlier probe also shortened the integration domain and therefore
changed the automatic startup step. The next discriminator keeps the
full domain and original matrix precision, sets the first step to
r_start/100, and observes whether integration reaches 2r_start.
It has the same WorkingPrecision, goals, centre and surface cuts.

The full-domain startup probe reached 2r_start with an initial step
of r_start/100 and the original matrix evaluation precision. The
limiting choice was the inherited automatic startup of the held IVP
at `egal_fullgr_reference1d.wl:161–164`, as released by `tangentInterior`.
Set the measured startup override for weak-13 and weak-12, with
the optional guard serving only to reproduce the earlier discriminator.

Weak-13 dispatch 3 reached the surface in 702.10 s and passed the
simple-root guard. It gave c_+2=-1.0108109594836304-1.5020498441e-6 i,
M/R=0.00634129159891127 and Newtonian gap 0.00900002699013273,
below 0.07866172068047733 at the previous density.

Weak-root-12 certified M omega=0.00002016268639104986
+2.054425746118777e-14 i, with absolute residual 2.11e-16.

### C2 result

| e_c, g/cm^3 | M/R | c_+2 | Absolute gap from c_Newtonian |
| ---: | ---: | ---: | ---: |
| 2e14 | 0.05328457790519 | -1.08047222725316 - 2.588954737012e-4 i | 0.07866172068048 |
| 2e13 | 0.00634129159891 | -1.01081095948363 - 1.502049844066e-6 i | 0.00900002699013 |
| 2e12 | 0.00064633688132 | -1.00272696059226 - 5.109567963951e-9 i | 0.00091602797344 |

`weak-report` prints `C2=PASS` in `weak-field.log:924–927`.
The three absolute complex gaps decreased at each density, and
0.00091602797344 <= 5M/R = 0.00323168440659 at the final density.
The one-rerun failure branch was unused.

The numerical determinant is the inside minus outside logarithmic
derivative of the fixed (Z,dZ/dr-star) coordinates. The inside solution
combines two regular centre columns to enforce X=0. Its two tangents
include the derivative of that combination and of the regular centre
data. The outside uses the same Schwarzschild asymptotic recurrence as
reference1d, continued inward along a complex ray. Its Riccati source
keeps all entries of the verified first-order vacuum matrix. At the
far endpoint the base seed is the held order-40 series. Its tangent
boundary errors enter the homogeneous impedance transport, which is
exponentially suppressed inward. Both t=0 and the far endpoint must
lie in the recorded interpolation domain. The fine/base tests also
change the far distance, step cap and stellar endpoint cuts.

C3 route before dispatch (cap 1200 s, peak estimate 1.5 GiB). Reuse
the held horizon polynomial in `egal_fullgr_reference1d.wl:95–103`
for the Schwarzschild impedance, then solve its forced Laurent
recurrence for the spin tangent. Integrate to r/M=3.5 and match to
the same outgoing contour as the star. Compare against the held Kerr
continued fractions at chi=+/-1e-5 for their m=-2. Their exp(-i omega t)
maps to ours by conjugation of omega and reversal of m. This gives
d(M omega)/d chi for our m=+2 at fixed M. A conditional skip requires a
time cap or lack of a usable held body, and any numerical discrepancy
is reported with the mismatch and the 1e-4 bar.

External held inputs (SHA-256 from `shasum -a 256`):

- `egal_bh_leaver.wl` b5c4eb43fc5b171ac7aefbc25c0cd431f1457fcfc5de2d5e667513d1f85b8b2b
- `egal_otpsi_chandrasekhar_20261027.wls` 4eefc11018c00a4de8a45f191e22e7b538601c8c3f6121e58ef5fb93c114dc73

Numerical reuse search:

```sh
rg -n -i 'Newtonian (f.mode|polytrope|eigen)|ledoux|lane.emden|lagrangian pressure|surface displacement|inertia' wolfram /Users/horay/ptmp/Celephais/wolfram -g '*.wl' -g '*.wls'
rg -n 'starBackground|centreExpression|interior\[|exterior\[|horizonLog|outgoingData|solveRoot|kerrSolve' wolfram/egal_fullgr_reference1d.wl /Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl
```

| Added body | Nearest held body and the additional operation |
| --- | --- |
| `newtonianMode` | `egal_fullgr_reference1d.wl:146–170` shoots the relativistic DL IVP. The independent Euler–Poisson solve and Ledoux integral use different equations and boundary conditions. |
| `numericImports` | `egal_fullgr_reference1d.wl:19–36` selects held assignments. This calls that selector for the numerical dependencies and parameterises the held TOV input and DL IVP. |
| `draggingBackground` | `egal_fullgr_reference1d.wl:117–129` gives the spherical TOV profile. This integrates the verified Hartle equation on that profile and normalises it at the vacuum junction. |
| `masterMap` | `egal_fullgr_reference1d.wl:166–169` maps a surface combination to an impedance. This exposes the underlying linear two-component map for both the symbolic vacuum matrix and the numerical jets. |
| `stellarMatrices`, `tangentInterior` | `egal_fullgr_reference1d.wl:131–165` gives the static matrix and DL integration. This extracts and evolves the two directional derivatives, reusing the held IVP and centre data. |
| `riccatiRates`, `tangentExterior` | `egal_fullgr_reference1d.wl:70–84` integrates the Zerilli solution from the complex contour. This evolves its inward-stable log derivative and both forced tangents, importing the held far polynomial and recurrence. |
| `frequencyMatch`, `runCoefficient` | `egal_fullgr_reference1d.wl:172–188` evaluates and roots the spherical match. This assembles its three jets to measure the implicit root derivative, calling the held spherical root solver where there is no stored root. |
| `blackHoleAnchor` | `egal_fullgr_reference1d.wl:95–103` supplies the Schwarzschild horizon series and Celephais `egal_bh_leaver.wl:179–188` supplies the Kerr root solve. Their roles here are horizon seed and independent frequency benchmark. The new part is the forced horizon tangent and its match to the same outgoing impedance. |
