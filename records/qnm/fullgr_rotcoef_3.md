# Full-GR rotation coefficient, exterior anchor

Continuation of [the numerical reference and weak-field check](fullgr_rotcoef_2.md).

C3 dispatch 1 returned `C3_LEAVER_ZERO=UNREACHABLE` before the
horizon or exterior calculation. Candidates are a failed held
import or a numerical refusal inside the held Kerr root solver.
Print the exact held seed and the independent continued-fraction
residuals at that seed, and expose any message suppressed by the held
solver's Quiet wrapper. Retain Check, the equations and their settings.
The C3 budget covers all attempts combined.

The diagnostic recovered both held fraction values and printed
`FindRoot::jsing`. With radial depth 256 and a 128-digit input the radial
residual near the seed retained about 19 digits, while the angular
residual at the seed was exact zero. The normal held high-depth driver
sets precision through `leaverWorkingDigits[depth_]`
(`egal_bh_leaver.wl:71,281`), whereas the failing adapter fixed 128.
Use the held driver precision for the depth-256 benchmark and retain
the original stopping goals and finite-difference spin step.

The horizon and complex-contour integrations passed their domain checks.
At M omega=0.373671684418041836+0.0889623156889356983 i, the determinant
mismatch had magnitude 3.34e-22. The derivative is with respect to
chi=J/M^2, at fixed mass and m=+2 in the stellar convention.

| C3 method | d(M omega)/d chi |
| --- | --- |
| Hartle tangent, ingoing horizon and outgoing contour | -0.125766159016604221 + 0.001995869707258794 i |
| Held Kerr continued fractions, centered step 1e-5 | -0.125766159021406855 + 0.001995869707699735 i |

Relative difference 3.83428e-11 against the 1e-4 bar. `C3=PASS`
at [c3.log:61–63](fullgr_rotcoef_evidence/c3.log#L61). This anchors
the vacuum frame-dragging matrix, the radiation sign, and the mass
and spin normalisations against the independent Kerr frequency.

| Section / attempt | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| C3 1, held-root refusal | 57054 | 0 | 2.02 | 0 sampled | 93782016 |
| C3-leaver-diagnostic | 57434 | 0 | 2.02 | 0 sampled | 189743104 |
| C3 2, completed | 57818 | 0 | 12.12 | 195 | 93814784 |
