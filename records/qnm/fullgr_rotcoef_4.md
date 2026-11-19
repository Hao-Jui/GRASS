# Full-GR rotation coefficient, target star

Continuation of [the Kerr exterior anchor](fullgr_rotcoef_3.md).

The first-order derivative is evaluated at the spherical f-mode of
the specified e_c=2e15 g/cm^3 star. The held f-mode root for each
precision setting is in `fullgr_reference1d_evidence/roots.tsv:3–6`.
Every result includes a numerical simple-root guard at that frequency.

| C4 setting | Contour angles | WP / goal | Centre and surface cuts / R | Far span × abs(M omega) | Maximum step fraction |
| --- | --- | --- | --- | ---: | ---: |
| Base | pi/4, pi/3 | 34 / 14 | 1e-6 | 42 | 1/350 |
| Fine | pi/4, pi/3 | 40 / 17 | 1e-7 | 48 | 1/500 |

The ray descends at the listed angle for the outgoing condition.
The stellar IVP is independent of angle. Within each setting its
inputs are identical, and the interior checkpoint key and separate
exterior integrations implement that comparison. The plus and minus
calculations each begin with their own projected rows and fresh
interior integrations. All sections cap at 1200 s with an estimated
peak below 1.5 GiB. Only numerical settings vary.

Under phi -> -phi the fixed time and outgoing condition stay the
same, and m and Omega both change sign. Therefore
omega(m,Omega)=omega(-m,-Omega) on this branch and c_-2=-c_+2.
The C4 report measures this defect with the independently computed
coefficients and compares it to 1e-8. The contour and setting metric is the maximum pairwise
absolute coefficient difference divided by the fine-b coefficient's
magnitude, separately for each m, with a 1e-6 bar.

C5 uses the fine-b settings for m=+2. The no-drag mutation sets all
frame-dragging jets and the exterior spin matrix to zero and retains
the fluid rotation. The incoming mutation uses the conjugate held
spherical root and the ascending ray, and integrates its own vacuum
impedance. Estimate below 1.5 GiB per dispatch and cap each at 1200 s.
Each absolute coefficient difference must exceed 100 times the
measured absolute fine/base and contour spread for m=+2.

The incoming condition changes the vacuum IVP. Its interior data
can come from the conjugate outgoing checkpoint when the reduced
interior rates and centre data have real coefficients and only
integer powers of the frequency. Check that form before reuse. With
that check and identical checkpoint inputs, conjugation gives the
same stellar solution and both spectral derivatives at the conjugate
frequency. A missing proof or unmatched checkpoint uses the already
planned independent stellar IVP. This saves one full stellar solve
while retaining an independent incoming vacuum calculation.

## C4 result

All eight matches passed the simple-root guard. The fine-b star has
M_code=0.065359763715080035 and R_code=0.326033798053731195. Its held
spherical omega_code is 1.661446775+8.193416327e-4 i.

| Setting | c_+2 | c_-2 |
| --- | --- | --- |
| Base, pi/4 | -1.351681184266646081 - 0.003701513243510886 i | +1.351681184266646081 + 0.003701513243510886 i |
| Base, pi/3 | -1.351681184266646089 - 0.003701513243510889 i | +1.351681184266646089 + 0.003701513243510889 i |
| Fine, pi/4 | -1.351680176661989078 - 0.003701516313371165 i | +1.351680176661989078 + 0.003701516313371165 i |
| Fine, pi/3 | -1.351680176661989078 - 0.003701516313371165 i | +1.351680176661989078 + 0.003701516313371165 i |

Fine-b splitting S=-2.703360353323978156. Both values of C_eff are
0.324159911669005461-0.001850758156685583 i. The relative spread
for each m is 7.454467209e-7, with absolute spread 1.007609333e-6.
The component spreads are 1.007604657e-6 real and 3.069860280e-9
imaginary. The base-to-fine change dominates both. The relative
mirror defect is zero at the computed precision across all four
comparisons, within the 1e-8 bar. The displayed working values
include guard digits. Numerical variation establishes about six
significant digits in the components of c and the splitting.
See [c4.log:414–417](fullgr_rotcoef_evidence/c4.log#L414).

| Section | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| C4-plus-base_a | 60445 | 0 | 284.99 | 226 | 93831168 |
| C4-plus-base_b | 64749 | 0 | 6.07 | 193 | 193527808 |
| C4-plus-fine_a | 64860 | 0 | 914.15 | 232 | 232931328 |
| C4-plus-fine_b | 85428 | 0 | 12.14 | 199 | 93945856 |
| C4-minus-base_a | 85492 | 0 | 307.44 | 134 | 93962240 |
| C4-minus-base_b | 88297 | 0 | 6.06 | 192 | 93896704 |
| C4-minus-fine_a | 88818 | 0 | 895.14 | 234 | 93913088 |
| C4-minus-fine_b | 95226 | 0 | 10.11 | 202 | 203472896 |
| C4-report | 95294 | 0 | 2.02 | 0 sampled | 93798400 |
