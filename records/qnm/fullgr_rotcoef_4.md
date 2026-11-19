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

## C5 radiation and frame-dragging mutations

The incoming run verifies the real form of the reduced stellar rates
and centre data and uses `interior-2-fine.wl` with the matched inputs
and conjugated columns. The incoming contour passes the simple-root
guard and returns c_+2=-1.351680176661989078+0.003701516313371165 i.
See [c5.log:15–24](fullgr_rotcoef_evidence/c5.log#L15).

With fluid rotation retained and dragging set to zero, the fresh
stellar and exterior integrations pass the simple-root guard and
give c_+2=-1.290278353997438179-0.003601755172319941 i.
The absolute shifts are 0.06140190371 without dragging and
0.007403032627 with incoming radiation. Both exceed the C5 bar
0.0001007609333, which is 100 times the C4 absolute spread.
See [c5.log:44–105](fullgr_rotcoef_evidence/c5.log#L44).

| Section | Owned PID | Exit | Wall s | Peak tree MiB | time(1) max RSS B |
| --- | ---: | ---: | ---: | ---: | ---: |
| C5-incoming | 97710 | 0 | 10.10 | 202 | 203407360 |
| C5-no-drag | 97768 | 0 | 654.43 | 301 | 93863936 |
| C5-report | 3401 | 0 | 2.02 | 0 sampled | 93913088 |

## C6 comparison

| Reference | Re(omega(+2) - omega(-2))/Omega_e |
| --- | --- |
| Full-GR first-order limit, fine-b | -2.703360353323978156 |
| Stage 4, axis ratios 0.998–0.96 | -2.7038, -2.7044, -2.7053, -2.7073, -2.7111 |
| Cowling-type, two consistent weights | -2.366, -2.374 |

Sources are [stage 4, lines 28–29](fullgr_qnm_lane4_2.md#L28) and
[HANDOFF, lines 155–160](../../HANDOFF.md#L155). Higher-order rotation
and a stage-4 solver verdict are outside this reference's checks.

The retained evidence contains 10 files totalling 185,362 bytes.
Removed 29 scratch checkpoints and script snapshots totalling
325,656 bytes after recording the results. The largest observed
process-tree RSS was 930 MiB in C1. The final Wolfram process check
showed only the owner's kernel, PID 2582.
