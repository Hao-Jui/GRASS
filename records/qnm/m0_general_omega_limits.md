# Spherical and zero-frequency limits

Continuation of [the formulation](m0_general_omega.md), 2026-11-15.
Step 1 landed as `2937082`; no production functions added.

## 2. Spherical known answers

Set Omega=w=0. Use areal R, metric `-e^(2nu)dt2+e^(2lambda)dR2+R2 dOmega2`,
f=exp(-2lambda)=1-2m/R. The sourced pullback is
`dR/dr=R sqrt(f)/r`, `nuF=nu(R)`, `psiF=log(R sin(theta))`,
`alphaF=log(R/r)`. The script executes the existing jet/chain body at
`wolfram/egal_six_field.wl:97--105`; staged background curvature is reused.
The equations compared are the physical Q_ab=0 before Lorenz reduction.
Regge--Wheeler and areal radial gauges are comparison representatives;
they are not asserted to obey C_b=0. To reach Lorenz solve the forced vector
equation `Box z_b+R_b^a z_a=-C_b`; physical equivalence is modulo the
corresponding diffeomorphism. At a residual vector resonance keep C=0 explicitly
and quotient the gauge kernel; invertibility of that forced boundary problem
at every exceptional complex frequency is not proved here.

Radial displacement xi=exp(nu) zeta/R2. The tr and rr Einstein rows give

    delta lambda=-(nu'+lambda')xi
    delta nu'=(2nu'+1/R)delta lambda+4pi R exp(2lambda)delta p
    Delta p=-Gamma p exp(nu)zeta'/R2
    delta p=Delta p-p'xi
    delta e=-(e+p)exp(nu)zeta'/R2-e'xi

Here Gamma p=(e+p)c_s^2; a separate Gamma1 replaces this factor only, retaining
the primitive Euler form. The radial Euler row is
`(e+p)[s2 exp(2lambda-2nu)xi+delta nu']+(delta e+delta p)nu'+delta p'=0`.
Substitution gives exactly the Chandrasekhar 1964 equation

    (P zeta')'+(Q+omega2 W)zeta=0
    P=Gamma p exp(lambda+3nu)/R2
    Q=exp(lambda+3nu)/R2 [(p')2/(e+p)-4p'/R-8pi exp(2lambda)p(e+p)]
    W=(e+p)exp(3lambda+nu)/R2

The script checks the tr row, rr row and the full difference between primitive
Euler and this equation, each exactly zero. This includes the metric response;
it is not a Cowling check. Source: [Chandrasekhar (1964), ApJ 140, 417](https://adsabs.harvard.edu/pdf/1964ApJ...140..417C),
Eq.59, with nu/lambda here half the source's metric logarithms.
Regular centre zeta=O(R3); surface Delta p=0. Exterior l=0 has no radiation;
the nonzero-frequency Einstein constraints give delta M=0, with lapse gauge
fixed at infinity. This is a second-order radial problem: one regular centre
amplitude, one surface condition, one overall normalization.
On the radial self-adjoint domain, inner product
`<a,b>=integral_0^Rstar W a* b dR`; Green boundary form
`[P(a* b'-a*' b)]_0^Rstar` vanishes for the regular/material boundary conditions.
This limited self-adjoint result does not extend to outgoing nonspherical QNMs.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl radial`.
Key output `RADIAL_TR_CONSTRAINT=0`, `RADIAL_RR_CONSTRAINT=0`,
`CHANDRASEKHAR_1964=0`, `RADIAL=PASS`; exit 0, PID 36427.
4.05 s wall, 0.10 s wrapper CPU, sampled peak tree RSS 218 MiB;
time(1) reports 93814784 B for the launcher, not the whole kernel tree.
0 swaps. No operator equation was changed to obtain the pass.

Harness diagnoses before that result:
1. Pullback import exit 2, radialDerivative count=0. Candidates: missing body
   versus SetDelayed not matched by a Set-only importer. Source :101 uses
   `radialDerivative[expression_]:=...`; importer now accepts the exact held
   SetDelayed lhs. PID 34961, 2.02 s wall, 93896704 B launcher RSS, 0 swaps.
2. First evaluated tr test contained all qField amplitudes: alternatives were
   an operator defect versus incomplete field substitution. Inspection at
   `wolfram/egal_m0_general_omega.wl:73` found the pure function used i, not #.
   That left the arbitrary ten-field tensor intact. Fix only this harness map
   and require no unmapped qField before comparison. Failed PID 35097,
   170.05 s wall, sampled peak tree 446 MiB, 93880320 B launcher RSS, 0 swaps.
   The radial known-answer STOP was not triggered: the failed expression had
   not substituted a radial perturbation. Corrected first evaluated radial
   identity above passes; no algebra/sign adjustment.

The generic-rotation sign mutation was already executed once with the fluid
identity in step 1; its nonzero counterterm is recorded there. Do not repeat it.

For generic integer l>=2, use the standard Detweiler--Lindblom polar variables
H1,K,W,X, with H0,V algebraic. With Y=Y_l0, the comparison convention is

    k_tt=-exp(2nu) R^l H0 Y, k_tR=-s R^(l+1) H1 Y,
    k_RR=-exp(2lambda) R^l H0 Y,
    k_AB=-R^(l+2) K Y diag(1,sin^2 theta),
    xi^R=sqrt(f) R^(l-1) W Y, xi^theta=-R^(l-2) V d_theta Y,
    Delta p=-exp(-nu) R^l X Y, delta e=delta p/c_s^2.

The four first-order rows and both algebraic definitions are written explicitly
in the script's `polar` section. They are the equations of
[Detweiler & Lindblom (1985)](https://adsabs.harvard.edu/pdf/1985ApJ...292...12D),
in the conventions reproduced in [Wu & Leung (2007), Eqs.11--18](https://citeseerx.ist.psu.edu/document?doi=53b97a06d05b73b641d36d51996ff482cb653af6&repid=rep1&type=pdf),
with source metric logarithms twice nu,lambda here, and omega^2=-s^2.
The test substitutes those generic symbolic equations into ALL ten Q_ab,
baryon conservation and both canonical Euler rows: thirteen exact zeros.
Spherical parity symmetry removes the axial angular Euler row from this
polar block; it was not discarded in the rotating operator.
The comparison eliminates V using 1/s^2 and divides by e+p,c_s^2 strictly in
the open fluid, s!=0. These are conventional known-answer coordinates only;
none is used to define the retained operator or its zero-frequency limit.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl polar`.
`POLAR_EINSTEIN_1=0` through `_10=0`, `POLAR_BARYON=0`,
`POLAR_EULER_R=0`, `POLAR_EULER_THETA=0`, `EXACT_IDENTITIES=13`, exit 0.
PID 36979; 463.68 s wall, sampled peak tree RSS 1438 MiB, 0 swaps.
time(1) wrapper CPU 7.52 s excludes the kernel (ps measured 6:49.11 CPU at
6:46 elapsed); this is not a parallel-performance experiment.

The l>=2 axial block has delta j=0 at nonzero s. Let
S_phi=-sin(theta) d_theta Y, a=exp(nu)sqrt(f), d/dr_*=a d/dR.
A representative with no 1/s is

    k_tphi=a (R Z)' S_phi, k_Rphi=s R Z S_phi/a,
    delta u_phi=0, delta n=delta h=0,
    d_*^2 Z-(s^2+Vax)Z=0,
    Vax=exp(2nu)[l(l+1)/R^2-6m/R^3+4pi(e-p)].

The usual master is s times Z; this representative is for nonzero s, not a
parametrisation of every stationary axial current. Delta T_ab=p k_ab for it.
All ten Q_ab vanish exactly under the displayed master equation and TOV.
This is the stellar Regge--Wheeler potential; see the original perturbation
calculation cited and reproduced by [Andersson (1998)](https://citeseerx.ist.psu.edu/document?doi=b630bf20d52fef4353adc9d1d4fdd73979ff0ad7&repid=rep1&type=pdf).
Regular centre Z=O(R^(l+1)); at the smooth surface match Z,d_*Z to vacuum;
impose outgoing infinity. No fluid pressure condition is added in this block.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl axial`.
`AXIAL_EINSTEIN_1=0` through `_10=0`, `EXACT_IDENTITIES=10`, exit 0.
PID 40659; 20.26 s wall, 0.35 s wrapper CPU, sampled peak tree RSS 404 MiB,
0 swaps. The l=0 and exceptional l=1 physical counts are in the boundary
continuation; no spurious spin-two l=1 outgoing mode is admitted.

Step-2 falsifiers (checked): nonzero radial operator difference, a generic-l
Einstein/fluid residual, or vanishing rotating sign-mutation counterterm.
None occurred. The script also contains the queued step-3 coefficient test;
its result is not inferred from the spherical checks.
