# Full-GR gauge: known answer, mutation and completion — 2026-11-15

Continuation of [G1](fullgr_gauge.md) and [G2/G3](fullgr_gauge_2.md).

## G4 — spherical l>=2 known answer: PASS

At zero rotation and nonzero omega, s=gamma omega!=0 and the existing IL
inverse is regular away from H,K=0. For each permitted |m|<=l, l>=2, the
standard harmonic split has seven polar metric fields and three axial;
V is polar. The four Lorenz/residual vector components split3 polar+1 axial.
Imposing C=0 removes two radial integration constants per constraint field;
quotienting L_1(z)=0 removes two more per gauge field, at an ordinary local
point. This is the count of the same constrained system, not15 independent
second-order bulk equations.

| Sector | Calculation | Physical radial order |
|---|---|---:|
| polar interior | 2(7+1)-2(3)-2(3) |4|
| axial interior | 2(3)-2(1)-2(1) |2|
| polar exterior | 2(7)-2(3)-2(3) |2|
| total interior | 2(11)-2(4)-2(4) |6|

All four integer residuals against the stated known answers are exactly0.
Polar4 and axial2 match `m0_general_omega_boundary.md:66–73`; that existing
record gives two regular polar centre amplitudes, one surface and one
outgoing condition, and one regular axial centre amplitude with one outgoing
condition. These are cited known answers, not new lane-G boundary derivations.
The actual spherical field reductions already checked in
`m0_general_omega_limits.md` are reused, rather than rebuilt.

At nonzero omega the independent spherical axial fluid vorticity is absent,
as the cited record states; this is why no axial V/fluid unknown is added.
At omega=0 the contract's elimination can be singular and stationary
vorticity/relabeling degeneracies return; this G4 check makes no assertion
about that exceptional limit. l=0,1 are outside this registered check.
Falsifier: a local quotient count different from polar4/axial2 after G1–G3
passed. Checked, absent; the known-answer STOP is not triggered. Counting
does not establish regular boundary solvability or a global mode spectrum.
