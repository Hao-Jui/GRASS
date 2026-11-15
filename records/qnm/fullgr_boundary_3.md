# Axis, centre, radiation and matching — 2026-11-15

Continuation of `fullgr_boundary.md` and `_2.md`.

## B3 — general m regularity

The m=0 result is `m0_general_omega_boundary.md:44-64`, cited as input.
For general integer m use regular Cartesian X=rho cos(phi), Y=rho sin(phi),
Z=z, and e_+=dX+i dY, e_-=dX-i dY. (Here rho is cylindrical distance, not
energy density.) Each cylindrical amplitude multiplies exp(i m phi).
`e_±=exp(±i phi)(d rho±i rho d phi)`.
For a covariant tensor coefficient of coframe spin s, the Cartesian angular
weight is m-s. Cartesian smoothness gives exactly the local Taylor form
`C_s=rho^|m-s| f_s(rho²,z)`, with f_s smooth. This means its Taylor jets;
smooth functions flat on the axis are included. Analyticity is unnecessary.

The complete ten-component parametrisation is:

| Components/combinations | s | Order times smooth f(rho²,z) |
|---|---:|---|
| h_tt,h_tz,h_zz |0|rho^|m|, each independent |
| (h_t rho-i h_t phi/rho)/2, (h_z rho-i h_z phi/rho)/2 |+1|rho^|m-1|, each |
| (h_t rho+i h_t phi/rho)/2, (h_z rho+i h_z phi/rho)/2 |-1|rho^|m+1|, each |
| (h_rho rho-h_phi phi/rho²-2i h_rho phi/rho)/4 |+2|rho^|m-2| |
| (h_rho rho+h_phi phi/rho²)/4 |0|rho^|m| |
| (h_rho rho-h_phi phi/rho²+2i h_rho phi/rho)/4 |-2|rho^|m+2| |
| V=dV |0|rho^|m| |

The scalar/spin-one/spin-two helicities are denoted C0, C_±, C_±±.
For a vector pair, `h_a rho=C_++C_-`, `h_a phi=i rho(C_+-C_-)`.
For the transverse tensor,
`h_rho rho=C_+++2C0+C_--`,
`h_phi phi=rho²(-C_+++2C0-C_--)`,
`h_rho phi=i rho(C_++-C_--)`.
These relations, not merely separate powers, enforce coordinate smoothness.
They cover all ten components; no circular-metric truncation is imposed.

In terms of q=|m|, individual cylindrical component lower bounds are
`h_tt,h_tz,h_zz,V=O(rho^q)`;
`h_t rho,h_z rho=O(rho^|q-1|)`;
`h_t phi,h_z phi=O(rho^(1+|q-1|))`;
`h_rho rho=O(rho^min(q,|q-2|))`;
`h_phi phi=O(rho^(2+min(q,|q-2|)))`;
`h_rho phi=O(rho^(1+|q-2|))`.
Cancellations may raise these powers; the helicity parametrisation supplies
the required correlations. For m=0 it reduces exactly to the cited table,
including h_rho phi=O(rho³) and elementary flatness. For m=1 a smooth
spin-one amplitude may be nonzero on the axis; for m=2 a smooth spin-two
amplitude may be nonzero. Requiring all components to vanish like rho^|m|
would incorrectly discard these tensors.

Signed-rho parity of C_s is (-1)^(m-s); every subsequent radial Taylor
power rises by2. Coordinate phi indices add the explicit rho factors above.
There is no automatic z->-z/equatorial symmetry. At the centre require the
same f_s smooth also at z=0: Cartesian monomials are
`(X+i sign(m-s)Y)^|m-s| (X²+Y²)^a Z^b`, a,b>=0.
Their total degree is |m-s|+2a+b, and z parity (-1)^b. This supplies the
regular solid-harmonic branches and excludes negative powers/point sources.
In spherical coordinates use the ordinary covariant Cartesian Jacobian;
each theta/phi covariant index contributes its Jacobian factor R (and the
phi factor sin theta). No independent componentwise Neumann condition is
inferred at the Cartesian vertex.

There are ten free smooth metric coefficient functions (3+4+3), plus one
for V: eleven before field equations or gauge. These are functions, not
eleven constants or eleven physical boundary data. Lorenz/Einstein relations
and residual-gauge removal are **ASSUMED (lane G/E)** and not counted here.
A count proves neither solvability nor ellipticity.

B3 falsifiers checked: failure of coframe transformation, inverse component
map, angular generator eigenvalue, integer parity, or m=0 table reduction.
Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B3`.
PID61363 exit0, `BOUNDARY_IDENTITIES=11 ... PASS`, every scalar/vector
residual0. Wall2.02s, CPU0.07s, launcher RSS93945856B, watchdog0MiB (short
sample miss), swaps0; preflight swap2578.25MiB. No new function added.

## B5 plan refinement before implementation

Search `rg -n 'Riemann|riemann|extrinsic|secondFundamental|inducedMetric|gaussian' wolfram src records -g '*.wl' -g '*.wls' -g '*.cpp' -g '*.f90' -g '*.md' -m 5`
found no existing extrinsic-curvature variation body. Reuse the connection
and variation assignments `egal_six_field.wl:188-194` on Gaussian-normal
metric jets once, at a single arbitrary surface point. This is needed to
check the displaced matching signs, a decision not settled by a count or
the cited matching principle. It replaces the initial expectation that no
connection evaluation would be needed; no new geometry engine, function,
cache, or Einstein component is introduced. Estimate remains <=1.5GiB;
4GiB watchdog and time -l retained. h has all ten independent components.

## B5 — matching on the displaced timelike surface

No surface layer: the induced metric j_ij and extrinsic curvature K_ij
agree across the actual surface. Use the same inward normal as B2 and the
jump convention [X]=X_out-X_in, with common orientation on both sides.
In a Gaussian-normal collar, `ds²=dx²+j_ij dx^i dx^j`,
`K_ij=(1/2)partial_x j_ij`. D_i below is the surface covariant derivative.
The normal displacement is `zeta=xi_n=-V0/g` from B2, whose derivative form
contains `Q^{nb}(D_b V-F_b)/s`. No F term is dropped to obtain this value.
There is no additional unknown normal shape on the regular branch.

With a common tangential identification tau, the geometric first variations
at the displaced surface are
`delta j^Sigma_ij=h_ij+2zeta K_ij+L_tau j_ij`,
`delta K^Sigma_ij=delta K_ij+zeta partial_n K_ij-D_i D_j zeta+L_tau K_ij`,
where in the Gaussian-normal representative
`delta K_ij=(partial_n h_ij-D_i h_nj-D_j h_ni-h_nn K_ij)/2`.
The formulas' normal shape terms and fixed-surface metric variation were
checked from the existing connection body at an arbitrary intrinsic inertial
surface point with arbitrary symmetric K,K' and all ten h jets. Tensorial
surface D_i restores the general intrinsic coordinates. Identifying this
representative, tau and the two coordinate sides with the baseline Lorenz
fields, or specifying jumps of h_nn,h_ni: **ASSUMED (lane G)**. No spacetime
gauge transformation law or residual-gauge choice is derived here.

Background [j]=[K]=0 cancels the common tangential and Hessian terms. The
six induced and six extrinsic matching relations are algebraically
`[h_ij]=0`,
`[delta K_ij]=-zeta[partial_n K_ij]=(V0/g)[partial_n K_ij]`.
These are matched interior/exterior traces, not24 independently prescribed
boundary functions; constraints and gauge relate them. In particular
`[partial_n h_ij-D_i h_nj-D_j h_ni-h_nn K_ij]
 =2(V0/g)[partial_n K_ij]`.
The right-hand side is fixed by B2 and background data. Setting zeta=0
without justification would miss this term when the background derivative
jumps; its exact omitted counterterm is `zeta[partial_n K_ij]`.

For the present smooth zero-density surface, the derivative jump also
vanishes: Gauss and [j]=[K]=0 give identical fully tangential background
Riemann traces, and the background GR Einstein equation with rho,p->0
gives [Ricci_ij]=0. Their contraction gives [R_ninj]=0. The checked Riccati
identity is `partial_n K_ij=K_i^k K_kj-R_ninj`; hence [partial_n K_ij]=0.
Thus **[h_ij]=[delta K_ij]=0** in this case, although zeta remains nonzero
and determines where the material surface is. No raw jump of all ten h
components or all ten normal derivatives follows from these invariant
conditions. If lane G chooses a common representative with continuous
h_nn,h_ni, then [partial_n h_ij]=0 follows; that coordinate choice remains
**ASSUMED (lane G)**. No density-jump interface extension is claimed.
For 0<N<1 the allowed integrable perturbation of density/curvature does not
create a delta-function surface layer or invalidate these finite first-jet
matching limits.

Falsifiers checked: failure of graph-normal normalisation/orthogonality,
wrong sign of either shape term, failure of Riccati, or nonzero B2-substituted
matching residual. Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B5`.
PID66941 exit0, `BOUNDARY_IDENTITIES=6 ... PASS`, all3x3/vector/scalar
differences0. Wall4.06s, CPU0.11s (wrapper accounting), launcher RSS93863936B,
watchdog **204MiB** sampled process-tree peak, swaps0. Pre/post swap2578.25MiB.
No physical STOP occurred. No new function or cache added.

## B4 — outgoing infinity, general m and first dragging contribution

Cite `m0_general_omega_boundary.md:116-146` and `_exterior.md:7-60`.
Their frequency is omega_there=-omega_here. In this contract,
`bar h_ab=exp[-i omega R_*+i m phi] A_ab(theta)/R+O(R^-2 exp[-i omega R_*])`
in asymptotic Cartesian components, with `R_*=R+2M log(R/R0)+O(R^-1)`.
The leading radiation row is `(D_R*+i omega)(R bar h_ab)=o(1)` after factoring
the outgoing phase. Ten outgoing amplitudes, four leading Lorenz relations,
four residual-gauge amplitudes leave **two physical polarisations**. The
Lorenz/residual-gauge validity at general m is **ASSUMED (lane G)**; the
leading count is the already settled asymptotically flat count, not a proof
of global constraint propagation or unique boundary closure.

The new m changes the angular amplitude/regularity, not the leading radial
wave number. Spin-two harmonics start at ell>=max(2,|m|); there is no radiative
ell=0 or1 channel for any m. Angular derivatives first enter the radial master
at R^-2. In a spherical channel the cited far expansion changes sign to
`Zout=e^-i omega R_*[1-i ell(ell+1)/(2omega R)+O(R^-2)]`.
At fixed ell its first centrifugal coefficient has no extra m dependence.
For a rotating star the subleading angular equations couple channels with
the same m; no separated Kerr exterior is assumed.

The first universal dragging *principal* term is checked explicitly.
With f=1-2M/R and alpha=2J/R³+O(R^-4), the asymptotic t,phi block is
`-f dt²+R² sin²theta(dphi-alpha dt)²` to this order. Its inverse gives
`g^tphi=-alpha/f`. Fourier differentiation produces
`(omega+m alpha)²=omega²+4J m omega/R³+O(R^-4,J²/R^6)`
in the radial equation written in R_*. This is an exact block inversion
and expansion; it does not assert a Kerr quadrupole relation.
For the orbital/eikonal part alone,
`k_R=-(omega+m alpha)/f`, and the first J-dependent radial phase is
`-omega R_*+J m/R²+O(JM/R³)`.
Equivalently the universal principal term contributes `+i J m/R²` to the
outgoing amplitude expansion. It vanishes for m=0, while J-dependent tensor
connection transport can still enter at order J omega/R³ and curvature at
J/R⁴. Those full tensor subleading coefficients are **ASSUMED (lane E/G)**,
not replaced here by the scalar/eikonal contribution. This first J effect
cannot alter the leading outgoing sign or the two-polarisation count.
No complete subleading tensor expansion or finite-radius outgoing map is
claimed by the principal-term check.

For damping with this time convention Im omega>0; the outgoing radial factor
grows on the real R axis. Define it by continuation from Im omega<0, where
the radial outgoing resolvent decays, or a compatible complex contour. A
decaying Dirichlet value at real infinity is not the damped QNM condition.
All inverse-frequency far expansions remain nonuniform as omega->0.
The existing bounded-zero-frequency-transfer hypothesis remains conditional;
under it the first permitted spin-two channel has anti-Hermitian response
O(omega^(2ell_min+1)), ell_min=max(2,|m|). This is O(omega^5) for |m|<=2;
the general-l result is already in the cited record. Zero-frequency rotating
transfer boundedness and tail/mixing coefficients are **UNVERIFIED**.
Reopen only when an exact exterior map is needed or a static/gauge pole is
encountered; another local asymptotic calculation would not decide it.

Falsifiers checked: reversed principal dragging sign, earlier J phase term,
wrong time-convention far coefficient, or failure of the outgoing leading
Robin row. Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B4`.
PID63443 exit0, `BOUNDARY_IDENTITIES=8 ... PASS`, including2x2 inverse
residual0; wall2.02s, CPU0.07s, launcher RSS93798400B, watchdog0MiB (short
sample miss), swaps0; preflight swap2578.25MiB. No new function added.
