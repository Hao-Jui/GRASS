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
