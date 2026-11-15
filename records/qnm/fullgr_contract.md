# Full-GR Einstein–fluid QNM: minimal formulation contract — 2026-11-15

Status: PROVISIONAL, dispatcher-written; each lane attacks it at acceptance.
It fixes what three parallel derivation lanes share so that none re-derives
another's part. Derivation only: no Fortran, no numerics, no solver design.
A unified design (integration stage) follows after the three lanes land.

## Fixed inputs (verified, cite, do not re-derive)
- Fluid reduction: Ipser & Lindblom 1992 Eqs. 1–34, exact, any m, omega,
  differential rotation, A_a != 0: `records/qnm/il92_full_gr.md`,
  `il92_full_gr_2.md`, script `wolfram/egal_il92_full_gr.wl`.
- m=0 general-frequency operator in Lorenz gauge, 17 fields (displacement
  form): `records/qnm/m0_general_omega*.md`, `wolfram/egal_m0_general_omega.wl`
  (delta G_ab, Bianchi identity, metric principal symbol, m=0 regularity table,
  leading outgoing form). Its bodies are the starting point for general m.
- Standing verdicts: SF98 truncated gauge has no elliptic closure (HANDOFF
  2026-11-15 six-field entries), not reopened. Curved rotating outgoing
  zero-frequency limit is conditional (HANDOFF general-frequency entry).

## Conventions
Signature (-+++), G=c=1. Dependence exp(i omega t + i m phi) (IL92), m any
integer, omega complex; sigma = omega + m Omega. Outgoing = exp(i omega (t - R_*)).
The m=0 record uses s = -i omega_there, i.e. omega_there = -omega_here; every
reuse states the map. Background: GRASS quasi-isotropic four-potential metric
= IL92 Eq. 5 (map at `il92_full_gr_2.md:153`), cold barotrope first (A_a = 0);
state where A_a != 0 or a general rotation law changes a result.

## Fundamental variables (baseline)
Interior: ten metric amplitudes h_ab(r,theta) and the IL scalar potential
dV = delta p/(rho+p). Fluid delta u^a, delta rho, delta p are NOT unknowns;
they are reconstructed by IL Eqs. 27–29, the displacement by Eq. 15.
Exterior: ten h_ab, vacuum. 11 fields inside, 10 outside.
Equations: delta G_ab = 8 pi delta T_ab[dV, h] (10) + IL Eq. 30 (1) + gauge (4).

## Gauge (baseline)
Background-covariant Lorenz, nabla^a (h_ab - g_ab h/2) = 0, enforced explicitly,
residual gauge quotiented. Baseline only because its metric symbol is already
proven elliptic for m=0; the gauge lane may replace it with a stated reason.

## Domain and matching data
Star interior (centre, axis, surface rho+p -> 0) and vacuum exterior to
infinity. Matching at the displaced surface: Lagrangian pressure perturbation
zero, continuity of induced metric and extrinsic curvature (no surface layer)
on a smooth surface with nonzero effective gravity (mass-shedding cusp
excluded). Outgoing radiation at infinity.
Target frequency range for "nonsingular": complex omega of the f- and p-mode
branches for |m| <= 5 and the m=0 quasi-radial branch, from zero rotation to
mass shedding. Owner ruling 2026-11-15: zero frequency is not a regime of
interest for this formulation; the neutral point (omega -> 0) is handled by
the neutral solver (src/neutral), not by the IL formulation.
Nonsingularity is stated as exact local criteria; where a branch's position
relative to them is not available in closed form it is labelled UNVERIFIED.

## Lane ownership (one owner per item; others cite it as a labelled hypothesis)
E — Einstein: general-m delta G_ab operator (extend the existing m=0 body in
    place, not a second engine); delta T_ab in (dV, h) from IL 27–29; the
    Bianchi/conservation identity tying nabla^a(delta G - 8 pi delta T)_ab to
    IL Eqs. 19 and 30; field/equation/identity count; spherical known answer.
G — Gauge: mixed-order principal symbol of the coupled (h, dV) system in the
    baseline gauge for general m; gauge transformation of dV and of IL
    Eqs. 27–32; residual gauge and constraint propagation for m != 0; at most
    two alternative gauges, only if the baseline fails a stated requirement.
    Works at symbol level: needs no explicit component of lane E.
B — Boundary: where the IL reduction is singular in the target range
    (sigma = 0, det Q^-1 = 0, rho+p -> 0, p Gamma -> 0) and whether dV, Eq. 30
    and the reconstructed surface displacement stay regular there; surface
    condition in terms of (dV, h); centre and axis regularity for general m;
    outgoing condition for general m (leading order, gauge stated).
Shared-reach rule: a result another lane owns is assumed, labelled
`ASSUMED (lane X)`, never derived; a conflict found is reported, not resolved.

## Integration stage (after landing; not a lane task)
Consistency of the full system: counts close, gauge and boundary data
compatible at the surface and infinity, one variable set end to end.
