# Retrospective: the Stage I -> Stage II pattern in the m = 0 damping work (2026-11-21 to 2026-11-23)

Read-only review by the dispatcher, requested by the owner. Sources: HANDOFF.md entries named by their titles, the
records under `records/qnm/`, and the lanes' logs as cited there. Labels: [F] demonstrated failure (a registered
test ran and missed), [D] missing derivation (never written or never checked), [U] untested hypothesis.
Nothing was run for this review.

## 1. History

| # | Attempt | Stage I established | Stage II was to establish | Where it stopped | Kind | Why the next attempt started |
|---|---|---|---|---|---|---|
| A | Rotating Dirac, design R2 (2026-11-21/22; landed stage I f7292c6, lane `rd_stage2` a176a78) | Real five-field spectrum with delta gamma-tilde = 0; Omega = 0 identity 1.9e-13 / 5.3e-13; 1.7 s per call. Missed its own continuity (4.6e-6 vs 1e-6) and slope (0.021 vs [1.8, 2.2]) bars; landed unrouted. | Five trace-free fields + auxiliaries + outgoing edge rows; one Newton step giving Im and stage I's error bound. | [F] S1: five measures missed, incl. degree-2 rank rcond 1e-15 (a soft gauge vector). [F] Design stop: edge closure ill-conditioned at degree 2 (error / residual 1e3-2e4, growing). [F] Closure repair A1: star ladder orders 0.30 / 0.88 / 0.84 / -1.62 (bar 1.5). [D] Exterior: both production outer variants refuted by exact flat counterexamples; the replacement costed 17-34x the 60 s target and was not adopted. Paused by the owner. | Mathematical (gauge / edge closure, exterior), then numerical. | External proposal claiming second-order rows remove the first-order auxiliaries. |
| B | Ten-row system "D10" (2026-11-22, scratch in `rd_stage2`) | Symbol identities D1-D4 (determinant, no first-order field, subsidiary system); degree-2 convergence on truncated star ladders, orders 2.25-5.25, Omega = 0, non-conserved forcing. | Outer treatment giving a radius-independent Im. | [F] Full compactified grid rank deficient (3.9e-17). [F] Im set by the truncation radius (1.18e-5 at 19 r_e, 4.65e-5 at 9 r_e). [F] Identity D5: only five of seven exterior columns decay. [F] Real-edge rows: radius spread 2.1-2.9 % against 0.4 %, for bump and for fluid forcing; 93-99 % of the edge field in a non-decaying gauge column. | Mathematical: gauge-violation subtraction without conserved matter leaves non-decaying exterior content. | Owner's question on Lorenz versus Dirac; then energy balance proposed by the dispatcher. |
| C | Energy balance / block split (2026-11-22, design only) | Nothing built. | Im = P / 2E or a Schur correction with L_RN = 0 at Omega = 0. | Owner's objection (the O(Omega^2) amplitude is not resolved), then [F by existing data] Im is already nonzero with radial-only trials on a sphere (`background_error_split.md:29-34`); design verdict NO-GO. | Logical: a workaround for a defect not yet understood. | Owner redirected to the defect itself. |
| D | Spurious-Im investigation, constrained radial action, low-sector prototype (2026-11-22) | Cause measured: unimposed radial constraints, work closes to 0.7 % of Im on four modes. Constrained radial action: Im <= 2e-15, Re within 62 ppm of OscillationTub. Prototype: zero exterior mass, rank, Im <= 1.3e-15. | Nothing radiative: l = 0 has no exterior problem. | [F] sign control at 201 (accepted by the owner). The manufactured convergence test covered 0.16 < R/R* < 0.75 only; a boundary-reaching one gives order 0 at the origin (background). | None on the hard question, because the hard question was not posed. | Design of a rotating version. |
| E | Background centre fix (2026-11-23, removed) | Centre defect and polytrope globals cured. | Not on the Im path. | [F] Crust EOS: Hamiltonian norm 1e-6 -> 1e-3; rotating rows lose the surface root. Code deleted. | Numerical (surface cell). | Owner: Im only. |
| F | Rotating constrained operator (2026-11-23, scratch `lorenz_im/stage1*`) | 1a: static 2-D saddle assembly symmetric to 7e-16, Im omega = 0 exactly, cross blocks 1e-14; nine symbolic identities. Missed: prototype gap donor-limited (6.3e-5 on an 801 donor), axial rank margin 176x at the outer edge. | 1b-ii: gauge lift, exterior in maximal + transverse gauge, interface, f-mode damping, work = flux. Then rotation. | [D] The interface is not derived: no boundary identity joining the interior form to the master variables, no exterior constrained solution driven by the outgoing wave (the exterior wave sources the constraints through the slice curvature), no rule for how the master value enters the system. Estimate doubled to 28-35 h. 1b-i (wave basis, lift, rank) running. | Mathematical, undecided. | (current) |

Earlier precedent, from memory notes only, not re-read: the six-field route passed its static tests and was paused
for rotation on 2026-11-15 because its gauge is not elliptic.

What does work, for calibration: the Lorenz full-GR route for m != 0 (IL) closes interior, gauge and outgoing
exterior numerically and gives the l = 2 f-mode damping to 0.06 % (MPA1, HANDOFF "IL surface package"); the 1-D
Detweiler-Lindblom / Zerilli problem in OscillationTub closes exactly. So a closed radiating eigenproblem exists in
a hyperbolic gauge. It carries an additive floor (~1e-6 in omega) that only matters when the physical Im is tiny.

## 2. Recurring obstruction

Yes, it is one problem met three times (A, B, F) and avoided twice (C, D):

**joining a real, constraint-satisfying (elliptic-gauge) interior to outgoing radiation.** In maximal / Dirac /
transverse gauges the non-radiative fields have long-range, unphased tails; the radiative fields need a phased
outgoing condition; the two share the exterior and the constraints couple them. Each formulation produced a
different symptom of this: a soft gauge vector and an ill-conditioned edge row (A), non-decaying gauge columns
driven by non-conserved matter (B), an underived interface (F).

Two secondary obstructions recur with it: the Galerkin fluid does not conserve delta T pointwise, which drives
constraint / gauge content (measured in B; the cause of the spurious Im in D); and the background is off shell at
1e-4 to 1e-5 with a non-smooth Omega -> 0 limit, which sets additive floors (A's slope bar, F's prototype gap).

Not demonstrated: that the closure is impossible. In every case stage II stopped at a missing derivation or a
failed discretisation of one, never at a proof of obstruction.

## 3. Audit of the Stage I -> II logic

Stage I checks that would pass for a formulation unable to support the full problem (necessary, not evidence):
reality and symmetry of a conservative block; Im omega = 0 for l = 0; the Omega = 0 reduction; anchored rank on a
closed domain; vanishing radial <-> l >= 2 cross blocks on a sphere (exact by angular quadrature); every
"is a total divergence" or "equals the second variation" identity; convergence on truncated grids with a
non-radiating edge; the algebraic 1b bars the lane itself labelled instrument checks.

Stage I results that did carry information: the measured cause of the spurious Im (D); the exclusion of leakage
into l >= 2 (C, design3 measurement); the donor-limited offsets (A, F), which bound what any constrained route can
deliver on today's background; D5 (B), which is the one exterior count that was done and it failed.

The dispatcher's error: after A and B failed at the exterior, attempts D and F were recommended to the owner on
stage I evidence of the first kind. The F design was flagged as "a variational cousin of stage II" with "the same
kind" of unproven points, and stage 1 was still ordered interior first. The exterior count that sank B (D5) was
never demanded for F before building.

## 4. Earliest decisive test (exterior first)

Before any further interior work, on a SPHERICAL star and Schwarzschild exterior, l = 2, in the candidate gauge
(maximal + transverse), at ODE / symbol level, no 2-D code:

1. Exterior column count (the analogue of D5): all homogeneous exterior solutions of the constrained l = 2 system
   at real and complex omega, classified as outgoing, incoming, decaying, non-decaying. Pass only if the admissible
   set (outgoing + decaying) has exactly the dimension the interior leaves free, with no bounded non-decaying
   column at omega != 0. Wolfram, hours.
2. Closed 1-D eigenproblem: the spherical l = 2 f-mode in that gauge with that exterior reproduces OscillationTub
   (1.66144677455 + 0.00081934163 i for N1) and satisfies work = flux for a forced source. Radial ODEs only.
3. Defect response: add a non-conserved source of size epsilon; the spurious flux must vanish or be O(epsilon^2). This
   is the test B failed in spirit (weak-Euler defect -> gauge content) and it decides whether a Galerkin fluid can
   be used at all.
4. Only then the additive-floor question at Omega != 0, which needs rotation.

If 1 fails, the formulation is dead at the cost of a symbolic lane, before any assembly exists.

## 5. Verdict

The diagnosis side is genuine progress: the cause of the spurious Im is measured, and a real conservative radial
problem exists on the present trials. The solution side is not converging: three formulations reached the same
exterior / gauge closure and stopped there, and the order of work (interior first, sphere first, identities
first) guaranteed that each stage I would pass and each stage II would meet the unsolved part late and
expensively. That is avoidance of the hardest question, not incremental approach to it.

What should change: (i) reverse the order, exterior and gauge closure first, in 1-D, with a falsifier that can
fail; (ii) no 2-D build of any formulation until items 1-3 above pass for it; (iii) register, for every stage I
bar, whether a formulation that cannot radiate would also pass it, and count only the others as evidence;
(iv) decide explicitly between an elliptic-gauge route (needs 1-3) and repairing the one closure that already
radiates (Lorenz) by imposing the constraints it omits, which keeps a working exterior and attacks the measured
cause directly. The second has not been examined at all [U].

Not checked for this review: entries before 2026-11-21 beyond their titles; the lanes' file:line citations.
