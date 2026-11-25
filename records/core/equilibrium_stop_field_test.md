# Equilibrium stop: field test for every solve (2026-11-25; first NOT LANDED by the 5 % rule, then LANDED 6df7eec on owner ruling)

Base f050487. Candidate: the gated field-update test of `src/theory/rotation_solver_mod.f90:127-135`
(`dif = max(dif, d rho, d gama, d ww)`, each normalised) applied to every solve, not only
`neutral_active .or. omega_was_missing`. Diff, counts and bulk values: `equilibrium_stop_evidence.tar.zst`.

Pre-registered landing rule: summed suite iterations +<= 5 %, no cold solve > 3 more iterations. Both missed.

| case | iterations base -> new | dM/M | dR_e/R_e | dJ/J |
|---|---:|---:|---:|---:|
| suite (78 tests) | 7672 -> 8513 (+10.96 %) | | | |
| cold sphere | 15 -> 20 | -1.11e-5 | -2.97e-6 | 0 |
| cold axis ratio 0.8 | 20 -> 27 | +2.32e-5 | +6.01e-6 | +3.40e-5 |
| cold axis ratio 0.6 (constant-j law) | 24 -> 35 | +2.35e-5 | +5.87e-6 | +3.53e-5 |
| SHOOT_2D | 118 -> 135 | -2.92e-6 | +1.04e-6 | -4.04e-6 |
| MRcurve points 1-5 | 4,12,12,12,13 -> 2,14,14,14,14 | <= 8.2e-7 | <= 2.2e-7 | 0 |
| regrid warm start 1601x41 -> 3201x81 | 2 -> 6 | gama gap to cold solve 1.38e-6 -> 7.5e-8 | | |

Measured consequence for the present stop (radius only, 1e-7): cold solves end with M 1e-5 to 2e-5 and J 3e-5
from the field-converged values; GH M4/M^5 pins move 1.2e-4 and 2.3e-4 (`test_gr_uniform`, `test_gr_uryu`,
tol 1e-4); `test_nonradial_block_rotating` l=4 pin moves 1.2e-3 Hz. Suite 78/78 -> 75/78, all three failures
are these pin moves. No re-pin done, production restored, worktree removed.

Not checked: whether the 1e-5 shifts are monotone in further tightening; cost at tolerance 1e-6 on fields.
Reopen: owner accepts +11 % iterations for 1e-5 in M, or a cheaper criterion (field test at a looser bar).
