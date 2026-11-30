# Seeded displacement pole: deferred diagnostics and Newton

2026-11-30. Commits 520cd58 (deferral) and 5b5c391 (Newton) on cda79fe. MPA1_SR, Mb = 2 M☉, 801 × 16, refinement 1,
v4 donors (04e9cc6, hashes in the evidence), v4 seeds, tolerance 1e−10, one thread, serial under the suite lock.

## What changed
- `solve_displacement_qnm` search evaluations (Muller, Newton, sampled) request only the value, plus the slope for
  Newton, with `skip_rcond` and `skip_residual`. One evaluation at the returned root carries the full argument list.
  An intermediate rcond < 64ε no longer aborts the search; the root's own evaluation still refuses it.
- Newton runs from start(1) on the outgoing coefficient form with the metric (the IL rule), slope from the new optional
  `value_domega` of `evaluate_displacement_qnm` (full dS/dλ, both eigenvectors); Muller from the three starts on
  Newton failure. That sequence now lives in `newton_qnm_root` (`fallback`, `fallback_start`, `newton_status`) for
  both routes; `solve_potential_qnm` no longer retries Muller after a failed final evaluation of a Newton root.

## Evaluation cost at the χ = .55 F seed [M]
One call each after a warm-up value call, cached projection, one LU each: today's Muller argument list 3.635 s, value
with both skips 1.941 s, value + full slope with both skips 2.757 s. Slope cost ratio r = 1.421; full/value = 1.873.

## Rows [M]
Evaluations equal LUs (slope solves reuse the LU). Solve = `solve_displacement_qnm` wall; row = process wall.

| Row | Route | Eval/LU | Solve s | Row s | Peak GiB | Root ω (code units) |
|---|---|---|---|---|---|---|
| F χ=.55 | today | 5 | 24.651 | 38.097 | 5.584 | 2.3064232520954664 + 1.5892460739077267e−4 i |
| | deferral | 6 | 19.169 | 32.454 | 6.022 | bitwise today |
| | Newton, 3 steps | 4 | 17.631 | 30.630 | 5.949 | 2.3064232520953389 + 1.5892460744204142e−4 i |
| F χ=.025 | today | 5 | 22.507 | 35.376 | 6.324 | 2.4380583759613557 − 7.9948505356668767e−9 i |
| | deferral | 6 | 18.802 | 31.442 | 6.195 | bitwise today |
| | Newton, 2 steps | 3 | 15.152 | 27.899 | 5.942 | 2.4380583759612420 − 7.9947715003649055e−9 i |
| H1 χ=.750 | today | 8 | 34.398 | 48.610 | 6.467 | 5.3458740738168968 + 8.5917562569189954e−6 i |
| | deferral | 9 | 25.728 | 39.620 | 6.699 | bitwise today |
| | Newton, 4 steps | 5 | 22.183 | 35.988 | 6.372 | 5.3458740738169048 + 8.5917562634862925e−6 i |

Newton against Muller: |dRe|/Re 5.5e−14, 4.7e−14, 1.5e−15 (bar 1e−9); |dIm|/Im 3.2e−10 at .55 and 7.6e−10 at .750
(bar 1e−3); at .025 |dIm|/|Im| = 9.9e−6, reported only (floor-limited Im; pole Im −7.99e−9 against TT +6.73e−10).
Branch, identical in all states: F 0 equatorial and 0 on every ray; H1 .750 3/3 equatorial, rays 3 3 2 1…1.
Overlap with the v4 prior (v3 f-500, v4 f-0, v4 h1-725), Muller → Newton: .55 0.99919485055518165 → …518276,
.025 0.99999992735763488 → …763643, .750 0.87763265669495549 → …494894 (the v4 `branch_overlap` flag stays). No Muller fallback occurred: a fallback returns the deferral row's root bit for bit.
Deferral: every `displacement_qnm_result` field (coefficients and metric included) and the root vector are byte equal
to today's on all three rows (`result-bin.md5`). All runs zero swapouts, peak ≤ 6.70 GiB.

## Decisions
- Deferral landed: solve wall −22 %, −16 %, −25 %, one extra LU per Muller row.
- Newton landed as the default: solve wall −8 %, −19 %, −14 % below deferral and −28 %, −33 %, −36 % below today;
  rows −20 %, −21 %, −26 % below today.
- Directional one-column slope not pursued: full-slope Newton already wins; at r → 1 a step saves at most 0.82 s (.55).
- Final-evaluation flag on `muller_qnm_root` not built (pre-registered: Newton landed). Muller runs only on Newton
  failure and non-coefficient routes, where the extra LU costs one value evaluation (1.94 s at .55). The retained-factor
  alternative (shared `solve_block_system`) would avoid at most that evaluation; condition sweep and residual remain.

## Tests [M]
The nine affected registrations (four displacement executables, four `test_potential_qnm`) pass before and after.
Printed lines are identical except CPU-cost lines and `test_displacement_qnm` reduced residual 1.264e−16 → 1.261e−16
(Newton root); IL roots, statuses and Newton traces are unchanged, so dropping the IL retry changed no test. Their wall
at 6 workers 51.92 → 43.01 s, summed test times 162.5 → 153.3 s. The other 65 registrations pass once on 5b5c391 in
412.91 s (`test_m0_rotating` 407.23 s; it does not call the changed routines); no before run of those was made.

[Evidence](seeded_newton_deferral_evidence.tar.zst) · [MD5](seeded_newton_deferral_evidence.tar.zst.md5)
