# m=0 step 2c: rotating neutral point, displacement trials, energy-form projection

Date 2026-11-15. Brief `~/.celephais/briefs/brief_m0_neutral_rotating_opus_20261115.md` with its
continuation (concerns 1-8 ruled; design (i)-(vi) accepted). Start HEAD ab88da7 (dev; acceptance
read at cb982c0, only docs commits from other sessions in between). Scope: N=1, K=100 polytrope.

## Design (accepted at acceptance)

- Unknowns: displacement trials only (zeta^r, zeta^theta), three regular even-parity families from
  `make_trial_functions(0, ..., polar=)`. Per trial, rows 3, 4, 7 of
  `evaluate_axisymmetric_fluid_rows` are solved pointwise for (delta n, delta h, delta Omega); the
  stored enthalpy is never differentiated; perturbations are Eulerian at fixed r_e.
- Metric response: (J_m + J_f P) dpot = -J_f a_i with the central frozen-state tangent, restarted
  GMRES (parameterised `gmres_jfnk_step`), implicit stop 1e-8, true residual barred at 1e-6.
- Rows 5:6 projected against the trials with weight beta in the energy form
  A_ji = sum dV n u^t [(dE_i + j dOm_i) b_j + dOm_i dj_j]; G = metric-free part of A; signed scalar
  lambda_F of A y = lambda G y on the relabeling quotient; branch by overlap on (b, Omega-hat).

## Symbolic identities (wolfram/egal_m0_rotating.wl, once each)

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2
wolfram/egal_m0_rotating.wl A` (then B, C), general circular block (g_tt, g_tphi, g_phiphi),
uniform background rotation, first integral h = E u^t.
| Identity | Content | Exact zeros | Counterterm (must be nonzero) | Result |
| --- | --- | --- | --- | --- |
| A | flow = delta ln u^t; delta E, delta j of the shared row; rows 5:6 = E(dU - dOm dF); dE + j dOm = E U; beta zeta.rows56 = div[(dE + j dOm) beta zeta] + (dE + j dOm) deltaBeta + beta dOm deltaJ | 7 | rows 5:6 without the first integral: nonzero | PASS |
| B | kappa = d(delta j)/d(delta Omega) = h u^t (c + u_phi^2); E F = j; metric-free density E f b + dOm dj = E cs2 b^2 + kappa~ Omega-hat^2, kappa~ = h u^t (c + u_phi^2 (1-cs2)) > 0 for 0 <= cs2 < 1 | 6 | cross term with the j-coupling dropped: nonzero | PASS |
| C | row 3 solved with grad n = (n/cs2) grad H, grad H = grad ln u^t: Delta ln h = f + xi.grad H = -cs2 [flow + T/2 + div xi + xi.grad ln(u^t sqrt(-g))]; vanishes with cs2 | 3 | grad n off the chain rule by k: Delta ln h = -k q xi^r (q = cs2/n) | PASS |
Resources: 2.03 s wall each; maximum RSS 89 / 89 / 180 MiB; 0 swaps; `pgrep -fl WolframKernel`
empty after each. Harness fixes (equations unchanged, recorded per the brief's standing authority):
C first returned a list {0,0} for the gradient identity (scalar test of the harness), then a
counterterm 0 because a replacement rule acted on an already evaluated symbol; both fixed by
summing squares and passing the gradient as an argument. No identity failed.
