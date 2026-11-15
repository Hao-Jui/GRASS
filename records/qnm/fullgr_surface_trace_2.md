# Normal constraints and density counterexample — 2026-11-15

Continuation of [T1/T5/T2/T3](fullgr_surface_trace.md).

## T4 — normal Einstein compatibility: PASS

Use the existing Ricci/Einstein variation bodies on the same collar, in an
intrinsic inertial frame with arbitrary K, normal K jet, tangential K jets
and intrinsic second metric jets. All ten Ricci components are needed for
the scalar trace; only the four delta G_nb rows are tested. No lane-E bulk
identity or fluid equation is independently re-derived.
Each row's coefficient of all ten `partial_n^2 h_ab` is the zero ten-vector.
After T2, all remaining first and tangential/mixed second jets are common
as differentiated surface-trace identities. Therefore the four jumps are
exactly `{0,0,0,0}` even with arbitrary independent second normal jumps.
For zero density the background second jets needed here are common by B5;
in particular `[partial_n K]=0`. Thus a satisfied interior bulk constraint
has a satisfied exterior trace, with no new physical condition. Arbitrary
tangential data are not claimed to satisfy the bulk constraints themselves.

Here is why the singular Eulerian density does not spoil that argument.
ASSUMED (lane E) covariant stress, with u_n=0 exactly on the background collar:

```
delta T_nn = delta p+p h_nn,
delta T_ni = H(delta u^n+h_ni u^i)u_i+p h_ni.
```

The entire coefficient of delta rho in these four projections is identically
zero, before taking a limit. B2 supplies finite h and reconstructed delta u
on the regular branch. Hence `H=h0 x^N[1+o(1)]`,
`delta p=H(V0+x V1+o(x))`, `p=O(x^(N+1))` give
`delta T_nb=O(x^N)->0` for every N>0. The four symbolic one-sided limits
are exactly zero under N>0. For 0<N<1, `delta rho~N h0 V0 x^(N-1)/g`
may diverge; it is absent from these projections, rather than set to zero.
Its integrable tangential stress/second-normal curvature is allowed, and
does not make a thin layer because the first metric jets are continuous.
The regular branch and finite-force hypotheses remain ASSUMED (lane B).

Falsifiers checked: a nonzero second-normal coefficient, jump residual, normal
density coefficient, or normal-stress limit for any N>0. All excluded exactly.
E_nb=delta G_nb-8 pi delta T_nb is therefore continuous; no extra restriction
on V0 or physical matching data beyond their bulk constraints.

Canonical assembled validation after the import repair/cleanup:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_surface_trace.wl > /tmp/grass_surface_trace_final.log 2>&1`.
PID46353 exit0; all68 exact groups, including T5 before T2–T4. Wall10.14s,
CPU9.83s as time reports, time maxRSS268730368B (256.3MiB), sampled tree213MiB,
kernel MaxMemoryUsed157726592B, swaps0. Preflight swap2562.25MiB.
This validates the edited default entry point; it is not another physical case.
