# Gauge spectrum, wrong pairing and final evidence — 2026-11-15

Continuation of [compatibility and radial systems](fullgr_lorenz_attainment_2.md).
No other full-GR lane is running; other sessions commit to `dev`.

## A6 — pure-gauge vectors in the gauge-fixed kernel

`ASSUMED (lane G)` G1 covariance, G3 `C[G w]=L1 w`, and
`ASSUMED (lane E)` exact background Einstein-fluid equation give, for any
admissible vector-resonance field w,

```text
h^w_ab=2 nabla_(a w_b),  V_w=w.grad p/H,  xi_w=-q.w,
E[h^w,V_w]=0,   R30[h^w,V_w]=0,   C[h^w]=0,
M[h^w,V_w]=E-K(C)=0.
```

Thus all15 interior rows and14 vacuum rows are satisfied, with the G1 fluid
change and transported B2 surface/identification data. The admissible vector
domain ensures regular centre/axis, common surface traces and the outgoing
branch. These are nonzero pure-gauge elements of the UNQUOTIENTED gauge-fixed
operator kernel whenever G w!=0. Outgoing decaying nonzero-frequency vectors
are not the stationary/asymptotically nondecaying Killing generators; no
charge, boost or translation at omega=0 is inserted in this statement.

They belong to the raw gauge-fixed spectrum, but represent the zero element
of the design's residual-gauge quotient. Dropping four Lorenz rows is not
permitted; a quotient cannot replace explicit enforcement of C=0.
Likewise a pure-gauge Lorenz mode says nothing by itself about whether a
different physical source satisfies the A3 range condition.

Available diagnostics, without a new bulk metric invariant construction:

- `Delta p/H=V+xi.grad p/H=0` and `Delta rho=delta rho+xi.grad rho=0`
  on a pure-gauge field, by the already verified G1 invariants
  (`fullgr_gauge.md:100--116`), `ASSUMED (lane G)`; not rederived here.
- The leading outgoing TT metric/radiation amplitudes of B4 vanish. A gauge
  amplitude is proportional to `k_(a a_b)`; its spatial TT projection is0.
  `A6_PURE_GAUGE_TT` is an exact3x3 zero matrix with arbitrary three gauge
  amplitudes and the radial direction chosen as third axis. This is the
  existing asymptotic TT diagnostic, not a new curved-background invariant.

The converse is not claimed: vanishing radiation is possible for physical
radial modes, and the material surface pressure diagnostic vanishes for every
admitted regular branch. Use the quotient to define the spectrum; these
diagnostics check a putative gauge field but do not alone certify that an
arbitrary mode is gauge. No gauge invariance is claimed for the bare
linearised curvature tensor on a curved background.

A6 falsifier: failure of the cited pure-gauge covariance/Lorenz law, a lost
endpoint condition, or a nonzero TT projection. Local/covariant premises are
the stated E/G/B inputs; the TT projection was checked0. No actual stellar
resonance was located. Functions added in A6: none.
