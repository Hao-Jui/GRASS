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

## A7 — conjugate pairing: wrong variant rejected

For real nonzero omega, normalised outgoing radial amplitudes `Z_j=A_j
exp(-i omega R_*)`, the sesquilinear infinity form is exactly

```text
Z_1^* d_* Z_2 - (d_* Z_1)^* Z_2 = -2i omega A_1^* A_2 != 0
```

for a channel with nonzero overlap. For vector 1/R fields, multiply the
radial current by R^2 and integrate the asymptotic Cartesian contraction
`eta^{bc} A_1b^* A_2c` over the sphere; choosing a normalised spatial channel
gives precisely the displayed nonzero value. This reuses the held flux check
`egal_m0_general_omega.wl:439` with `freq=-omega`. It is the old record's
frequency convention converted, not a second wave-flux implementation.
`OUTGOING_GREEN_FLUX=0` is the residual AFTER subtracting this counterterm;
the actual flux is printed separately as `-2 I omega Conjugate[ampOne]ampTwo`.

For general complex omega the corresponding radial expression is
`-i(omega+omega^*) exp[i(omega^*-omega)R_*] A_1^* A_2` after area multiplication.
`A7_COMPLEX_FREQUENCY_FLUX=0` checks that formula exactly. It grows on the
real radial axis for the damped sign and Re omega!=0. Accidental zero for
purely imaginary omega or zero polarisation overlap does not make the
sesquilinear pairing A2's same-frequency transpose: conjugation also changes
the frequency and leaves a time-phase/bulk spectral mismatch. At real omega
its adjoint boundary condition is incoming. This is not a self-adjoint QNM
problem in the ordinary positive-energy inner product.

A7 falsifier checked: disappearance of the real nonzero-frequency channel
flux, or a residual after subtracting the complex expression. Neither occurred.
Functions added in A7: none.

## Harness diagnosis and final run evidence

Run1 A7 candidates: a reversed outgoing convention; an OwnValue preventing
held-source parameterisation. The residual was exactly
`-2 I ampTwo Conjugate[ampOne] (omega+gam[r,theta](omega+mm rot[r,theta]))`.
The second term is IL's existing `freq` assignment,
`egal_il92_full_gr.wl:67`; a sign error alone would leave a multiple of omega,
not this background-dependent expression. Cause: the new script's original
`fluxHeld/.freq->-omega` evaluated the rule's left side before matching the
held symbol. Fix: `Block[{freq=-omega},ReleaseHold[First[fluxHeld]]]`, now
`egal_fullgr_lorenz_attainment.wl:195`. Keep the fix; no equation/bar changed.
Run2 confirms it, and checks the compact spherical rows added for the record.
The final run additionally checks A1's RHS injection and the complete centre
indicial factors; it removes a redundant G1 invariant tautology in favour of
the existing G1 citation. No further identity or parameter run is required.

Commands, each estimated <1.5GiB, one own kernel, 4GiB watchdog:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_lorenz_attainment.wl > /tmp/grass_lorenz_attainment_run1.log 2>&1`
and the same command with output names `run2.log`, `run3.log`.

| Run | Kernel PID | Exit/result | Wall / wrapper CPU | Peak sampled tree RSS | time launcher RSS | Kernel MaxMemoryUsed |
|---|---:|---|---|---|---:|---:|
|1|68251|1; A7 harness failure after A2/A4/A3/A5/A6 pass|4.05s /2.63s|184MiB|192053248B|not printed on failure|
|2|69993|0;30 exact groups|2.02s /0.08s|sample missed (<2s kernel)|93814784B|79392688B|
|3|73284|0;32 exact groups|4.05s /0.10s|184MiB|93765632B|79392624B|

time(1)'s launcher CPU/RSS do not measure total kernel CPU/RSS. A missed
watchdog sample is not zero process memory; MaxMemoryUsed measures kernel
allocation, not process RSS. No tuning/performance comparison is inferred.
Every run reports0 swaps. Machine swap remained2546.25MiB. Newest Jetsam
19:35:36 predates all runs and names another job, as recorded in chunk1.
Run1 staged56497B; run2 reused that cache and deleted it; the final validation
staged57449B once and deleted it. No cache is a tracked deliverable.

Final key output:

```text
A1_OUTGOING_SOURCE_INJECTION=0
A2_GREEN_GENERIC_CIRCULAR=0
A4=PASS all ell>=0; W_r(j_l,h_l^(2))=-I/(omega r^2)!=0
A3_INTEGRATION_BY_PARTS=0; A3_REDUCED_FUNCTIONAL=0; A3_DEWITT_PAIRING=0
A5_COMPACT_RADIAL_SYSTEM={0,0,0}; A5_COMPACT_AXIAL_SYSTEM=0
A5_CENTRE_SPATIAL_ROOTS=0; A5_CENTRE_TEMPORAL_ROOTS=0; A5_CENTRE_AXIAL_ROOTS=0
A6_PURE_GAUGE_TT={{0,0,0},{0,0,0},{0,0,0}}
A7_NONZERO_REAL_OMEGA_FLUX=-2 I ampTwo omega Conjugate[ampOne]
A7_COMPLEX_FREQUENCY_FLUX=0
ATTAINMENT_CACHE=DELETED
ATTAINMENT_DONE=PASS EXACT_GROUPS=32 KERNEL_PID=73284 PEAK_KERNEL_BYTES=79392624
```

`ps -p 68251,69993,73284 -o pid,ppid,rss,etime,command` returns header only;
`pgrep -x WolframKernel` returns no PID. No owned kernel remains, none killed.
`git diff --check -- <four deliverable paths>` passes. All chunks <=250 lines.
Mandatory blob scan:
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
returns no hits. Own temporary page images/logs (1524KiB allocated total) are
deleted after preserving their results here; the script/commands rebuild the
final evidence. No output outside the permitted paths is committed.

## Result, assumptions and design consequence

| Step | Verdict | Residual/counterterm or scope |
|---|---|---|
|A1|admissible forced problem|Cartesian helicities/common traces; null-phase minor1/8; physical source starts outgoing R^-3 under cited vacuum/B4 inputs|
|A2|PASS|generic circular Green residual0; same-phase bilinear infinity flux0 on continuation|
|A4|PASS|all-ell W=-i/(omega R^2), no flat nonzero-frequency kernel; Green jump residual0|
|A3|(b), ASSUMED (Fredholm)|off K invertible; on K solvable iff all O_W=0; exact reduced DeWitt overlap|
|A5|PASS structure|polar6/axial2, ell0 polar4;6x6/2x2/4x4 resonance determinants; no roots|
|A6|PASS with E/G/B inputs|pure-gauge15/14-row kernel, G1 invariants0, TT projection0; quotient removes it|
|A7|wrong variant rejected|real-frequency outgoing conjugate flux -2i omega times overlap, nonzero|

Contract confirmed within scope: conventions, Lorenz law, outgoing sign,
common vector transmission and residual quotient. No contract equation replaced.
The contract's baseline is qualified by the A3 range criterion; neither the
contract nor the design's existing local results proved unconditional attainment.
Untested: general rotating Fredholm property/index/dual-domain completeness,
global resonance locations/absence, full coupled complementing condition,
target-branch/EOS coverage, and actual physical overlap values at resonances.

Complete assumed-input inventory:
`ASSUMED (lane E)`: exact Einstein-fluid background, reconstructed stress and
Bianchi/conservation identities (`fullgr_einstein_2.md:16--80`, `_4.md:124--177`).
`ASSUMED (lane G)`: G1 fluid/metric covariance and invariants, G3 Lorenz law
and reduced/subsidiary identities (`fullgr_gauge.md:92--116`, `_2.md:134--205`).
`ASSUMED (lane E/G)`: vacuum reduced metric wave form for A1's source falloff.
`ASSUMED (lane B)`: B2 regular surface branch, B3 Cartesian smoothness,
B4 differentiated exact outgoing class/continuation, zero-density geometric
matching (`fullgr_boundary_2.md:54--96`, `_3.md:5--68,89--201`).
`ASSUMED (lane T)`: prior chart identification and local trace completion
(`fullgr_surface_trace.md:176--212`, `_2.md:120--138`).
`ASSUMED (Fredholm)`: closed-range outgoing realisation with A2's full dual
kernel/index0 and the required continuation framework; not proved here.

UNVERIFIED: a nonzero obstruction on an admitted physical stellar mode, or
a theorem that all physical overlaps vanish. No counterexample is claimed;
the criterion is exact and conditional. An actual nonzero overlap would
exclude that class from the present monochromatic Lorenz formulation; an
all-source orthogonality theorem would upgrade the verdict to (a).
Do not run a resonance sweep merely to restate this alternative: zero payoff
without a supplied physical class whose coverage decision changes. Reopen
evaluation for a concrete coincident physical/vector mode, or a proof of
all-source cancellation. Root locations/conditioning are outside this brief.

Design consequence (7 lines; recommendation, no shared-file edit):
Keep `(h,V)`, explicit C=0, the existing surface data and residual quotient.
`ASSUMED (Fredholm)`: every admitted class is represented when K_(omega,m)=0.
At a vector resonance, coverage requires all O_W[h]=0.
If compatible, z exists modulo K; if incompatible, no admissible common z.
Pure-gauge resonances enter the raw gauge-fixed kernel and vanish in the quotient.
Do not infer universal coverage from the quotient or from local surface jets.
No alternate gauge, numerical root search or new field variable is introduced.

Functions added: NONE. Search/reuse inventory in chunk1: existing selector,
exact checker, grad/div and L1/covariant derivative bodies; nearest owners
`egal_m0_general_omega.wl:27,44,439`, `egal_il92_full_gr.wl:54--55`,
`egal_fullgr_gauge.wl:142--150`, `egal_six_field.wl:190--194`.
Completed step commits: A1 fecc731; A2 488d501; A4 b2387c2; A3 0afde5f;
A5 b3e4dc3; A6 81208bb; A7 is this final evidence commit.
Start HEAD `d56d17cedc854b8a52dabda84068f7aae28a7995`; before A7 final commit
HEAD `81208bbf0b206cefb7567ed768d8aceed3bfeffb`; postcommit HEAD in end report.
No push, branch, agent, production edit, HANDOFF edit or owner ruling requested.

Final reviews, separately: correctness (index/sign/trace reversal, source order,
Green jump and radial coefficients); edge cases (ell=0,1, general m, complex
omega/damped continuation, multiple kernels, excluded omega=0 and N<1 finite
first jets); refutation (wrong conjugate flux, kernel-only non-proof, and no
claim that an unevaluated physical overlap is nonzero). No new failure found.
