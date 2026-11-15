# Full-GR Einstein equations coupled to IL92 — 2026-11-15

Lane E, branch `dev`; start HEAD `ec4aba77615de0b36ed5f0a60acd02c3a3fb41a9`.
Only this record, its <=250-line continuations, and
`wolfram/egal_fullgr_einstein.wl` may change. No HANDOFF edit; dispatcher owns it.

Continuation 2 owner ruling: E4 is DEFERRED / UNVERIFIED and no longer gates
E3. Reopen only on E3 failure or disagreement of a later implementation
with a spherical general-m reference. Current E3/E5 results and resources:
[continuation 2](fullgr_einstein_4.md) and
[completion](fullgr_einstein_5.md). E3 passes with the corrected scalar
sign; E5 rejects the force-sign mutation. The original execution plan below
is historical where it conflicts with that ruling.

## Registered execution plan

1. E1–E2: parameterise the held m=0 geometry input by azimuthal number and
   time exponent; stage geometry once. Ten-component m=0 regression under
   `s_old=i omega_here` (`omega_old=-omega_here`). Reconstruct IL27–29 and11;
   compare all ten covariant stress rows with direct variation of1.
2. E4 before E3: parameterise the existing spherical pullback and polar/axial
   comparison blocks for arbitrary m at the same generic l>=2. Compare IL
   reconstruction to the known-answer stress and all ten Einstein rows.
3. E3/E5: off-shell general-m Bianchi; on-shell background cancellation and
   IL19/30 conservation decomposition. Flip only the force sign in27 inside
   the stress; require a displayed nonzero counterterm. E6 reports derivative
   orders only. No symbol calculation, gauge choice or boundary derivation.

Three planned invocations, E12 -> E4 -> E35; harness-only corrections allowed.
One local conventional commit per completed numbered step. STOP: E4 fails
after E1/E2 pass, memory cap, wall budget6h; licence/seat rule in brief.
Exact zeros only; no numerical sampling. Each identity timeout1200s.
Estimated peak1–3GiB for tensor algebra, <1GiB for reduced checks; watchdog4GiB,
one owned kernel, `/usr/bin/time -l`, history disabled, cache clearing.
Preflight `sysctl vm.swapusage`: used2594.25MiB. Latest Jetsam event
`JetsamEvent-2026-11-15-005206.ips`; no current swap growth established.

## Reuse, standing results, and contract qualifications

Search run:
`rg -n 'sourceAssignment|einsteinChange|stress|Stress|deltaT|bianchi|divergenceChange' wolfram -g '*.wl' -g '*.wls' -m 5`;
`rg -n 'covariant|div\[' wolfram/egal* -m 4`.
Nearest geometry: `egal_m0_general_omega.wl:87–143`; selector/exact:27,44;
connection: `egal_six_field.wl:190–194`; Ricci:31–37;
Einstein:716–719; divergence variation:721–729.
Nearest full covariant stress body: `egal_il92_full_gr.wl:111–113`.
`egal_six_field.wl:45–49` is trace-reversed matter and cannot directly serve
the requested covariant Einstein equation. Reuse the IL body instead.
Nearest reconstruction/energy bodies: IL script:283–304; force:84–99;
projected inverse:190–198; spherical chain: m=0 script:51–82,254–342.
No second geometry, inverse, stress or scalar-equation body will be added.

New proof-only wrappers planned: `fourierEinstein` (parameterised held stage),
`sourceBranch` (held named Switch branch), `ilObject` (same existing assignment
selector with the IL source inventory). No production functions.

Already settled, cite rather than rederive: IL27–32 and inverse24, integrability33
(`il92_full_gr.md:151–174`, `il92_full_gr_2.md:109–149`); m=0 polar/axial radial
systems (`m0_general_omega_limits.md:77–127`). E4 adds general-m equivalence
and coupling, not another derivation of those radial ODEs.
Scan pp.394–395 inspected at2200px: force sign in27 is minus; final32 term
is `-Q^{ba} F_a p_,b`, consistent with the verified transcription.

Contract qualification registered before checks: differential identities do
not by themselves imply any four selected component Einstein equations.
After IL19 elimination there are three identities among Einstein rows and
one relation involving IL30. All ten Einstein rows imply IL30 locally;
omitted metric constraints require their own propagation/data hypotheses.
Counts prove neither solvability nor ellipticity. Gauge and matching remain
`ASSUMED (lane G)` and `ASSUMED (lane B)` respectively; neither is needed for
the ungauged interior tensor identities.

## E1 — general-m geometry and m=0 convention regression

PASS. Reused the held stage input and the same connection/Ricci/Einstein
assignments. `fourierEinstein[mm,I omega]` supplies the Fourier dependence;
the old Ricci amplitude's `phi->0` is compensated by the common azimuthal
phase, without losing its phi derivatives. No background Einstein equation.
The rational chart is exactly `il92_full_gr_2.md:11–19`, with all four metric
potentials and Omega arbitrary. Geometry staged once,69569B (temporary).
The m=0 regression re-evaluates only the perturbation variation through the
original bodies, not background geometry. Connection64 zeros and Einstein10
zeros under `m=0, omega_here=-i s_old`; arbitrary time rate retained.
Falsifier checked: any nonzero regression component or missing m/omega/input
background-jet dependence. All absent; `E1_INPUT_CHECK={True,True,10}`.

Command for E1 and E2 in the same invocation:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E12`.
Successful PID57575, exit0; wall8.09s, CPU7.69s; watchdog189MiB,
time maximum RSS190300160B;0 swaps. Key output `E1_M0_ROW_1=InputForm[0]`
through `_10=InputForm[0]`, `E1=PASS`. Operator cache temporary,221555B.

Harness failures, not physical failures:
1. PID57119, exit0 with invalid PASS labels: checker never imported.
   Candidates: source-selection pattern versus imported-state collision.
   The guard-only retry PID57316 exited2 before geometry and printed the
   held source inventory. Discriminator: outer `importing` was reset by the
   IL harness's `importing=False` (`egal_il92_full_gr.wl:16`). Cause was this
   lane's outer flag (`egal_fullgr_einstein.wl:14` before correction).
   Renamed it `eImportActive`; retained mandatory import/input assertions.
   Original run wall2.03s,CPU0.08s,RSS93782016B; guard retry2.02s,CPU0.07s,
   RSS93831168B; watchdog both0MiB (short-run sampling);0 swaps.
2. PID57444: real checker rejected normalization, exit1. Candidates:
   reconstruction sign versus incomplete metric input. Printed residual had
   independent `aa,bb,om` rather than the rational metric; IL's background
   assignment requires `bg` first (`egal_il92_full_gr.wl:61–62`). Cause was
   missing prerequisite at this lane's initial input setup. Added the existing
   `sourceAssignment["bg"]`, metric-shape and background-jet assertions.
   No physical equation changed. Wall4.05s,CPU0.09s,RSS93782016B,
   watchdog203MiB,0 swaps. Invalid temporary caches deleted before the corrected
   successful run. E4/E3 were not run against these failed prerequisites.

## E2 — covariant stress reconstructed from IL27–29

PASS in the same PID57575 invocation. `E2_NORMALISATION=InputForm[0]`;
`E2_ROW_1=InputForm[0]` through `_10=InputForm[0]`; `E2=PASS TEN_COVARIANT_ROWS`.
Compared the imported IL covariant-stress body against the coefficient of
eps in `T_ab[g+eps h,u+eps delta u,rho+eps delta rho,p+eps delta p]`, including
metric lowering. No Einstein equations, Eq30, gauge or rotation-law
restriction used. Q is represented by arbitrary spatial entries, with the
meridional symmetry already proved by IL33; identify these entries with the
verified projected inverse24, rather than re-expanding that inverse in every
row. This test is stronger as a stress-variation identity, but does not
independently re-prove inverse24. The IL27–29 reconstruction is cited above.
Falsifiers checked: nonzero normalisation or direct-variation row, absent.

The explicit ungauged differential equations and all ten stress rows are in
[the system continuation](fullgr_einstein_2.md). E4 is UNVERIFIED; the prior
registered wall STOP, E6 table and complete resources are in
[the prior completion record](fullgr_einstein_3.md); current E3/E5 results,
resources and limitations are in [completion](fullgr_einstein_5.md).
