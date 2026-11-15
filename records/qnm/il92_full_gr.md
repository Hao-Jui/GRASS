# IL92 full-GR symbolic reproduction — 2026-11-15

Start HEAD `28d840edff5ccb11136fa2347475ab4eee3b6430`, branch `dev`.
Accepted scope: fluid derivation only; no Einstein gauge/solver/numerical work.
Only this record (continuations <=250 lines) and `wolfram/egal_il92_full_gr.wl`
may change. Concurrent `m0_general_omega*` files are read-only.

## Plan registered before implementation

1. Render scan pp.392–398; compare Eqs.1–34 and read 47–53 for C6.
2. Import existing connection/variation and exact-check bodies; stage generic
   circular geometry once. Rational reparametrisation preserves all four
   metric potentials and arbitrary differential rotation.
3. C1: vary `nabla_a T^{ab}` directly, ten independent metric amplitudes;
   compare its energy/momentum projections with 8–11.
4. C2: displacement map and EOS; C3: Euler coefficient matrix.
5. C4: rest-space determinant/inverse, Euler integrability and chain 34.
6. C7: the specified sign mutation must give a nonzero inverse defect.
7. C6: static areal metric, recover 48–52, with n² defined by 53.
8. C5: reconstructed variables and scalar energy equation, including the
   antisymmetric-Q term and the force index order. Commit completed groups.

Bars: exact zero only, no sampled/numerical evidence; independent starting
point is conservation, normalisation and the Lagrangian EOS. No background
Einstein equations. STOPs and registered correction branches are the brief's.
RSS estimate 1–3 GiB, cap6 GiB, one kernel, 1200s per identity, wall budget6h.
Every run uses Formosa's watchdog; first class also `/usr/bin/time -l`.
Prelaunch swap used2618.25MiB, unchanged over two observations; latest Jetsam
00:52:06 names clangd as largest process, not a current Wolfram job.

## Reuse search and planned additions

Search commands:
`rg -n 'covD|covariantDerivative|covariantD|nabla|covDerivative|Signature\[|LeviCivitaTensor|connection =|christoffel|duCov|covDer' wolfram -g '*.wl' -g '*.wls' -m 8`
and `rg -n 'bg =|bg=|sourceAssignment|covariant|Levi|Signature|christoffel' wolfram/egal_six_field.wl wolfram/egal_m0_neutral.wl wolfram/egal_m0_general_omega.wl`.
Reuse `egal_m0_general_omega.wl:25` (`sourceAssignment`) and :42 (`exact`),
and execute `egal_six_field.wl:190–194` for the connection and its variation.
Nearest Levi-Civita/velocity-covariant derivative bodies:
`verify_sf_velocity_discriminator.wls:71,77–87,186`; numeric wrappers there
cannot certify an exact identity. Parameterise the held expressions instead
of copying those bodies. No production functions added.
New proof-only wrappers planned: `verify` (timeout/output around imported
`exact`), and source-expression selection for parameterised held assignments.
Any additional proof functions and their nearest bodies will be listed here.

## Scan comparison (initial reading)

PDF rendered with `pdftoppm -f 1 -l 6 -scale-to 2200 -png <source> /tmp/il92`;
p.398 rendered separately for Eq.53. The brief's Eqs.1–33 match the scan so
far. Enlarged Eq.32 confirms **Q^{ba}**, matching the brief; initial small-image
Q^{ab} reading was rejected by the crop. Eq.4 omitted from the transcription
is `[t,phi]^a=0`. Eq.34 will be transcribed in the verified-system entry.

The completed-check ledger follows; full system and symbol map are in
`il92_full_gr_2.md`.

## C1 harness diagnosis

Run `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl C1`:
PID35610, exit1, wall6.06s, CPU4.29s, time RSS246087680B,
watchdog peak226MiB, zero swaps. Geometry cache58477B staged once.
Energy residual0, normalisation residuals0. Momentum residual contained
`metricVelocity[[1]]` etc and emitted `Part::partd`.
Candidates: missing imported-body prerequisite; equation/index mismatch.
Discriminator: the imported covariant derivative explicitly references
`metricVelocity` (`verify_sf_velocity_discriminator.wls:137–138`), which was
unassigned at the call (`egal_il92_full_gr.wl:78`). Importing its existing
`metricVelocity=h.u` assignment fixes the prerequisite, no equation changed.
Registered harness branch; corrected-run evidence follows.

Corrected C1 PID35821: energy0, momentum four zeros, normalisation zeros.
Wall4.04s, CPU0.09s, watchdog224MiB, time RSS94011392B, zero swaps.
The subsequent auxiliary occurrence-count assertion returned-1; candidates
were a missing input versus a counter that ignored derivative occurrences.
It counted only `metric[k][r,theta]` after contractions, not independent
inputs. Replaced it by the exact 10x10 input coefficient-matrix identity.
That identity is100 zeros in PID36284. No physical equation failed.

C1 verdict: PASS. `nabla^a delta T_ab`, the inverse-metric variation and both
connection-variation contractions were evaluated in coordinates using the
existing off-shell divergence bodies (`egal_six_field.wl:721–729`), with
`T_ab=(rho+p)u_a u_b+p g_ab`. Projection residuals for8 and9–10 are respectively
0 and{0,0,0,0}, imposing only `p_,A=-(rho+p)a_A` after differentiation.
The ten input amplitudes have independent identity coefficient matrix;
no symmetry restriction on delta g beyond `h_ab=h_ba`.
Falsifier checked: a nonzero energy/momentum/normalisation residual, absent.

## C2 — displacement and EOS

Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl C23`.
PID36284, exit0, wall2.02s, CPU0.97s, time RSS188809216B; watchdog sampled0MiB
because the kernel finished before its2s sample. Zero swaps.
`IL92_14_15=PASS`, residual{{0,0,0,0},0}; `IL92_14_GAUGE=PASS`, four zeros;
`IL92_13_16_17_18=PASS`, residual0. Inverse uses sigma*gamma!=0.
Lagrangian EOS was expanded directly as
`delta rho=H/(p Gamma)(delta p+xi.dp)-xi.drho`; the displacement brackets
were evaluated with coordinate derivatives (the connections cancel).
Falsifier checked: nonzero inverse bracket or xi.u, absent. PASS.

## C3 — Euler coefficient matrix

Same PID36284/run as C2, not a repeated check. `IL92_19_20=PASS`, four zeros.
The independently linearised Euler row from C1, with the direct Lagrangian
EOS, minus the printed19–20 row is zero under equilibrium3.
Falsifier checked: a nonzero coefficient of arbitrary spatial velocity,
potential or metric force, absent. PASS. Neither rigid rotation nor A=0 used.

## C4 — determinant, inverse, integrability

Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl C47`.
PID37125, exit0, wall2.02s, CPU0.08s; time RSS93913088B, watchdog0MiB
(short-run sampling), zero swaps. Geometry reused, not recomputed.
`IL92_3`, `4_6_7`, `20_KINEMATIC`, `22_23_25_26`, `34`, `33`, `21`, `24`,
`24_MERIDIONAL_SYMMETRY`: all PASS, every displayed residual exactly zero.
Eq34 has five independently evaluated adjacent-difference zeros.
Eq33: `A.eps.dp + eps^{ab}partial_a(p_,b/H)=0` identically; equilibrium3
sets `a_b=-p_,b/H`, hence the geometric chain34 gives33.

The coordinate20 matrix equals
`s q_ab -2i(eps.Omega)_a phihat_b+i phihat_a(eps.w)_b-p_,a A_b/s`.
In an orthonormal rest basis with phihat third, exact3x3 determinant and
inverse residuals are reduced by the single polynomial
`2(Ox wy-Oy wx)-(Ax Py-Ay Px)=0`, derived above. No gradient-component division
or extra equilibrium condition. This proves the full projected4D inverse by
the orthogonal rest/time decomposition, not a4D singular determinant.
Falsifier checked: nonzero geometric link, chain, determinant or inverse
remainder, absent. The final reuse search found the same polynomial-remainder
operation at `egal_six_field.wl:482`; `restReduce` now calls that held source
assignment with a different numerator, divisor and variable list. The earlier
claim that no equivalent existed is withdrawn. New C4/C5 validation below
checks this changed harness, not a different mathematical identity.

## C7 — specified wrong sign

Same PID37125, once. `IL92_C7=PASS wrong inverse rejected`.
Changing `+i gamma q_ac phi^c Omega_,b` to minus changes the rest matrix by
`-2i varpi gamma² phihat_a Omega_,b`. A displayed component of the exact
inverse defect is `-2i varpi gamma² Omega_,x (s²-A.P)/D`, with D from21;
it is not identically zero. No special-point substitution was used.
Falsifier checked: identically zero wrong-inverse matrix, absent.

## C6 — static spherical known answer

Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl C6`.
PID38114, exit0, wall2.03s, CPU1.16s,
time RSS203210752B, watchdog0MiB (short-run sampling), zero swaps.
`IL92_48`–`IL92_52`, `IL92_C6_TIME`: PASS, each residual0.
The known answer uses the paper's rescaled potential
`delta V=delta U/(sigma gamma)`, not this record's V=delta U.
`n²=exp(2(nu-lambda)) A p'` is Eq53 on p.398, a definition only.
Eq48 density was obtained directly from the Lagrangian EOS and reconstructed
displacement, not by inserting28. Eq49 uses only `nu'=-p'/H` from3.
Existing `radiusDerivative`, `radialDerivative`, `jet` bodies were imported
from `egal_six_field.wl:92–95`; no second geometry/connection was staged.
`sphericalPullback` adds substitution/simplification around those existing
jets; nearest `egal_m0_general_omega.wl:70` (`sphericalTensor`) is restricted
to Einstein-tensor perturbations and a TOV EOS, which cannot serve this
arbitrary-stratification fluid check. C6 completed before C5 was launched.
Falsifier checked: any mismatch to48–52 including delta u^t!=0, absent.

## C5 — reconstructed variables and scalar equation

Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl C5`.
PID38709, exit0, wall2.02s, CPU0.08s, time RSS93880320B, watchdog0MiB
(short-run sampling), zero swaps.
`IL92_27=PASS`, three zero differences to `LinearSolve[i M,rhs]` for the
independently derived Euler matrix; the parallel velocity component is fixed
by C1 normalisation. `IL92_28=PASS`, zero difference to the direct Lagrangian
EOS using the reconstructed displacement. `IL92_29=PASS`, definition17.
`IL92_30_31=PASS`, potential-channel residual0; `IL92_32=PASS`, independent
projected-force and metric-trace channel residual0. These are differences
from C1's energy variation, not consistency substitutions of30–32.
Q entries were left arbitrary except spatial projection and meridional
symmetry, so their first coordinate derivatives remain unrestricted.
Eq33 is used precisely to set `Q^{r theta}=Q^{theta r}`. The remaining
antisymmetric first-derivative term has only the Killing-plane component;
`phihat^a partial_a V=i(m+s u_phi)V/(varpi gamma)` yields the last term31.
The alternative32 index order has nonzero defect
`F.(Q-Transpose[Q]).P`; the script prints its exact polynomial numerator.
Thus the scan's `-Q^{ba}F_a p_,b` reading passes and `Q^{ab}` fails.
Falsifiers checked: nonzero reconstruction or either scalar-equation channel
residual, absent; a vanishing wrong-index defect, absent.

All C1–C7 groups completed. Printed equations as transcribed need no correction.
No numerical substitution was used. A final combined-driver validation remains:
it checks section-state interaction, individual equation PASS labels, the
unknown-group refusal, and deletion of the temporary cache. This is the
cheapest check of the newly assembled default entry point, not a new identity
or parameter sweep. Independent derivation audit is dispatcher's harvest work.

Combined-driver validation PID39982 passed all groups, exit0, wall4.06s,
time CPU0.11s, watchdog220MiB, time RSS93814784B, zero swaps; cache deleted.
Unknown-group refusal PID39903: expected exit2, `IL92_REQUEST=FAIL unknown
check group`, wall2.03s, time CPU0.91s, time RSS188710912B, watchdog0MiB.
The subsequent reuse review also parameterised the existing scalar
log-gradient source (`verify_sf_velocity_discriminator.wls:68`) into `grad`,
instead of keeping a second derivative-array body. Only rank-one covariant
`div` has no equivalent symbolic body among the searched sources.
The first cache had already been deleted; validating these necessary reuse
changes requires a fresh cache in the final one-invocation reproduction.

## Final verdict table and reproduction

| Identity | Verdict | Exact residual | Script section |
|---|---|---|---|
|1,2,5 setup;11 normalisation|PASS|0 in all components|C1 / `1_2_5_11`|
|3,4,6,7|PASS|0|C4 / `3`, `4_6_7`|
|8|PASS|0|C1 / `8`|
|9,10|PASS|{0,0,0,0}|C1 / `9_10`|
|12|INPUT / UNVERIFIED|not a fluid identity|explicit end-of-script status|
|13–18, displacement gauge|PASS|0|C2 / `14_15`, `14_GAUGE`, `13_16_17_18`|
|19,20|PASS|{0,0,0,0}|C3 / `19_20`|
|21|PASS|0 modulo33|C4 / `21`|
|22,23,25,26 definitions/projectors|PASS|0|C4 / `22_23_25_26`|
|24 inverse and meridional symmetry|PASS|3x3 zero;0 modulo33|C4 / `24`, `24_MERIDIONAL_SYMMETRY`|
|27–29|PASS|0|C5 / `27`, `28`, `29`|
|30,31|PASS|0|C5 / `30_31`|
|32|PASS|0; alternative order nonzero|C5 / `32`, `32_INDEX`|
|33,34|PASS|0; five adjacent differences0|C4 / `33`, `34`|
|48–52, delta u^t|PASS|0|C6 / numbered labels, `C6_TIME`|
|specified20 sign mutation|REJECTED as required|nonzero counterterm above|C7|

Final command (also the rebuild recipe):
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_il92_full_gr.wl all`.
PID41154, exit0: `IL92_C1=PASS` through `IL92_C7=PASS` in the registered order,
`IL92_CACHE=DELETED`. Wall6.10s, time CPU0.16s, watchdog peak215MiB,
time maximum RSS93831168B, zero swaps. New cache56806B, deleted at completion.
time(1) values describe the wrapper's accounting; watchdog values describe
the sampled process tree. A sampled0MiB is not a zero-memory claim.
All runs' peaks and PIDs are recorded above; maximum observed time RSS
246087680B and maximum sampled tree226MiB. No6GiB cap approached.
Final `sysctl vm.swapusage`: used2594.25MiB, down from2618.25MiB.
`ps -p 35610,35821,36284,37125,38114,38709,39903,39982,41154 -o pid=,rss=,comm=`
returned no rows. `pgrep -x WolframKernel` returned41632, a different lane's
kernel, left untouched. No owned kernel remains. No .mx remains for this lane.
`git diff --check` passed. The required `git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'` returned no blobs.
No HANDOFF, branch, worktree, shared source or concurrent-lane file changed by
this lane. No push. Independent harvest audit remains dispatcher-owned.
