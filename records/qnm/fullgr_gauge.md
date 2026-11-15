# Full-GR gauge derivation — 2026-11-15

Lane G, branch `dev`; execution start HEAD
`fc219059d3251b00765f0d9544a0b55021b9246d` (accepted brief start `3f05190`).
Only `wolfram/egal_fullgr_gauge.wl` and this record's numbered chunks change.
No helpers/agents, production functions, numerics, boundary prescriptions,
explicit Einstein components or Bianchi derivation. HANDOFF belongs to dispatcher.

## Registered execution plan

G1–G5, once, in one sequential kernel invocation. Stage the existing IL92
rational circular geometry once through held-source imports, then reuse its
connection, metric-force, displacement, EOS and rest-space inverse bodies.
G1: direct Lie metric/velocity/scalar changes; exact force, Euler, displacement,
EOS and energy checks. Reuse verified IL27–32 equivalences for reconstruction
and scalar-equation covariance; do not expand derivatives of the rational Q.
G2: mixed-order symbol and gauge rank, with general m frozen in coefficients.
G3: gauge/subsidiary vector operator; ASSUMED (lane E) conservation source.
G4: compare quotient counts with the existing spherical known answer.
G5: remove trace reversal once; display determinant change and ellipticity.
G6 only upon a gauge-specific failure in G2/G3; intrinsic fluid singularities
are not repaired by a coordinate gauge. SF98 is refuted, not a candidate.

Bars: exact symbolic zero or displayed nonzero counterterm; no sampling.
STOP: known-answer failure after prerequisites, RSS cap, six-hour wall budget.
Harness/convention failures and contract counterterms follow the registered
correction branches; equations/bars stay fixed. No speculative reruns.

Reuse search (executed before edits):
`rg -n 'Lorenz|subsidiary|gauge|trace.revers|principal|sourceAssignment' wolfram -g '*.wl' -g '*.wls' -l`;
`rg -n 'covUCov =|covH =|covMetricVelocity =|gradLogUt =|metricVelocity =|azimuthUnit =' wolfram/verify_sf_velocity_discriminator.wls`;
`rg -n 'covariant|divergence|principal|traceReverse|lorenz' wolfram src /Users/horay/ptmp/Formosa/developer -g '*.wl' -g '*.wls' -g '*.cpp' -g '*.hpp' -g '!build' -l`.
Functions added: **none planned**. Import `sourceAssignment`/`exact` from
`egal_m0_general_omega.wl:25,42`; import `verify`, `grad`, `div`, `restReduce`
from `egal_il92_full_gr.wl:48,54,55,188`. Execute connection/variation bodies
`egal_six_field.wl:190–194`, derivative bodies
`verify_sf_velocity_discriminator.wls:137–141,186`; no second geometry engine.

Existing results cited, not re-derived: m=0 Lorenz metric determinant
`-P^10/1024`, rank4 (`m0_general_omega.md:180–182`); spherical physical polar4,
axial2 (`m0_general_omega_boundary.md:66–73`); IL inverse and equivalence of
27–32 with Euler/EOS/energy (`il92_full_gr.md:148–181`, `_2.md:79–130`).
Frequency map on reuse: old `s=-i omega_there=i omega_here`; this record's
`s=gamma(omega+m Omega)` is IL92's comoving frequency without an i.

Scan pp.393–395 read as images; Eq10, 15, 19–21, 27–32 match the existing
record, including Q^{ba} in32. Source PDF remains outside Git.
Contract changed concurrently to `ec4aba7`: matching now concerns induced
metric/extrinsic curvature and nonsingularity is an algebraic local criterion;
no lane-G conflict with those amendments.

Resource estimate: kernel baseline ~0.2GiB plus history/64-entry connection
and derivative arrays, expected <=1.5GiB (prior job-class peak1438MiB), cap4GiB;
one own kernel, three lane caps total12GiB <20GiB. Preflight swap2594.25MiB;
latest Jetsam 2026-11-15 00:52:06, largest process clangd, no current kernels
at first inspection. Every invocation uses Formosa watchdog and time -l;
each identity timeout1200s, HistoryLength0, ClearSystemCache per section.

Results and exact commands follow after execution.

## Harness correction before G1

Run1 command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_gauge.wl all > /tmp/grass_fullgr_gauge_run1.log 2>&1`.
PID57882, exit2, `FULLGR_GAUGE_IMPORT=FAIL setup`, no geometry/identity run.
Wall2.02s, CPU0.87s, time RSS190791680B; watchdog sampled0MiB (job shorter
than its2s polling interval), swaps0, machine swap2578.25MiB unchanged.
Candidates: held sourcePath-start pattern did not match; shared importer flag
was reset by the imported source. Discriminator command:
`rg -n '^importing=False|If\[importing|sourcePath=' wolfram/egal_fullgr_gauge.wl wolfram/egal_il92_full_gr.wl`.
Cause: original gauge lines16–20 used `importing`; the next imported assignment
`egal_il92_full_gr.wl:16` sets it False, preventing the setup from being read.
Revised that harness flag to `gaugeImporting`; keep the corrected harness.
No mathematical assertion failed. `ps -p 57882 -o pid,ppid,rss,etime,command`
returns header only (own kernel exited). No helper function added.

Run2 same command with output `/tmp/grass_fullgr_gauge_run2.log`: PID58166,
G1–G4 pass; G5 determinant fails with old placeholders `aa,bb,cc,om` in the
printed residual. Geometry staged57233B once. Exit1, wall4.04s, CPU3.09s,
time RSS188743680B; watchdog185MiB, swaps0, machine swap2578.25MiB unchanged.
Candidates: determinant formula wrong; held input bg not parameterised.
Discriminator: residual explicitly contains those four free placeholders,
whereas the selected inverse uses `gam,ang,warp,rot,mer`; source search
`rg -n 'bg =|bg=' wolfram/egal_six_field.wl` finds bg's assigned matrix at853.
Cause: original `egal_fullgr_gauge.wl:177–178` used `bg->g`; the left-hand side
evaluated to bg's OwnValue before matching the held symbol. Replace the input
rule with local Block bindings and add refusal of unconverted placeholders.
Keep this revision; no determinant formula or other mathematical bar changed.
G1–G4 already provide the needed diagnostic; final short invocation checks
the corrected assembled driver and its G5 mutation, not extra identities.

## G1 — transformation and fluid covariance: PASS

Notation: `H=rho+p`, `K=p Gamma`, `s=gamma(omega+m Omega)`, `M=Q^-1` on
u-perp, `v=q.delta u`, `C_b=nabla^a bar h_ab`. All transformations below
add a pure gauge solution; background coefficients are held fixed.
Let `hZ_ab=2 nabla_(a z_b)`, `uZ^a=(L_z u)^a`, `vZ=q.uZ`.
For arbitrary four amplitudes `z^a(r,theta) exp(i omega t+i m phi)`,

\[
 h'_{ab}=h_{ab}+h^Z_{ab},\quad
 V'=V+Z_V,\quad Z_V=\frac{z^a\nabla_ap}{H}=-z^aa_a,
\]
\[
 \delta u'^a=\delta u^a+\mathcal L_z u^a,\quad
 \delta\rho'=\delta\rho+z^a\nabla_a\rho,\quad
 \delta p'=\delta p+z^a\nabla_ap,\quad
 \xi'^a=\xi^a-q^a{}_bz^b.
\]

Last equality uses IL15's fixed `xi.u=0`; equivalently `xi->xi-z` up to an
arbitrary displacement along u, which IL14 cannot see. IL15 requires s!=0.
V is **not gauge invariant**. The reconstructed combination
`V_L=V+xi^a p_,a/H=Delta p/H` is invariant; so is `delta rho+xi.drho`.
The scalar transformation extends without dividing s, even where the chosen
IL15 reconstruction ceases to exist; no singular-limit claim is made there.

The induced Eq10 force shift is `F'_a=F_a+FZ_a`, with the compact exact law

\[
 F^Z_a=\mathcal K_a(v_Z)-q_{ab}\mathcal L_z a^b
              -q_a{}^b h^Z_{bc}a^c,\qquad
 \mathcal K_a(v)=q_{ab}u^c\nabla_cv^b+v^c\nabla_cu_a.
\]

Direct insertion of hZ into the imported Eq10 body minus this expression is
`{0,0,0,0}`. No equilibrium, Einstein equation, A=0 or rigid rotation used.

To test Eq19 without inconsistent pressure-Hessian replacements, retain the
background fluid Euler residual `E_a=H a_a+p_,a` and define
`bZ=(1/K+1/H) Z_V+i A.vZ/s`. The driver verifies the off-equilibrium identity

\[
 iM_{ab}v_Z^b+q_a{}^b\nabla_bZ_V+H A_aZ_V-F^Z_a
 =\frac{q_{ab}\mathcal L_z E^b+q_a{}^b h^Z_{bc}E^c}{H}-b_Z E_a.
\]

Difference is exactly four zeros. Thus the transformation is covariant in
the differential ideal E=0, nabla E=0; the displayed right side is the
counterterm when the supplied background is not an equilibrium.
This tests differential rotation and A!=0, rather than silently imposing
four arbitrary metric potentials as an Einstein-fluid solution.

For27, reuse the IL inverse Q.M=q and check its action on the transformed
Euler forcing in the existing rest basis: three zeros, modulo the existing
integrability polynomial33. The parallel velocity channel is fixed by
`2 u.uZ+u.hZ.u=0` (exact0). For28, the verified IL28=16/EOS equivalence plus
direct substitution gives `rho16[Z_V,vZ]-z.drho=0`;29 gives `H Z_V-z.dp=0`.
IL15 gives `xiZ+q.z={0,0,0,0}`. No new inverse or geometry body.

Write the left operator of30 as `L_V`. The Eq32 force changes by

\[
 \mathcal F'=\mathcal F+\mathcal F_Z,\qquad
 \mathcal F_Z=-\frac{sH}{2}q^{ab}h^Z_{ab}-H^2 A_aQ^{ab}F^Z_b
 +\nabla_a(HQ^{ab}F^Z_b)-Q^{ba}F^Z_a\nabla_bp.
\]

`L_V Z_V-F_Z=0` follows through the **existing verified** IL C5 identity
`L_V V-F=energy/I` after27–29, not by a new expansion of geometric Q jets.
The direct pure-gauge energy used on its right,
`u.d(z.drho)+vZ.drho+H div(vZ)+H u.d(q:hZ)/2`, is exactly0.
This checks30/32 covariance using the already established31/32 index order;
it does not claim a second independent derivation of IL C5.

Falsifiers checked: any nonzero displayed transformation residual; a force
law requiring rigid rotation/A=0; a nonzero pure-gauge energy. All absent.
Scope: H,K,s,D!=0 on a regular patch for the reconstructed system, background
fluid equilibrium for19/27/30; no Einstein equation needed for G1.

Run3 corrected-driver command (run4 in the next chunk is final validation):
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_gauge.wl all > /tmp/grass_fullgr_gauge_run3.log 2>&1`.
PID59868, exit0; `G1=PASS`, `G2=PASS`, `G3=PASS`, `G4=PASS`, `G5=PASS`,
`FULLGR_GAUGE_DONE=PASS`, `FULLGR_GAUGE_CACHE=DELETED`.
Wall4.04s, time-reported CPU0.09s, time RSS93863936B; watchdog183MiB;
kernel MaxMemoryUsed79392816B; swaps0, machine swap2578.25MiB unchanged.
Run3 reused run2's uniquely named geometry cache and deleted it after G5.
The original all-groups command rebuilds/stages it once from an absent cache.
All eight G1 check groups print exact zeros. Script introduced with G1 also
contains the completed G2–G5 checks; their results are committed separately.

Continue at [G2/G3](fullgr_gauge_2.md), then [G4/G5 and end report](fullgr_gauge_3.md).
