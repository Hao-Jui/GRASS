# Full-GR boundary lane B — 2026-11-15

Start HEAD `ec4aba77615de0b36ed5f0a60acd02c3a3fb41a9`, branch `dev`.
Accepted continuation; ownership: this record/chunks and
`wolfram/egal_fullgr_boundary.wl` only. No HANDOFF edit; dispatcher owns it.
Contract: `fullgr_contract.md` at start HEAD, including its amended local
nonsingularity and induced-metric/extrinsic-curvature matching scope.

## Plan, registered before implementation

1. B1: import the existing IL rest-space matrix/inverse; factor its
   determinant and symmetric meridional block. Uniform rotation first;
   general root sign criteria second. Compare only closed-form limits.
2. B2/B6/B7 together: inward proper-distance surface expansion with symbolic
   N>0, smooth nonzero effective gravity and noncharacteristic normal;
   retain the metric force. Trust B2 only after the spherical known answer;
   reject the other Frobenius branch by its pressure/displacement limit.
3. B3: derive general-m axis/centre orders through Cartesian helicities;
   cite the existing m=0 table rather than repeat it.
4. B4: reverse the previous record's frequency convention; add m and the
   first dragging term in the far-zone wave/eikonal, not an exterior map.
5. B5: write displaced induced-metric/extrinsic-curvature matching with
   B2's normal displacement; coordinate/gauge interpretation belongs to G.

One fresh kernel per completed step (B2/B6/B7 share one), no geometry engine
or cache needed: the new work is local rest-frame and asymptotic algebra.
Exact zeros or displayed nonzero counterterms only; no numeric samples.
Stops: B6 failure after B1/B2 prerequisites, memory cap, wall budget; finish
ruling-independent work first. Harness failures have the registered repair
branch. No branch creation, push, helpers, production functions, or numerics.
Budget 6h from 2026-11-15 18:55 UTC; per-identity 1200s; own kernel <=4GiB.
Estimate <=1.5GiB from the recorded 1438MiB class maximum; actual algebra is
small finite matrices/series. First invocation of each class uses time -l.
Preflight: swap used2594.25MiB; newest Jetsam 2026-11-15 00:52:06, largest
process clangd. Other lanes' kernels are never terminated by this lane.

## Reuse and settled inputs

Searches (executed):
`rg -n 'surface|Frobenius|indicial|outgoing|helicity|spin.weight|Darmois|extrinsic|Lambda' wolfram records/qnm -g '*.wl' -g '*.md' -m 12`
and `rg -n 'Frobenius|indicial|spin|helicity|extrinsic|Darmois|surface|Sommerfeld' wolfram -g '*.wl' -g '*.wls' -l`.
Read `HANDOFF.md` 2026-11-15 entries and project memory standing verdicts.
No previously closed approach is reopened. Curved outgoing zero-frequency
boundedness stays conditional (`m0_general_omega_exterior.md:35-60`).

Functions added: **none planned**. Import `sourceAssignment` and `exact`
from `egal_m0_general_omega.wl:25,42`; import the IL rest-space algebra and
`restReduce` from `egal_il92_full_gr.wl:166-193`, using held expressions.
Nearest surface-power calculation `egal_m0_neutral.wl:102-105` integrates a
neutral equilibrium density column, not the dynamic normal ODE; it cannot
supply the surface indicial polynomial. New proofs are expressions, no new
function body. No connection/variation needs recomputation.

Already settled: IL15,20,21,24,27-32 and spherical48-53:
`il92_full_gr.md:91-185`, `il92_full_gr_2.md:66-130`; scanned pp.394-398
re-read from the existing `/tmp/il92-{3,4,6,7}.png` render of the supplied PDF.
m=0 axis/centre `m0_general_omega_boundary.md:44-64`; outgoing/count
`:116-146`; matching principle `:93-107`. Only extensions are derived here.
Conventions: H=rho+p, K=p Gamma, V=dV=delta p/H, s=gamma sigma,
sigma=omega+m Omega, P_a=D_a p, w^a=IL vorticity, O^a=IL angular-velocity
vector (distinct from rotation scalar Omega), F_a=delta F_a, D=det M on
u-perp. Eq33 and Euler equilibrium are verified inputs, not new assumptions.

## B1 — criteria to be checked

No claim of global mode existence, coupled ellipticity, or target-branch
placement at finite rotation follows from a local scalar determinant.
The assertion that a nonreal frequency always removes real spatial singular
loci is tested, not assumed; an unstable stratification can have nonreal roots.

Harness attempt1: B1 PID56660, exit2, `SOURCE_ASSIGNMENT=FAIL epsilon4 count=2`;
also a `RuleDelayed::rhs` warning in delayed-body import. Candidates: duplicate
held inventory assignment versus physical epsilon mismatch; discriminator is
the selector's exact count2 before any identity executes. Cause:
`egal_fullgr_boundary.wl:22` appended all IL source, including its later
epsilon4 simplification, alongside the original epsilon4 assignment. Restrict
the imported IL inventory to rest-prefixed assignments. The delayed import
at :29-31 substituted a nested pattern into its RHS; capture/release the
whole existing assignment instead. Equations and bars unchanged.
Command `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B1`.
Wall2.05s, CPU0.08s, launcher RSS93880320B, watchdog0MiB (short-run sample
miss), swaps0. No physical identity was tested by this failed harness.

## B1 result — exact local exclusion, not a full-target guarantee

Write B=A.P, C=2(w.A)(O.P), S=B+2O.w, and
`P4(s)=s^4-S s^2+C`. Eq21 gives `D=P4/s`, `Lambda=s^4/P4`.
The IL reduction requires finite timelike gamma, H,K nonzero in the open
fluid, **s!=0 and P4(s)!=0**. s=0 is excluded separately: multiplying by s
does not legitimise the displacement inverse15 or the A/s term20 there.
There can be compatible special data at a pole; uniqueness of reconstruction
for arbitrary (V,h) fails. The four-dimensional determinant is always zero
because u is a null direction of M; only the three-dimensional rest determinant
is relevant (`il92_full_gr_2.md:82-100`).

Uniform rotation: definitions22-23 give w=2O exactly, including frame dragging.
Thus kappa²=2O.w=w.w>=0 in the positive rest metric. For A=0,
`D=s(s²-kappa²)`, `Lambda=s²/(s²-kappa²)`.
In an orthonormal meridional basis parallel/perpendicular to w,
`Q_mer=diag(1/s,s/(s²-kappa²))`. Hence Eq30's real meridional principal part
H Q_mer is elliptic for `|sigma|>kappa/gamma`, hyperbolic for
`0<|sigma|<kappa/gamma`; the endpoints are poles, not regular parabolic
operators. If kappa=0, every real s!=0 is elliptic. This is the scalar fluid
row with h held independent, not lane G's coupled mixed-order symbol.

For A!=0 or differential rotation, Eq33 makes Q_mer symmetric and gives
`det Q_mer=s²/P4(s)`. For real s!=0: elliptic if P4>0, hyperbolic if P4<0;
P4=0 is excluded. Put `x_±=(S±sqrt(Delta))/2`, `Delta=S²-4C`.
Real nonzero frequency poles are precisely positive real x_±, with
`sigma=±sqrt(x_±)/gamma`. The polynomial has only real s roots iff
`Delta>=0, S>=0, C>=0` (zeros included; s=0 still excluded separately).
If Delta<0 there are nonreal roots; if a real x is negative its s roots are
pure imaginary. These are pointwise sign criteria, with no stability assumption.
For Delta>=0 the hyperbolic set is `x_-<s²<x_+`, intersected with s²>0;
for Delta<0 P4>0 on the real axis. Equal roots do not give a hyperbolic window.

Uniform A!=0: Eq33 implies A parallel P whenever P!=0. Define
`kpar=(w.P)^2/(P.P)>=0`, `kperp=w.w-kpar>=0`; then C=B kpar and
`Delta=(B-kappa²)^2+4B kperp=(B+kappa²)^2-4B kpar`.
For B>=0 this is nonnegative and both x roots are nonnegative. For B<0,
C<=0 and Delta>=0, but a negative x root is possible (strictly present if
kpar>0); no unconditional real-root assertion survives. P=0 gives B=C=0.
For differential rotation with A=0, Eq33 only enforces O parallel w;
`kappa²=2O.w` can be negative. Real nonzero poles exist only when it is
positive; negative kappa² gives imaginary roots. Shear therefore cannot be
treated as just a Doppler shift. With A!=0 use S,C,Delta above.

Closed-form comparisons, |m|<=5:

- Slow rotation, any f/p/quasi-radial branch with nonzero spherical frequency
  omega0: s=gamma omega0+O(Omega), kappa=O(Omega); the A=0 branch lies outside
  the shrinking inertial window for sufficiently small rotation. A spherical
  neutral radial mode omega0=0 is excluded from this argument.
- Newtonian rigid rotation: gamma->1, w->2 Omega along the rotation axis,
  so the window is 0<|sigma|<2|Omega|. At inertial neutral omega=0,
  sigma=m Omega: |m|=1 is hyperbolic, |m|=2 is exactly a determinant pole,
  |m|=3,4,5 are elliptic. This is a local Newtonian limit, not a prediction
  of a full-GR branch frequency or of where neutrality occurs.
- m=0: s=gamma omega, so omega!=0 avoids corotation even with shear, but
  can still meet determinant poles or the inertial window. omega=0 makes
  the scalar displacement reconstruction singular. No regular omega=0
  displacement follows by cancelling omega in15.

Finite-rotation f/p/quasi-radial branch locations, including their approach
to mass shedding and relativistic m=2 neutral placement: **UNVERIFIED**.
The local criteria answer admission; the brief supplies no backgrounds or
closed-form dispersion relation that could settle these global placements.

Nonreal omega: if all local roots in sigma are real and Im omega!=0, there
is no real spatial locus s=s_j. Near a simple root, with s_j fixed locally,
`Q=Nmat(s_j) s_j/[P4'(s_j)(s-s_j)]+O(1)`,
`P4'=4s³-2S s`. Thus the generic resonance scale is inverse distance to the
root, at least gamma|Im omega| in s; a small imaginary part is no uniform
conditioning guarantee. Multiple roots require their actual Laurent order;
matrix-numerator cancellation can lower the scalar denominator order.
At s->0 a rigid barotrope has Q_parallel=1/s and xi_parallel proportional
to 1/s² for generic forcing. Shear adds the explicit 1/sigma in15.

**Replacement of the brief's unconditional complex-frequency sentence:**
only the real-root case excludes real-position poles. Exact counterexample:
O=w=0, P=(1,0), A=(-a,0), a>0 gives `D=s(s²+a)` and D=0 at s=i sqrt(a).
It obeys Eq33 and is an allowed locally unstable stratification; at that
nonreal frequency the real-position reduction is singular. No assertion of
background stability or global equilibrium existence is inferred from this
local example. The cold rigid barotrope has real roots and avoids this defect.

Falsifiers checked: nonzero determinant/inverse-block/type-factor residual,
failure of w=2O, or disappearance of the unstable counterexample. All absent.
Command as above, corrected PID56831, exit0, `BOUNDARY_IDENTITIES=11 ... PASS`;
every residual0, including the full2x2 eigenvalue difference. Counterexample
output `D=ss*(aa+ss^2)`. Wall2.03s, CPU0.07s, launcher RSS93831168B,
watchdog0MiB (kernel shorter than2s sample), swaps0. No new function added.
