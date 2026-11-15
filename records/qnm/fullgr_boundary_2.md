# Surface and spherical known answer — 2026-11-15

Continuation of `fullgr_boundary.md`; B2/B6/B7 share one exact local check.
Prerequisites B1 passed. New proof functions: none; imported IL rest inverse
and checker as in the first record. No metric force is set to zero in the
surface calculation. In the spherical IL48-53 comparison only, their printed
Cowling sector is cited from the existing verified C6 result; F is then
retained explicitly in the full-GR surface extension below.

## B2 assumptions and expansion to check

x>=0 is inward proper distance to a smooth surface, n=grad x inward unit
normal, y tangential coordinates, H=h0(y)x^N[1+o(1)], h0>0, N>0.
The leading power and its first differentiated asymptotic are assumed; an
arbitrary o(1) with uncontrolled derivatives is insufficient for Frobenius.
Effective gravity g>0, P_a=H g n_a[1+o(1)], finite timelike gamma, and s,D
nonzero at the surface. Require qnn=Q^{ab}n_a n_b!=0. Regular h and its
one-sided first derivatives make F_a from IL10 finite; require x D_n F_a->0
and finite tangential derivatives in the regular frame. The metric trace
q^{ab}h_ab is finite. This permits integrable h''=O(x^{N-1}) when 0<N<1;
bounded second metric derivatives are not required.

Cold barotrope: K=H dp/drho, A=0. Let W_a=D_a V-F_a throughout.
IL10 is retained verbatim:
`F^a=-q^{ab}u^c D_c(h_bd u^d)+(1/2)q^{ab}u^c u^d D_b h_cd-(u^c u^d h_cd)a^a`.
Its contribution to the normal/tangential flux is of the same leading
surface order as D V; it cannot be discarded when imposing the surface row.

Harness attempt1 PID57665: the nine B2 prerequisite identities and first
three B6 identities are0; `B6_SPHERICAL_SURFACE_PRESSURE` was not evaluated
as an algebraic difference. Candidates: inward/outward sign map versus
replacement precedence. Discriminator: `ReplaceAll::reps` displays a sum
inside the rule list, before simplification. Cause:
`egal_fullgr_boundary.wl:106-107` lacked parentheses around the replaced
left expression; the following subtraction entered the rules. Parenthesise
that expression; no known-answer equation or sign changed. Registered harness
repair, not a failed physical B6 check. Command for all surface attempts:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B2B6B7`.
Attempt1 exit1, wall2.02s, CPU0.07s, launcher RSS93896704B, watchdog0MiB
(short-run sample miss), swaps0. Preflight swap2578.25MiB, down from B1.

## B2 result — cold barotrope, all N>0

Hydrostatic equilibrium and the EOS give, at fixed y,
`p=h0 g x^(N+1)/(N+1)[1+o(1)]`,
`c_s²=dp/drho=g x/N[1+o(1)]`,
`K=h0 g x^(N+1)/N[1+o(1)]`, Gamma->(N+1)/N.
Lambda=Lambda0+o(1)=s0³/D0+o(1), Q=Q0+o(1), both finite away from B1 poles.
`Psi=H²s/K=(N h0 s0/g)x^(N-1)[1+o(1)]`.
Thus Psi diverges for 0<N<1, is finite for N=1, and vanishes for N>1;
its ratio to H has the universal simple pole Ns0/(g x). H=0 is a regular
singular boundary of the scalar equation, not an invertible interior point.

Using the correct Eq32 index order, Eq30 with A=0 is exactly
`D_a(H Q^{ab}W_b)-P_a Q^{ab}W_b+(Hs/c_s²)V+(sH/2)q^{ab}h_ab=0`.
This equality follows by collecting the cited30/32, including F, not by a
Cowling substitution. Principal coefficients are H Q^{AB}=O(x^N);
the first-derivative normal flux coefficient is
`N h0 x^(N-1) Q0^{nb}+o(x^(N-1))`; the separate pressure-gradient term is
`-H g n_a Q^{ab}W_b=O(x^N)` for a regular branch. Killing derivatives and
frame/connection terms are lower order. The metric force has leading source
`N h0 x^(N-1)Q0^{nb}F_b`; the metric trace source is O(x^N).
After division by H, the leading equation is
`Q^{nb}(D_b V-F_b)+(s/g)V=0` at x=0.

Indicial polynomial: `qnn a(a+N-1)=0`; roots0 and1-N.
The regular branch is `V=V0(y)+x V1(y)+o(x)`, with
`qnn(V1-F_n)+Q^{nI}(D_I V0-F_I)+(s/g)V0=0`.
I includes the finite Killing-plane Fourier derivative as well as surface
meridional derivatives, so m is retained. V0 is free surface amplitude data;
V1 is determined by this compatibility relation, not free Neumann data.

For uniform rotation IL15+27 gives exactly
`xi^a=Q^{ab}(D_b V-F_b)/s` (the normalisation term along u is projected out).
All components are finite on the regular branch. The compatibility relation
implies `xi_n=-V0/g` and
`Delta p=H[V+(g/s)Q^{nb}(D_b V-F_b)]`, with its bracket->0.
The shape displacement is therefore reconstructible from (V,h), including
the force in the derivative form, provided the B1 and qnn exclusions hold.
It is not an additional independent field in this local regular branch.

Literal Delta p->0 is automatic for any finite V,xi because H->0. The
nontrivial statement is the regular limit Delta p/H->0, equivalently the
displayed force-dependent Robin relation. When solving the singular scalar
row, selecting the regular branch enforces it automatically; it is not a
second independent boundary condition. Imposing only H=0 in Delta p loses
this selection. One regular surface coefficient replaces the two normal
local ODE coefficients; this count proves neither global solvability nor a
complementing condition. For N<1 Eulerian delta rho~x^(N-1) may diverge
integrably because the surface moves; this alone does not make xi divergent.

For a rigid barotrope
`qnn=[s²-(w.n)²]/[s(s²-w.w)]`. Characteristic-normal failure is therefore
`s²=(w.n)²`, with B1 poles already excluded; it can occur inside the inertial
window. At such a point the normal indicial coefficient vanishes and the
above Robin solution for V1 is unavailable. No local extension is claimed.

## B6 — known answer before accepting B2

No new spherical geometry: set w=O=0 in the imported rest matrix.
In static areal radius R, s=omega e^-nu and
`B=e^-2lambda A_R p' = e^-2nu n²`,
`n²=e^{2(nu-lambda)} A_R p'` (IL53). Thus
`D=omega e^-3nu(omega²-n²)`,
`Q^{RR}=omega e^{nu-2lambda}/(omega²-n²)`, and the two orthonormal
tangential eigenvalues are1/s. At omega!=0 the only possible determinant
pole is omega²=n² for A!=0; A=0 gives n²=0 and D=s³, no nonzero pole.
The zero-frequency displacement exclusion remains; it was not erased.

The force-inclusive radial displacement is
`xi^R=e^{2(nu-lambda)}[V'+H A_R V-F_R]/(omega²-n²)`.
At F=0 it gives IL49 and the EOS gives48, with the existing rescaling
`V=s deltaV_paper` (`il92_full_gr.md:142-159`); angular50-51 and A52 are
already verified there. We cite those checks instead of repeating their body.
The new spherical surface check retains F_R: for A=0,
`Delta p/H=V+(p'/H)e^{2(nu-lambda)}(V'-F_R)/omega²`.
Using inward x, `p'/H=-g e^lambda`, `D_x=-e^-lambda D_R`,
this becomes `V+(g/s²)(V_,x-F_x)`, exactly B2 with Qnn=1/s.
The regular relation `V_,x-F_x=-s² V/g` makes it0. This is the standard
spherical polar free-surface condition Delta p=delta p+xi^R p'=0;
no spherical metric gauge or Einstein equation was assumed in proving it.

All five B6 differences0, so B2 is accepted under its stated assumptions.
A nonzero valid algebraic B6 residual after the harness repair would have
triggered STOP; none occurred. Scope is the regular smooth polar surface,
not a density jump or a surface layer.

## B7 — nonregular branch rejected, including N<1 and N=1

For N!=1 take `V=C x^(1-N)`, C!=0. Finite F cannot cancel its normal
derivative. Leading terms:
`xi_n=C qnn(1-N)x^-N/s`,
`Delta p=h0 C[x+g qnn(1-N)/s]+o(1)`.
Thus xi diverges for every N>0, while Delta p tends the displayed nonzero
constant under qnn,s,g!=0. For 0<N<1 the potential itself stays finite;
bounded V alone is an inadequate boundary test. For N=1 the second branch
is `V=C log x`; `xi_n=C qnn/(s x)` and
`Delta p->h0 g qnn C/s!=0`. Regular finite F and finite metric trace cannot
remove either leading counterterm. Resonant subleading logarithms do not
change these leading exclusions. This is a wrong Frobenius branch test,
not a sign mutation or an unphysical numerical sample.

## Changes from differential rotation or A!=0

A=0 with smooth differential rotation: H,K,Psi surface powers and the normal
Robin relation are unchanged, using the appropriate nonsingular Q. Eq15
adds shear to the full displacement:
`xi^a=[q^a_b-i q^a_c phi^c D_b Omega/sigma]Q^{bd}(D_d V-F_d)/s`.
The added vector lies in the Killing plane, hence has zero meridional normal
component. It is finite for finite shear and sigma!=0. B1's sign/root
criteria and qnn!=0 must still hold; no shear stability is assumed.

N and H alone do **not** fix a stratified surface. A conditional leading
class makes the difference explicit: uniform rotation, `K=beta H x[1+O(x)]`,
beta!=0, `H A_n=a0/x+O(1)`, `a0=N-g/beta!=0`, tangential H A finite.
For the displayed aligned leading model let Q0 be the cold finite inverse,
`t=g a0/(s x)`; one rank-one inverse update gives exactly
`Q=Q0+t(Q0 n)(n Q0)/(1-t Q0nn)`.
When Q0nn!=0, Lambda=O(x), Qnn=-s x/(g a0)+O(x²), normal row/column O(x),
and the limiting tangential block is `Q0-(Q0 n)(n Q0)/Q0nn`.
All three apparent leading Psi terms cancel:
`Psi/(H/x)=s/beta+s a0/g-Ns/g=0`; hence Psi=O(H) for this smooth class.
The normal principal coefficient becomes O(x^(N+1)), tangent O(x^N), and
the indicial roots are0,-N, from `[-s/(g a0)]a(a+N)`.
The regular branch has finite full displacement from
`xi=Q(DV+H A V-F)/s`; its normal limit is again -V/g. F is retained, although
its normal contribution is now O(x). The other branch V=C x^-N gives
`Delta p->h0 C N/a0!=0` and divergent xi. The exact inverse, Psi cancellation,
indicial polynomial and both pressure/displacement relations are checked.
Finite subleading stratification changes subsequent coefficients. If a0=0
with A!=0, or K has a different power, subleading EOS/stratification data
are required; no universal Frobenius or displacement claim is made. For
combined shear/stratification the same B1 test applies, but this aligned
rank-one model does not prove every possible stratified surface asymptotic.

Excluded degeneracies: cusp (no smooth n or common distance chart), g=0
(c_s²~g x/N and xi_n=-V/g no longer apply), qnn=0 (normal indicial term lost),
s=0 or D=0 (B1 inverse fails). H or K vanishing inside the fluid, self-bound
density jumps and phase interfaces are also outside this smooth surface.
Mass-shedding endpoints with a cusp do not satisfy this B2 contract.

Corrected run PID57851 exit0: `BOUNDARY_IDENTITIES=23 ... PASS`, all scalar
and3x3 matrix differences0; nonzero B7 constants printed as above. Wall2.02s,
CPU0.09s, launcher RSS93814784B, watchdog0MiB (short-run sample miss), swaps0.
Falsifiers checked: a nonzero B6 difference, nonfinite regular xi, nonzero
regular pressure bracket, or vanishing bad-branch counterterm for allowed
C,N,qnn,s,g. Each is excluded by the displayed exact expressions and bars.
No new function, cache, background, sample, or production code added.
