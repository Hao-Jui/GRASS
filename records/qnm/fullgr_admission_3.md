# EOS endpoints, wrong variant and design decision

Continuation of [the sampled-background record](fullgr_admission_2.md),
lane M, 2026-11-15. M5/M6 share PID37160's successful disposable evaluation;
they require no further kernel, solver, build or background generation.

## M5 — actual EOS endpoint versus the B2 surface hypothesis

Keep distinct: specific enthalpy h_sp in the table, GRASS's stored
`ell=log(h_sp)`, and IL's `H=e+p`. In cgs mass-density units the last is
`H_mass=e_cgs+p_cgs/c^2`; constant unit factors do not change exponents.
The analytic cold polytrope has `Gamma=1+1/N`, exactly N=1 here, not a fit:
`eos/Polytrope/make_gamma_tab.f90:25,81-83` gives Gamma=2,
`p=K rho0^Gamma`, `e=rho0+p/(Gamma-1)`, `h_sp=(e+p)/rho0`.
The neutral fixture names `neutral_N1_K100`; the oblate export names
`Gam2_K100`. Their analytic index is the same; their finite tables need not
have the same cutoff. Only the neutral table and MPA1 are numerically read
for this step (six rows each, five lowest-density intervals).

The actual loader reads the first enthalpy and sets a positive
`enthalpy_min=log(h_sp,1)` (`src/core/eos_mod.f90:50-61`). It stores log(e),
log(p), and **log(ell)** (:83-86), builds pair-specific PCHIP slopes (:95-101),
and evaluates e(ell),p(ell) through log-space Hermite interpolation
(:296-305,370-390). The endpoint slope is the existing arithmetic at
:165-172; `evaluate.wl:188-199` parameterises that formula on the first three
printed rows, rather than introducing another EOS loader or function.
Decimal parsing at higher arithmetic precision does not add input precision
and is not a bitwise replay of Fortran real64 interpolation.

| EOS | first ell (GRASS floor) | first H_mass [g/cm^3] | effective N from p(e), five intervals | PCHIP endpoint d log(H)/d log(ell) |
|---|---:|---:|---:|---:|
| neutral_N1_K100 | 3.2396310e-13 | 1000.000000000324 | 1 to within 4e-13 | 1.189431491 |
| MPA1 | 1.0436494554e-6 | 1000.001043643 | 1.711597935..1.711597954 | 1.717616892 |

Here `N_from_Gamma=1/[d log(p)/d log(e)-1]` is a local low-density diagnostic,
not a proof of a limiting spatial exponent. MPA1's first six densities are
1000.000659..1025.248328 g/cm^3; its endpoint Gamma=1.584249361 and
N_from_Gamma=1.711597937. Direct adjacent H-versus-ell secants give
1.708269507..1.714504883. Thus the lowest stored MPA1 material behaves
approximately like N=1.71 on these intervals; no zero-density extrapolation
or controlled differentiated remainder has been established.

For the neutral N=1 table, p(e) reproduces the analytic index, but the direct
H-versus-ell secants vary .877371427..1.103150120 and the endpoint is 1.18943.
Do not reinterpret that endpoint as the polytropic index. The stored
`h_sp-1` is only about3.24e-13; the source constructs h_sp in real(8)
(`make_gamma_tab.f90:25,78-83`). Sensitivity to its printed near-unity
enthalpies is consistent with rounding, but its precise error source is
UNVERIFIED. The analytic N=1 statement and the positive floor do not depend
on attributing that discrepancy. Tables: `eos_low_density.tsv` and
`eos_endpoints.tsv`, with provenance and all five intervals.

The terminal operation is decisive. `src/theory/spin_updates_mod.f90:318-331`
first zeros pressure/energy, evaluates EOS only for ell>enthalpy_min, and
otherwise clamps ell to enthalpy_min with pressure/energy left zero. On the
interior side the continuous interpolant tends to the **nonzero** first
e,p; at/beyond the floor they are zero. Recentring ell does not remove this
finite H jump. No N>0 law `H=h0 x^N[1+o(1)]` describes that literal terminal
surface, regardless of how small its mass contribution is.

Verdict: the analytic zero-density N=1 EOS has the required candidate power;
the finite-floor EOS **as used by GRASS** does not satisfy B2's H->0
hypothesis (`fullgr_boundary_2.md:12-21`). The same refusal applies to MPA1.
A finite set of table secants cannot certify B2's differentiated remainder.
Nonzero continuum surface gravity was not proved here; smoothness/no cusp
and a continuum surface location are UNVERIFIED. This does not weaken the
floor refusal: even positive gravity cannot make nonzero H vanish.

Falsifier checked: zero first e,p or an implemented continuous extension
below the floor would defeat this refusal. The table endpoints are positive,
and the actual update cuts to zero instead of providing that extension.
No EOS edit or surface prescription is made. Reopen only when a chosen
zero-density continuation or a finite-density matching formulation changes
the design decision; additional fits to this positive endpoint have no such
payoff. Functions added: none. Resources: PID37160, peak226 MiB, already
accounted in M4, not another run.
