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

## M6 — frame-dragging refusal test, once

On N1-neutral only, set ww and both of its derivative jets to zero in the
imported M2 expression; recompute v^2 and hence gamma with that same change.
Keep gama,rho,alpha and the fluid mask fixed. This is an intentionally wrong
variant of the stored background, not another Einstein solution or a
Newtonian-limit test (`evaluate.wl:115-126,155-157`).

| Quantity | physical | ww=0 variant |
|---|---:|---:|
| min rho_k | .759194816 | .848330238 |
| min location (s,mu) | (.0025,0) | (.405,0) |
| max rho_k | 1.643043790 | 2.000000000000003 |
| centre | .759207952 | 2 |
| equator, last fluid | 1.261170473 | 1.063335788 |
| pole, last fluid | 1.643043790 | 2 |

The wrong maximum is the degenerate regular central/axis value2 (the
3e-15 overshoot is roundoff); do not infer a physical m=2 crossing from it.
Max pointwise profile change=1.240792048. The excluded real band for every m
changes from `[-m-1.643043790,-m+1.643043790]` to `[-m-2,-m+2]`, each edge
moving outward by .356956210. For m!=0 the pattern interval correspondingly
changes from `1+/-1.643043790/|m|` to `1+/-2/|m|`. In particular the m=2 right
edge moves from -.356956210 to0; the originally finite clearance disappears.
`zero_drag.tsv` and `profile_summary.tsv` retain the numbers. Falsifier:
profile unchanged to1e-5, or unchanged band; checked and rejected by the
displayed nonzero differences. No additional derivative/resolution check was
performed on this deliberately wrong variant. Resources: same PID37160.

## Contract disposition and scope of the verdict

| Item | Disposition and evidence |
|---|---|
| Fourier/metric conventions, contract :20-26 | Confirmed in this lane's map; exact normalisation, vorticity and coordinate-map residuals0 |
| Eleven-field baseline, contract :28-33 | Conditional on admission, not universal over target branches: real excluded bands above; nonreal bulk test passes exactly in the rigid cold class |
| Surface H->0, contract :40-45 | Not the literal positive-floor EOS implemented here; minimum replacement is an explicitly chosen zero-density continuation with B2 hypotheses verified, or a different finite-density surface treatment |
| Neutral scope, contract :46-52 | Owner's binding ruling excludes omega=0 itself; real approaches0- and0+ were tested separately. Excluding the point does not admit its punctured neighbourhood automatically |
| Global gauge/exterior/boundary solvability | Untested here; no field count, sampled bulk pass or surface fit proves it |

ASSUMED (lane B): B1's rigid cold Q_mer and poles/type, and B2's regular
surface theorem with all its hypotheses (`fullgr_admission.md:45-48`).
ASSUMED (lane G): real-covector-null criterion for the coupled principal
symbol (`fullgr_admission.md:49-50`). Lane C's new complementing result is
not needed, re-derived or used to upgrade this verdict. Existing m=0
17-field primitive/displacement formulation is a cited starting point, not
a proved general-m replacement in this lane.

UNVERIFIED: actual nonzero f/p/quasi-radial mode frequencies; full-GR neutral
location versus the existing neutral-solver fixture; continuum extrema and
surface gravity; differentiated zero-density EOS remainders; global Lorenz
attainment and global spectral solvability; origin of the stored-v^2 gap.
No verified faster-than-neutral same-family output was available, so the
second N=1 model is more oblate but slower in absolute Omega. None of these
gaps is filled by inventing frequencies, fetching literature or running GRASS.

## Recommendation (six lines)

1. Keep eleven fields for nonreal rigid-cold targets as far as bulk admission is concerned; the near-real window has a vanishing conditioning margin.
2. For real approaches to zero on these sampled backgrounds, |m|=2..5 pass the bulk criterion on both sides; m=0,1 fail (negative m reflects the band).
3. For each real candidate use its actual omega/Omega against [-m-R,-m+R], with R from M4; no candidate frequencies are available here.
4. A required real target inside that band needs a primitive-variable generalisation (17-field starting point); its general-m validity remains to be established.
5. The positive-floor EOS surface does not pass B2: specify and verify a zero-density extension or another surface formulation before claiming global eleven-field coverage.
6. Seventeen fields avoid the fluid inversion, but do not by themselves repair the EOS jump or prove global gauge/boundary solvability; omega=0 remains the neutral solver's task.

## Verification and resources

Correctness pass: held-source identities, independent known Newtonian
answer2, slow-spherical coordinate map, source-hash/layout/unit checks and
all sampled fluid points. Edge pass: kappa=0, null/pole separation, imaginary
axis and real-window endpoints; centre/axis limits, equatorial parity,
timelike fluid, zero-density/floor distinction. Refutation pass: exact
nonreal-null exclusion, one stencil-order change, zero-dragging mutation.
No unexpected physical or known-answer test failure; the four diagnosed
harness/diagnostic refusals are retained with their discriminators.

| Run/PID | Result | wall s | CPU s reported by time wrapper | watchdog tree peak MiB | launcher peak B |
|---|---|---:|---:|---:|---:|
| exact harness /20315 | residue assertion sign, corrected | 2.02 | 1.21 | unsampled (<2s kernel) | 264634368 |
| exact chart /20588 | positivity assumption, corrected | 2.03 | 1.40 | unsampled (<2s kernel) | 279347200 |
| exact /22015 | 21 exact residual groups0; PASS | 4.05 | .09 | 296 | 93700096 |
| speed diagnostic /36285 | unrequested stored-v^2 bar removed; discrepancy retained | 2.03 | 1.13 | unsampled (<2s kernel) | 190840832 |
| weight harness /36937 | 0.^0 monomial, corrected | 2.03 | 1.56 | unsampled (<2s kernel) | 215990272 |
| evidence /37160 | all three backgrounds, M4-M6 PASS | 4.06 | .12 | 226 | 93831168 |

The time wrapper did not consistently account child-kernel CPU; do not use
it for tuning. Successful evidence kernel self-reported CPU2.386186s,
elapsed1.547742s, MaxMemoryUsed170859912 B. Logs retain complete time output;
short failed kernels' tree RSS was not measured, not zero. Every run swaps0;
system swap remained2546.25 MiB. Only one own kernel at a time, cap4 GiB.
`ps -p 20315,20588,22015,36285,36937,37160 -o pid=,ppid=,etime=,rss=,command=`
returned no process. Other sessions' kernels were never killed.

Functions added: **none**, in either exact or disposable script. Search and
nearest reused selector/checker/vorticity/metric bodies are in
`fullgr_admission.md:61-70`; nearest derivative and EOS arithmetic owners
are `fullgr_admission_2.md:63-69` and this chunk's M5. No duplicate production
operation, source/test change, build, GRASS run, branch, push, HANDOFF edit
or persistent cache. Exact/evidence success already supplies every requested
decision-changing check; no repeat kernel is justified.

Final static checks: `git diff --check` emitted nothing; records have
192/176/201 lines (each <=250). `find records/qnm/fullgr_admission_evidence
-type f -exec wc -c {} +` reports16 files,91690 bytes total; all eight TSVs
start with a `#` provenance line. No file approaches1 MB. The required
unpushed-object scan
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
emitted nothing. Final committed M6 objects are only this small text chunk
and the490-byte zero-dragging table. Unrelated src/tests/build changes belong
to concurrent sessions and are left untouched.

`shasum -a 256 Res/res.rst /tmp/grass_admission_neutral.rst` returned the
same recorded eaf7b93c... hash for both before cleanup. Removed only this
lane's temporary input copy (1318890 B) and two PDF inspection renders
(460847+413755 B); total2193492 B. Original stored background remains.
To replay from the matching existing source, use
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 records/qnm/fullgr_admission_evidence/evaluate.wl Res/res.rst`.
The script refuses a changed hash; do not regenerate a background to bypass
that refusal. No replay was run merely for cleanup.

Commits before M6: M1 `921c591`, M2 `13a4e45`, M3 `d6975a1`, M4 `7797ab2`,
M5 `46fa515`. M6 also contains this final scope/resource record. Start HEAD
`f8f3973bcc4a8968438f3bf4ca9156b0da338a9d`; pre-M6 HEAD
`46fa5156367c6f70cad7a1d3eaaa59543ce076e3`. Final HEAD is reported at handoff,
because other sessions commit on the shared dev branch.
