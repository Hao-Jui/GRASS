# Stored backgrounds, surface laws and numerical admission

Continuation of [the exact record](fullgr_admission.md), lane M, 2026-11-15.
Numerical work is disposable Wolfram evaluation of existing outputs only.

## M3 — survey and selection

Commands: `rg --files -uu Cont Res tests/reference`; `rg --files -uu records/neutral | rg '\.(bin|rst|dat|zst|gz|zip|tsv)$'`;
`for f in Cont/*.dat; do head -1 "$f" | awk -v p="$f" 'NF==8 && $1>8 && $2>2 && $7!=0 {print p; print}'; done`.
Inventory and SHA256 hashes are in `fullgr_admission_evidence/inventory.log`.

| Stored format | Fields/grid and writer | Admission use |
|---|---|---|
| `Cont/*_J*_Mb*_B*.dat` | ASCII header SDIV,MDIV,s_pwr,r_e[km],e_c[g/cm^3],r_ratio,Omega_e,Omega_c[rad/s]; 13 columns s,mu,alpha,gama,rho,ww[rad/s],p[cgs],e[g/cm^3],log(h),rho0,v^2,omg[rad/s],scalar. `src/tool/exporter_mod.f90:70-84`; naming rotation suffix `src/theory/spin_integration_mod.f90:685-694` | Carries all M2 fields; test fluid omg and scalar, not filename alone |
| `Res/{res,uniform}.rst` | Stream `GRASSRST01`, six int32 (version,realbits,nfields,SDIV,MDIV,s_pwr), five real64 (r_e,e_c,r_ratio,Omega_e,Omega_c), stored s,mu, ten fields in Fortran field-fast order. `src/core/restart_format_mod.f90:7-13,38-52`, writer `src/theory/spin_integration_mod.f90:711-748` | All M2 fields, internal geometric units; no EOS/rotation/theory identifiers |
| `Cont/neutral_*.dat`, `physical_fmode_evidence/modes/*.dat.zst` | Nine columns r,mu,log(h),delta_U,h,Lhat,three perturbed velocities; writer `src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:954-985` | Missing alpha,gama,rho,ww,omg background fields; mode metadata alone cannot supply kappa |
| `Res/1dprofile.dat` | Equatorial ray; `src/core/analysis_mod.f90:318-338`, generic writer `src/core/miscellaneous_mod.f90:57-77` | Cannot recover angular derivatives, so not a 2D background |
| `Res/*_{GR,ST}.dat`, `tests/reference/*.ref` | Sequence/global scalar outputs and regression text | No 2D metric jets |
| `tests/reference/restart_v1_header.bin` | Header-format fixture | No background payload |
| Other neutral evidence | Logs, row TSVs, compressed run logs, perturbation modes; no stored full background found | Cite neutral roots; do not invent frequencies |

The map is r=r_e[s/(1-s)]^s_pwr; the selected files all have s_pwr=1.
Actual stored s and mu are read. Background grid generation:
`src/core/grid_mod.f90:15-29`; `src/para_panel.f90:92,220` gives compactified
uniform radial nodes. The M2 map's `il92_full_gr_2.md:167` applies to this
s_pwr=1 case; no general-power claim is inferred from that older citation.

| Label | Selected source | Grid | r_ratio | Identification |
|---|---|---:|---:|---|
| N1-neutral | `Res/res.rst`, temporary read-only snapshot `/tmp/grass_admission_neutral.rst` | 401x41 | .8113479243 | central e=2.099668198624053e15 g/cm^3, log(h_c)=.4293308094920285; exactly the m=3 eps_bar=.34 fixture `tests/neutral/relativistic.nml:2` and driver `tests/neutral/physical_f_mode_driver.f90:36-41` |
| N1-oblate | `Cont/Gam2_K100_J1.43_Mb1.694_B0.00E+00_mphi0.00E+00_rhoc7.168E+14_sphim.000.dat` | 801x41 | .7 | named N=1 K=100 table, central e=8e14; rigid GR export |
| MPA1 | `Cont/MPA1_J.61_Mb1.809_B0.00E+00_mphi0.00E+00_rhoc7.325E+14_sphim.000.dat` | 401x41 | .95 | named realistic table, central e=8e14; rigid GR export |

Selection limit: N1-oblate is more rotationally deformed, but **not faster in
absolute Omega** than N1-neutral (4732.93 versus about5996.4 rad/s). The
requested faster same-family background is not stored with verified identity.
`Res/uniform.rst` has larger internal Omega=.868521 versus .734019, but no
EOS identity; its central thermodynamics do not match the named N=1/MPA1
tables read here, so it is not promoted to a verified cold-barotrope target.
Differential files `_A 0.50` and `_L1 1.50_L2 0.30` fail rigid rotation;
the only other rotating ASCII export has nonzero scalar field. No fourth
background is evaluated and no replacement is generated.

Snapshot command `cp Res/res.rst /tmp/grass_admission_neutral.rst`; the mutable
source was checked immediately before copying. The header alone lacks EOS
proof; its identification also uses the exact fixture radius ratio, central
energy and central enthalpy above, and the driver's explicit GR/uniform N=1
setup. The evaluation must verify zero scalar and rigid fluid Omega. If this
source is later overwritten, reproduce only from an existing output with the
recorded hash; this lane provides no new GRASS run recipe.

M4 planned memory: at most801x41x13 real64 =3.42 MB packed input/model;
field jets/profile arrays <40 MB, sparse 3/5-point matrices <1 MB. Wolfram
parser/source overhead estimated <0.6 GiB total; cap4 GiB, models sequential.
Use local quartic-polynomial derivative weights, compare once with quadratic
weights on the same stored grid; no resolution ladder. Wolfram built-ins
`LinearSolve`/`SparseArray` evaluate weights; no derivative helper function.
Existing production derivative owner `src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:936-951`
requires a compiled Fortran module and cannot execute under this read-only,
no-build brief. The disposable expression imports M2's profile assignment
verbatim, rather than adding another vorticity/rho_k body.

## Disposable evaluation diagnosis

First numerical kernel PID36285 refused at an auxiliary stored-speed check:
reconstructed versus stored v^2 differed by8.457430326347382e-7, larger than
the harness's unrequested1e-8 consistency bar. Candidates: unit/layout error;
stored last-iteration speed lag. Central metric/thermodynamic fields and
grid/header match the fixture, so this is not evidence against M2's exact
normalisation formula. The next evaluation prints the full nonzero-fluid
ratio range as a discriminator. The admission computation uses M2's metric
normalisation, not the independently stored v^2 column. Remove this invented
bar, retain timelikeness and report the discrepancy without attributing its
cause; no owner accuracy/admission criterion changes. Cause of the harness
refusal: `evaluate.wl:86-88` before the diagnostic edit, not a known-answer failure.
Exit2, wall2.03s, CPU1.13s, launcher190840832 B, watchdog0 MiB sample, swaps0.

Second numerical PID36937: v^2 ratio range .9999894702..1.0000040622,
not a constant unit-scale defect; exact origin of the stored-column gap is
UNVERIFIED. Derivative setup then emitted `Power::indet` and refused the
invalid profile. Candidates: duplicate nodes; the zero-power monomial at the
evaluation node. Strictly positive grid differences had already passed;
`evaluate.wl:103` evaluated `0.^0`. Use an explicit constant-one first row in
the Vandermonde matrix. This fixes the weight harness, with the same stencil,
geometry and accuracy comparison. Resources retained in
`evaluation_weight_harness.log`; no physical profile obtained from this run.
Exit2, wall2.03s, CPU1.56s, launcher215990272 B, watchdog0 MiB sample, swaps0.

## M4 — sampled fluid profile and excluded bands

Command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 records/qnm/fullgr_admission_evidence/evaluate.wl > records/qnm/fullgr_admission_evidence/evaluation.log 2>&1`.
PID37160, exit0, `EVIDENCE=PASS`; elapsed computation1.547742s,
kernel CPU2.386186s, wrapper wall4.06s, watchdog peak226 MiB,
kernel MaxMemoryUsed170859912 B, launcher93831168 B, swaps0.
Same kernel supplies M5/M6, not additional runs. Fluid mask is energy>0;
all7865/15125/8134 fluid nodes respectively were evaluated. Stored scalar is
zero and fluid Omega is exactly constant on each model. Metric speed remains
timelike. Source hashes match `inventory.log`. Full small output tables have
`#` provenance headers; `profile_cuts.tsv` retains five angular rays with
about45 radial samples plus the last fluid node. Extrema use **all** nodes.

| Background | min rho_k at (s,mu) | max rho_k at (s,mu) | centre | equator last fluid | pole last fluid |
|---|---|---|---:|---:|---:|
| N1-neutral | .759194816 at (.0025,0) | 1.643043790 at (.4475,1) | .759207952 | 1.261170473 | 1.643043790 |
| N1-oblate | 1.130927005 at (.00125,0) | 1.730855280 at (.41125,1) | 1.130929462 | 1.553620202 | 1.730855280 |
| MPA1 | 1.053549857 at (.0025,0) | 1.687040547 at (.485,1) | 1.053555566 | 1.291313706 | 1.687040547 |

Here mu=cos(theta); r/r_e=s/(1-s). Equatorial maxima are the displayed last
fluid values; equatorial minima are the global minima. Polar minima are the
displayed central values, polar maxima the last-fluid values. All equatorial
last-fluid nodes have s=.5; polar last-fluid s is in the maximum location.
These are sampled open-fluid values, not an interpolated exact surface.

One accuracy check only, quadratic3-point versus quartic5-point derivatives:

| Background | max pointwise absolute change | min change (3 minus5) | max/band-edge change | nearest m=2 clearance |
|---|---:|---:|---:|---:|
| N1-neutral | 8.655914e-6 | +2.591390e-6 | 0 | .356956210 |
| N1-oblate | 8.180637e-6 | +6.816910e-7 | 0 | .269144720 |
| MPA1 | 8.456251e-6 | +1.466609e-6 | 0 | .312959453 |

Zero maximum change is explained by the maximum lying on the axis, where
the exact expression reduces to2|1-ww/Omega| and is independent of derivative
stencil. Polynomial-weight residual <=3.19e-15. This does not bound angular
interpolation or unsampled surface error; no continuum extremum theorem is
claimed. Stored-versus-reconstructed v^2 defects, in the same background order:
8.45743e-7,6.32076e-7,9.38415e-10. Ratio ranges are in `evaluation.log`;
they are not all constant-scale defects. Their source is UNVERIFIED. The
profile uses the exact metric definition rather than that stored column.

For Omega>0, put R=sup_fluid rho_k. Since all local intervals have the same
centre, the real exclusion envelope in z=omega/Omega is `[-m-R,-m+R]`.
This includes the corotation pole z=-m even where kappa=0. For m!=0 the
pattern angular velocity is Omega_pat=-omega/m, giving the interval
`Omega_pat/Omega in [1-R/|m|,1+R/|m|]`; m=0 has no pattern speed. Negative m
reflects the z interval and exchanges the labelled real approaches; the
verdicts below agree on both sides. An unattained supremum may make an open
bulk endpoint; the surface admission separately excludes a limiting pole.
The table uses the attained **grid** maximum R, with rounded endpoints;
`excluded_bands.tsv` also gives every pattern-speed interval and unrounded gap.

| Background | m | excluded omega/Omega | omega->0- | omega->0+ | distance from0 to exclusion |
|---|---:|---|---|---|---:|
| N1-neutral | 0 | [-1.643044,1.643044] | not admitted | not admitted | 0 |
| N1-neutral | 1 | [-2.643044,.643044] | not admitted | not admitted | 0 |
| N1-neutral | 2 | [-3.643044,-.356956] | admitted | admitted | .356956 |
| N1-neutral | 3 | [-4.643044,-1.356956] | admitted | admitted | 1.356956 |
| N1-neutral | 4 | [-5.643044,-2.356956] | admitted | admitted | 2.356956 |
| N1-neutral | 5 | [-6.643044,-3.356956] | admitted | admitted | 3.356956 |
| N1-oblate | 0 | [-1.730855,1.730855] | not admitted | not admitted | 0 |
| N1-oblate | 1 | [-2.730855,.730855] | not admitted | not admitted | 0 |
| N1-oblate | 2 | [-3.730855,-.269145] | admitted | admitted | .269145 |
| N1-oblate | 3 | [-4.730855,-1.269145] | admitted | admitted | 1.269145 |
| N1-oblate | 4 | [-5.730855,-2.269145] | admitted | admitted | 2.269145 |
| N1-oblate | 5 | [-6.730855,-3.269145] | admitted | admitted | 3.269145 |
| MPA1 | 0 | [-1.687041,1.687041] | not admitted | not admitted | 0 |
| MPA1 | 1 | [-2.687041,.687041] | not admitted | not admitted | 0 |
| MPA1 | 2 | [-3.687041,-.312959] | admitted | admitted | .312959 |
| MPA1 | 3 | [-4.687041,-1.312959] | admitted | admitted | 1.312959 |
| MPA1 | 4 | [-5.687041,-2.312959] | admitted | admitted | 2.312959 |
| MPA1 | 5 | [-6.687041,-3.312959] | admitted | admitted | 3.312959 |

Verdicts mean the **local bulk fluid admission test on stored nodes**, not
certified global QNMs or a claim that all three backgrounds are neutral roots.
The real N1 m=3 neutral fixture has margin1.356956 in omega/Omega to its
nearest excluded frequency. A continuous nearby branch/background preserves
this strict local margin; continuity is an assumption, not a frequency result.
No candidate nonzero frequencies exist here and none were fetched/invented.
For any Im(omega)!=0, M1 establishes local bulk admission exactly for the
rigid cold model; real-window exclusions are not projected onto Re(omega).
Falsifier checked: a sampled point with rho_k>=|m| for any claimed admitted
approach, or reversal under the one stencil check; absent. Unsampled points,
surface laws, global gauge and complementing conditions remain separate.

M5/M6 surface and mutation results follow in the next chunk.
