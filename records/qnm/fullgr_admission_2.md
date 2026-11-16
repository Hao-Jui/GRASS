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

M4-M6 evaluation and verdicts pending.
