# Fortran reuse survey and lane completion record

2026-11-15; read-only source survey; later source home `src/qnm/quasiradial/`.
No Fortran functions added now. No Python used, no numerical run or build.
The explicit Fortran-only implementation brief governs the proposed route.

## 5. Search and nearest existing computations

Commands run from repository root (followed by bounded sed/nl reads):

    rg --files src | rg 'lapack|continuation|derivative|trial|grid_mod'
    rg -n 'subroutine|function|[dz]gbtrf|[dz]gbtrs|[dz]gbcon|public' src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90 src/core/grid_mod.f90 src/core/eos_mod.f90
    rg -n 'linearized_ricci|prepare_stationary_point|call field_jets|call make_trial_functions|call find_projected_mode|call deriv_m_field' src -g '*.f90'
    rg -n -i '\bzgbtrf\b|\bzgbtrs\b|\bzgeev\b|\bzggev\b|outgoing|sommerfeld|quasinormal' src -g '*.f90'
    rg -n 'stationary_metric_mod|field_jets|prepare_stationary_grid|linearized_ricci' tests CMakeLists.txt src -g '*.f90' -g '*.txt'
    rg -n 'call prepare_stationary_point|call linearized_ricci' tests/neutral/test_stationary_metric.f90
    rg -n 'call make_trial_functions|call find_projected_mode' tests -g '*.f90'
    rg -n 'Hankel|radiation|outgoing|characteristic|Frobenius' wolfram -g '*.wl' -g '*.wls' -g '!egal_six_field.wl' -g '!egal_m0_general_omega.wl'

The complex-LAPACK/outgoing search and final Wolfram-concept search returned
no matches. A guessed `src/core/lapack_mod.f90` path did not exist; the file
inventory found `src/tool/lapack_interfaces_mod.f90`, which was read instead.
No LSP index/build was generated for this derivation-only survey; source rg
certifies the named call-site inventory below, not an index completeness claim.

### Background fields, derivatives and EOS

`src/neutral/nonaxisymmetric/stationary_metric_mod.f90:50--117` already builds
g, inverse g, first/second derivatives, inverse derivatives and connection
from four potentials with six spatial jets. `prepare_stationary_point` at :26
mixes this generic geometry with m=2--5/Omega>0 guards (:41--46) and a stationary
Euler inverse (:138--175). Do not call that guarded route with m=0 or duplicate
its geometry. Extract the geometry body to the common owner, calling it from
both the existing preparer and the QNM route; keep the old refusal semantics.
Uniform u normalization is :122--125. Differential Omega gradients would
enter the QNM fluid rows, not the generic geometry body.

`stationary_f_mode_mod.f90:429--505` prepares background interpolation and
stencils. Reuse/parameterise its common preparation, not the private
stationary solver's m-dependent boundary assumptions. Its existing calls are
:114 and :566. `src/core/regrid_mod.f90:168--216` already interpolates multiple
fields; call it for background resampling, no new interpolator.

Radial first/second stencils: `src/core/ope_eq_mod.f90:198--278`,
`deriv_s_and_ss_1d`, used to build Dr,Drr at stationary_f_mode_mod :475;
the compactified s-to-r chain is already :478--480. Angular spectral matrices:
`src/tool/spectral_hub_mod.f90:175--206`, `barycentric_diff_matrices`;
grid selection is `src/core/grid_mod.f90:7--33`.
`src/theory/spin_derivatives_mod.f90:65--86`, `deriv_m_field`, already provides
general perturbation angular derivatives; do not use the background-only
spherical shortcut at :54--62 (which returns zero when r_ratio=1).
No new finite-difference or barycentric derivative body is needed.

`field_jets`, stationary_f_mode_mod :880--891, already computes all six jets
by matrix multiplication. Move/parameterise this common body for complex
fields as needed. Source call sites in that module: :156,178,179,213,214,215,
296,298,502,623,624,625. Do not copy it into src/qnm/quasiradial.
The scalar angular preparation at :455--466 uses mu^2 and m-weighted basis
factors: it assumes a parity block. The full sector needs both equatorial
parities and tensor-component axis factors, not just m=0 in that scalar map.

`src/core/eos_mod.f90:354--358`, `p_at_e_dual`, calls the existing log-PCHIP
dual evaluator (:329--339; Hermite body :276--291). The neutral caller already
gets c_s^2 from its derivative at stationary_f_mode_mod :132--134. Reuse this
same EOS derivative, with h=(e+p)/n and p_n=h c_s^2 in the cold interior.
`n0_at_e` :360--363 and `pe_at_h` :385--391 supply density and paired values;
the latter's h argument is stored log enthalpy, not the specific h of this
record. `pressure_derivative_n` :400--515 means derivative ORDER n with respect
to energy, not dp/d(baryon density); do not misread its name. Its Fornberg
body :479--514 is not needed for the first cold EOS derivative.
Phase-transition refusal is stationary_f_mode_mod :98--104; retain it.

### Full metric variation and fluid stress

`linearized_ricci`, stationary_metric_mod :431--475, is already complex and
accepts arbitrary 4x4 h and all four-coordinate first/second jets. It has no
m or frequency restriction in its body. Supply partial_t=s and partial_phi=0
jets and call this existing body. Source callers: stationary_response :426
and tests/neutral/test_stationary_metric.f90:180. If moved to a common owner,
update both and the existing export; do not add a second curvature engine.

`stationary_response` :181--429 instead constructs a restricted stationary
tensor, solves the m Omega Euler inverse (:358--412), and uses delta e=delta
p/c_s^2 (:415--416). It cannot represent the seven retained dynamical fluid
fields without changing its mathematical problem. Its trace-reversed stress
body :414--422 is the nearest existing algebra: parameterise/extract that
body for supplied complex delta e,delta p,delta u (and physical versus
trace-reversed stress) and call it from both routes. Do not copy the stress
operation into a new QNM routine. The new work is the Lorenz term, retained
fluid conservation/kinematics and constrained frequency assembly, not Ricci.

`prepare_stationary_point` production callers are stationary_f_mode_mod
:138,327,584. Its test callers are test_stationary_metric :21,35,57,75,89,
91,93,95,97,99,101,109,112,136,211. All require preserved existing behaviour
if its generic geometry is extracted later; this lane edits none of them.

### Banded solves, basis and branch tracking

`solve_stationary_metric`, stationary_f_mode_mod :734--878, already packs,
scales, factors and checks banded matrices; dgbtrf :858, dgbcon :864, dgbtrs
:871, dgbmv :874. Reuse/extract its common packing/diagnostic route rather
than clone it. Its nf=1--3 real stationary assembly (:754--757) cannot simply
be enlarged to a ten-field complex Lorenz QNM solve: different constraints,
outgoing data and singular polynomial blocks must be assembled explicitly.
The shared LAPACK interfaces are `src/tool/lapack_interfaces_mod.f90:5--32`;
no complex zgb* interface was found in src. Add declared LAPACK complex
interfaces to that owner when implementing; do not write an LU body.
The later storage estimate must use 16 bytes per complex entry (or the exact
equivalent real-block size), not reuse the current 8-byte real estimate.
No band width, condition number or memory requirement is measured here.

`make_trial_functions`, `src/neutral/nonaxisymmetric/trial_functions_mod.f90:12--64`,
already forms regular scalar powers times associated Legendre functions
(:43--57). m=0 is explicitly refused at :21--24 and m=1 at :25; its two
production calls are stationary_f_mode_mod :152,383. Parameterise the common
basis operation with a separate admissible QNM request and tensor/parity data;
preserve the neutral public refusal, including tests/neutral/
test_neutral_trial_functions.f90:35,37. Reuse toolkit_mod's plgndr, not a new
Legendre recurrence. The m=0 tensor/axial solid-harmonic factors follow the
regularity derivation and are mathematically different from this scalar SF
trial set. They are not obtained by only deleting its guard.

`find_projected_mode`, f_mode_continuation_mod :13--175, already selects a
physical-field overlap (:141--172); retain that selection principle. It solves
a real generalized pencil and rejects complex pairs (:134--135), so it is
not a QNM root solver or a certified F branch for this operator. Its production
call is stationary_f_mode_mod :390 and recursive call :98; existing tests
are tests/neutral/test_neutral_continuation.f90. Parameterise/extract common
normalization/overlap algebra if a complex continuation needs it, not a second
copy of those operations. Use displacement overlap for the branch specified
here; no lowest-frequency selection.

## Proposed later new functions; none added now

Fortran routines under src/qnm/quasiradial, with common pieces above reused:

1. `assemble_m0_frequency_rows`: ten Lorenz metric rows, four explicit gauge
   constraints and seven retained fluid rows. Nearest body stationary_response
   :181--429 has different stationary Euler elimination and restricted fields.
2. `match_m0_material_boundary`: displaced smooth interface, regular tensor
   data and Delta p, retaining explicit gauge constraints. Nearest boundary
   assembly solve_stationary_metric :734--878 and solve_static_tide :507--697
   is scalar/restricted stationary matching, not this physical data count.
3. `evaluate_outgoing_m0_response`: full complex angular-coupled vacuum
   outgoing response, with gauge quotient. Nearest static_tide_exterior_pair
   :722--732 is a real zero-frequency l=2 Schwarzschild pair; it cannot serve
   outgoing rotating radiation. Its global low-frequency regularity is open.
4. `continue_quasiradial_qnm`: constrained complex root/branch continuation
   through an outgoing frequency-dependent map. Nearest find_projected_mode
   :13--175 rejects the complex eigenpairs required here.

These four are distinct new mathematical problems, not permission to copy
geometry, Ricci, EOS, stress, interpolation, stencils, LU, scalar harmonics or
overlap bodies. Proposed extractions/parameterisations must update every call
site above and re-enumerate against the implementation HEAD, since dev moves.
No production path is implemented or admitted by this derivation.

New proof-only helpers in this lane: sourceAssignment (held-source importer),
exact (zero assertion), sphericalSetup/sphericalTensor (inputs/pullback using
existing curvature and jet bodies), reducePolar (ODE substitutions) and
killFields (parity substitutions), and ordinaryJets (guarded call of the
imported jet, whose areal-chain term is zero on R-free source fields).
sourceSections is importer data, not a
geometry engine. Nearest bodies and reuse searches are in the formulation;
no second tensor operation is introduced. The exact assertion is a tiny
lane-local wrapper of the existing zero-check idiom, not production code.

## Completion and limits

Step commits so far: 2937082 (formulation), f54d9e8 (spherical limits),
c18e3b5 (constrained zero-frequency coefficients), 5455929 (boundaries/exterior).
Step 5 is this survey and final consistency record; only authorised paths.
Start HEAD 526cd6618160b59fdd514a86e012c423cd3e3e06, dev; other lanes advanced it
during reading. Read the final response for the end HEAD after this commit.

66 named identity groups PASS (excluding the separate stage connection-symmetry
check), one generic-rotation dragging-sign mutation REJECTED by its displayed
nonzero counterterm. No physical identity failure remains after the recorded
import/substitution harness repairs. The 14 zero-limit groups prove interior
coefficients/local constraints; outgoing curved Limit B remains conditional.
Only one gauge tried: Lorenz supplies a full metric spatial symbol; residual
gauge and coupled-fluid global solvability are not silently certified.

Independent read-only review covered both the equations and boundary analysis.
It agreed with the counts and spherical reduction, required explicit C=0 and
the residual quotient, and caught wording that overclaimed the curved exterior
limit. The records now distinguish the exact flat result and conditional
rotating extension. Exceptional dipole absence also has its direct Hessian
derivation in the boundary record, beyond the script's supplied norm factor.

Final reuse check: the original source-jet helper explicitly differentiated
in isotropic r,theta (nearest ordinary jet body: egal_six_field.wl:237).
The imported chain jet body at egal_six_field.wl:92--95 already
does the same when its input is free of independent areal R. Replace the
helper with a guarded call to that body, rather than maintain a second jet
formula. This is a harness-only equivalence change; all target pullbacks keep
calling the original areal-chain body. Command:

    /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl reuse

`EXISTING_JET_ISOTROPIC_SPECIALISATION={0,0,0,0,0,0}`, exit 0, PID 44955.
The R-bearing-source refusal predicate is also checked. 2.02 s wall, 0.95 s
wrapper CPU, 189202432 B launcher RSS, 0 swaps; tree sampler missed the kernel.
This extra equivalence check changes the reuse decision; no expensive
spherical identity is repeated. It is additional to the 66 physical groups
and the separate stage symmetry check.

All sections use the same versioned script and the mandated Wolfram binary
through Formosa's existing watchdog. Sampled process-tree peaks for the
longer sections: radial 218 MiB, polar 1438 MiB, axial 404 MiB. For sub-2 s
kernels the watchdog peak of 0 is an undersampling limitation. The recorded
launcher maxima (bytes) are stage 188792832, bianchi 93847552, symbol 93978624,
fluid 93831168, zero 93749248, parity 188760064, characteristics 94093312,
radiation 93847552, reuse 189202432; these are not whole-kernel peak estimates.
Failed harness-run resources are preserved in the formulation/limits records.
No memory kill, license blockage, non-convergence run or phase-space sweep.
Final swap allocation 2594.25 MiB, below initial 2618.25 MiB; all runs 0 swaps.
No own WolframKernel remains (`pgrep -x WolframKernel` produced no output).
No foreign PID was killed; the two source-review turns were read-only.

Temporary cleanup: removed only this lane's 17137-byte geometry.mx and its
now-empty grass_m0_general_omega directory under TMPDIR after the last check.
All needed identities/resources are recorded above; no raw dump is retained.
Rebuild by the exact `stage` command in the formulation, once, then one
documented section per watchdog invocation. No generated artifact was tracked.
The mandatory correctly path-stripped unpushed blob scan returned no >1 MB
objects: `git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`.
Final scope/format checks: every continuation <=250 lines, git diff --check
clean; no numerical test suite run for this derivation-only change.
