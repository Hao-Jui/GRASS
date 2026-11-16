# Realistic-EOS radial-neutral diagnosis: stopped at reproduction

2026-11-16. Archived HEAD `78a358a55855525c3e4b62ebc11791869ca70a5e`.
Diagnosis incomplete. No candidate A–D has been established or removed.

**Measured:** MPA1 reproduces all 43 selected diagnostic lines from
`m0_realistic_evidence/mpa1_radial_401.log` byte-for-byte, excluding timing.
N1 passes all 21 checks, but its first-law gaps do not reproduce the brief's
numbers to three significant digits. The brief's explicit reproduction stop
therefore applies; no diagnostic instrument or observations 2–5 were run.
No repeat run was made to investigate the discrepancy.

## Observations

All runs used the same Release binary in private run directories; the two
non-polytrope refusals alone were removed from private source copies.
Full stdout/stderr, inputs, hashes and resource lines: `m0_realistic_evidence/astra_reproduction.log`.

| Command / observation | Key output | Attribution / candidate removed |
| --- | --- | --- |
| `cmake -S /tmp/grass-astra -B /tmp/grass-astra/build -G Ninja -DCMAKE_BUILD_TYPE=Release` | Configure succeeded | Harness only |
| `/usr/bin/time -l gtimeout 540 cmake --build /tmp/grass-astra/build --target test_m0_radial -j 1` | Exit 0; 21.90 s; peak RSS 288964608 bytes; 0 swaps | Harness only; another Ninja process was observed at dispatch |
| In `run-n1`: `/usr/bin/time -l gtimeout 540 ../build/tests/test_m0_radial input.nml` | `m0_radial: 21 passed, 0 failed`; exit 0 | N1 pass reproduced; first-law numbers below fail the reproduction condition |
| In `run-mpa1`: `/usr/bin/time -l gtimeout 540 ../build/tests/test_m0_radial input.nml` | `m0_radial: 17 passed, 4 failed`; exit 1 | Expected MPA1 failure reproduced; no causal candidate removed |
| `cmp /tmp/grass-astra/reference.lines /tmp/grass-astra/reproduction.lines` | Exit 0; 43 diagnostic lines identical | Falsifier for MPA1 reproduction checked: no changed diagnostic line |

N1 measured values (backgrounds 2.0e15, 2.6e15, 3.2e15 g/cm^3):

| Quantity | Brief / standing record | This run |
| --- | --- | --- |
| R_d versus M_b derivative, maximum gap | <=3.9e-6 | 2.4769e-6; passes 1e-4 |
| Relative root minus maximum M_b | -8.2e-6 | -8.1523e-6 |
| First-law gap, 2.0e15 | 3.9e-6 | 4.7452e-6 |
| First-law gap, 2.6e15 | 5.4e-4 | 5.2571e-4 |
| First-law gap, 3.2e15 | 1.9e-5 (`HANDOFF.md:437`) | 2.0483e-5 |

The first two first-law reference values appear in the brief; the third is
from the existing surface-integral landing record. Their disagreement is
measured; roundoff, convergence tolerance, table provenance, or a code change
have **not** been established as its cause.

MPA1 measured R_d gaps: 0.15978, 0.037671, 0.12664.
First-law gaps: 0.0065101, 0.014374, 0.0021609.
Root 2.157665978907e15; maximum M_b 2.111261334162e15 g/cm^3;
relative separation 0.021980. These match the existing evidence exactly.

## Source facts and remaining attribution

Verified by reading: `tests/neutral/test_m0_radial.f90:69` obtains the first
mass derivative at dp_fraction=1e-5, but `:73` overwrites mass_slope with the
1e-4 result. The printed first-law expression at `:109` pairs that M derivative
with the 1e-5 M_b derivative. Its numerical contribution remains unmeasured;
this is an additional reporting candidate, not an established cause.

The leading D hypothesis remains the pre-tail relabelling defect recorded in
`records/neutral/m0_radial.md:111`: `src/neutral/axisymmetric/radial_neutral_mod.f90:120`
forms the Eulerian map, `:179` uses dn/dH times delta H, and `:191` integrates
the baryon row. No tailed-EOS fixed-s/Eulerian split or node-contribution
falsifier was performed, so the older attribution is not upgraded here.

Feature identification is **inferred from existing evidence**, not remeasured:
`records/neutral/m0_tangent.md:94` places the feature at EOS file rows 5183–5186,
H=0.02549–0.02557, with d ln e/d ln H changing 4.06 -> 3.33 -> 1.59.
The dispatcher's `eos_chain.log` places its 4.930e-4 number-response defect at
H=0.02551, inside that interval. Thus the records identify the same feature.
Its precise Gamma/c_s^2 change on the tailed run remains unmeasured.

A (equilibrium Green sources), B (global integrals), C (sequence differences),
and the additional D error remain unattributed. No independent quadrature,
matched-step derivative comparison, 801 run, symbolic calculation, or fix was made.

## Next decision and proposed change

A ruling accepting this N1 baseline, or a reconciled reproducible reference,
is needed before resuming the accepted diagnostic sequence. The next observation
is the matched-step/one-sided slope check, reusing `family_slopes` at
`tests/neutral/test_m0_radial.f90:201`. No production fix is justified yet.
The smallest conditional reporting proposal is to retain both M derivatives
and pair each with its matching M_b derivative; this does not claim to repair
the physics or the observed MPA1 defect.

Functions added: none. The four planned disposable wrappers were not written.
No tracked source/test, HANDOFF, or remote was changed by this lane;
no branch or worktree was created.

## Resources and cleanup

N1: 30.47 s wall, 30.38 s CPU, peak RSS 96468992 bytes, 0 swaps.
MPA1: 39.14 s wall, 38.90 s CPU, peak RSS 102416384 bytes, 0 swaps.
System Swapouts remained 1945205 before and after the runs (delta zero).
Initial swap use 2538.25 MiB was pre-existing; no job exceeded the resource caps.
The private copy (8220 KiB including build products) was deleted after
preserving this record and its log; no private process remained.

Commit packaging limitation: while this lane's two allowed paths were staged,
the concurrent stage-3a commit `878d01c` captured them together with its own
record. This lane's subsequent explicit-path commit records log whitespace
cleanup and this note. The requested single-commit packaging was not achieved;
the other lane's commit was not rewritten. No diagnosis source changes exist.
