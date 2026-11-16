# F-mode completion after restart — 2026-11-16

Continuation of [root certificates](fullgr_reference1d_2.md).
Restart HEAD `05b7fe68a8f8955eae9b9442a460cae91d05a566`, branch dev;
two-hour continuation budget starts 18:41 UTC. Only the authorised reference
deliverables change; no build, GRASS run, agents, branch, push or HANDOFF edit.

## Plan before continuation edits

1. Apply the owner's f-mode-only scope; delete the untracked partial
   `fullgr_reference1d_evidence/wmode.log` (11409 bytes). The last uncertified
   iterate omega M ~ 0.494 + 0.267i is not a result; w-modes were dropped by
   owner ruling. Remove the dedicated w-mode invocation and R4 loop entry;
   retain shared polar, root and exterior machinery.
2. R3 once: reuse realMatch, solveRoot and interior; solve from a shifted
   initial guess, outward in real radius to 1000M and match the unfactored
   wave directly to the outgoing series. Check relative component differences
   against 1e-6 (real) and 1e-3 (imaginary). The shift prevents accepting the
   saved reference without an independent root search. Split R3 and R4 into
   separate 1200 s sections to preserve completed evidence.
3. R4 once: evaluate the incoming mismatch at the certified f root and at its
   conjugate; display the conjugate-root displacement and require rejection
   of the outgoing root. Both use the same common match/interior route.
4. R5 report: inspect all stored Res/ and Cont/ candidates read-only, retain
   the analytic M,R, and state the tailed-table EOS difference. No new star
   or R0 solve is needed for this decision.
5. Reconcile stale status notes with completed checks, retain one roots TSV,
   and commit each completed group by explicit paths.

R2 needs no repeated run: the inherited final guarded confirmation is already
in `fullgr_reference1d_2.md:85–96` and `exterior.log` (PID51830, R2=PASS).
It evaluates strict interior contour points with coverage asserted; the
parent's :165–166 pending note is stale. The three held-source SHA256 hashes
were rechecked and equal `fullgr_reference1d_2.md:110–114`; no exterior or
interior equation changes are planned. A changed source hash or absence of
the guarded PASS would falsify reuse; both checked.

Resource preflight: swap used1258.25 MiB; latest Jetsam remains
2026-11-16 01:11:47 -0600 (no fresh event); no Wolfram process returned by
`pgrep -fl 'WolframKernel|wolframscript|wolfram_run'`.
R3/R4 estimate <1.5 GiB: 4x2 interior state, 2 exterior state, interpolation
history; prior fine/root peak285 MiB. One owned kernel at a time, 4 GiB
watchdog, every run under `/usr/bin/time -l`, section1200 s, history0.

Functions added in this continuation: none. Reuse/call-site search:
`rg -n 'realMatch|solveRoot|match\[|wmode|w1' wolfram/egal_fullgr_reference1d.wl`.
Existing realMatch (:209–220 at restart) serves R3 unchanged; nearest exterior
(:70–83) evolves a factored amplitude inward along a complex ray and cannot
serve the independent unfactored outward-real route unchanged. R4 calls the
existing match sign parameter. Full lane function inventory is in
`fullgr_reference1d_2.md:132–168`.

## Second restart: preserved checkpoint

Continuation 3 starts 18:49 UTC, HEAD
`05b7fe68a8f8955eae9b9442a460cae91d05a566`; two-hour wall budget.
`git diff -- wolfram/egal_fullgr_reference1d.wl records/qnm/fullgr_reference1d.md records/qnm/fullgr_reference1d_2.md`
confirms only the planned w-mode invocation removal, R3 shifted guess and
R3/R4 split, and stale-status corrections. Retained and committed before
any new run, with this plan and the interrupted crosscheck log.
The unrelated `records/neutral/m0_rotating_realistic_diagnosis.md` is read-only.

The partial R3 log (PID2860) contains no root or completion: no R3 verdict.
Candidates for precw: (a) harmless loss of guard digits relative to WP55/45,
(b) low-precision input contaminating the requested goal30/19 calculation.
Before accepting R3, print precisions of the actual TOV boundary data,
frequency, regular-centre vector and matching radius in the common owners;
compare their minimum nonzero precision against the requested goals.
This discriminator changes no equation or numerical setting. The root must
still satisfy the independently computed component differences.
R2's guarded PID51830 PASS is present in exterior.log:253–264, including
coverage and horizon-gap assertions; do not repeat a completed check.
