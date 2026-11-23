#!/usr/bin/env python3
"""Disposable driver for preparing seed namelists from logs and comparing equilibria."""
import hashlib
import math
from pathlib import Path
import re
import subprocess
import sys

repo = Path.cwd()
lane = repo / "build/il-pert-ladder"
run_dir = lane / "run"
archive = repo / "records/qnm"
fixtures = {
    "n1": archive / "il_math_study_evidence/n1_sphere.nml",
    "mpa1": archive / "il_math_study_evidence/mpa1_axis088.nml",
    "sly": archive / "il_block_lu_impl_evidence/sly_sphere.nml",
}
estimates = {101: "0.8", 201: "1.1", 401: "1.6", 801: "3.2", 1601: "6.4"}

def rows(path, prefix):
    for line in path.read_text().splitlines():
        if line.startswith(prefix):
            yield line.removeprefix(prefix).split()

def survey_seeds(path):
    counts = {}
    result = []
    orders = [tuple(map(int, row[:2])) for row in rows(path, "PQNM_SURVEY_TRIAL selected orders, Gram condition, setups")]
    assert orders and all(order == (8, 1) for order in orders), (path, orders)
    for branch, re_part, im_part, polar, equator, *_ in rows(path, "PQNM_SURVEY_ROOT"):
        m = int(branch)
        counts[m] = counts.get(m, 0) + 1
        result.append((m, counts[m], complex(float(re_part), float(im_part)), (int(polar), int(equator))))
    assert set(counts) == ({2, -2} if path.name.startswith("mpa1") else {2}), (path, counts)
    return result

def stopped_at_801(seeds, path):
    by_id = {(m, i): (omega, nodes) for m, i, omega, nodes in seeds}
    stopped = set()
    for m, i, p, e, status, _, re_part, im_part, residual, *_ in rows(path, "LADDER_ROOT"):
        m, i = int(m), int(i)
        root = complex(float(re_part), float(im_part))
        seed, expected = by_id[(m, i)]
        if status != "0" or not math.isfinite(abs(root)) or float(residual) > 1e-8 or abs(root-seed) > 0.01*abs(seed):
            continue
        nearest = min((key for key in by_id if key[0] == m), key=lambda key: abs(by_id[key][0]-root))
        observed = (int(p), int(e))
        if nearest == (m, i) and all(n >= 0 for n in observed) and observed != expected:
            stopped.add((m, i))
            print(f"{path.name}: stop m={m} root={i}, nodes {expected} -> {observed}", flush=True)
    return stopped

def run_job(eos, n, mode, seeds=()):
    label = f"{eos}-{n}-{mode}"
    source = fixtures[eos].read_text()
    source, replacements = re.subn(r"\bSDIV=401\b", f"SDIV={n}", source)
    assert replacements == 1 and source.strip().endswith("/")
    text = source.strip().removesuffix("/").rstrip().removesuffix(",") + f",\n  background_refinement={1600//(n-1)},\n"
    if seeds:
        text += f"  polish_count={len(seeds)},\n"
        for k, (m, i, z, _) in enumerate(seeds, start=1):
            text += f"  polish_branch({k})={m}, polish_id({k})={i}, polish_seed({k})=({z.real:.17e},{z.imag:.17e}),\n"
    nml = lane / "inputs" / (label + ".nml")
    nml.write_text(text + "/\n")
    log = lane / (label + ".log")
    print(f"waiting for lock or running {label}", flush=True)
    with log.open("w") as stream:
        subprocess.run(
            [sys.executable, str(lane / "watch.py"), label, estimates[n], str(lane / "potential"), str(nml), mode],
            cwd=run_dir, stdout=stream, stderr=subprocess.STDOUT, check=True,
        )
    assert list(rows(log, "LADDER_GRID")) == [["1601", str(n), str(1600//(n-1))]], log
    for record in ("ladder.rst", "ladder-scalars.bin"):
        actual = run_dir / record
        base = run_dir / f"{eos}-{record}"
        data = actual.read_bytes()
        if record == "ladder.rst":
            assert len(data) > 5_000_000
        else:
            assert len(data) == 40
        if not base.exists():
            assert n == 401 and mode == "survey"
            actual.replace(base)
        else:
            subprocess.run(["/usr/bin/cmp", "-s", str(base), str(actual)], check=True)
            actual.unlink()
        with log.open("a") as stream:
            print(f"background_cmp={record} identical sha256={hashlib.sha256(data).hexdigest()}", file=stream)
    print(f"completed {label}", flush=True)
    return log

def control():
    log = lane / "own-201.log"
    observed = list(rows(log, "PQNM_ROOT omega"))
    assert len(observed) == 1, observed
    re_part, im_part = map(float, observed[0][:2])
    # Archive from the post-surface-package reach test, not the preceding trial-jets route.
    assert re_part == 1.4149844063614, re_part
    assert abs(im_part-3.4172637827569e-4) <= 2e-15, im_part
    assert re.search(r"potential_qnm: \d+ passed, 0 failed", log.read_text())
    print(f"archived own-201 control reproduced: {re_part:.13f} {im_part:.13e}", flush=True)

if __name__ == "__main__":
    control()
    for eos in sys.argv[1:] or fixtures:
        seeds = survey_seeds(run_job(eos, 401, "survey"))
        for n in (401, 101, 201):
            run_job(eos, n, "ladder_polish", seeds)
        run_job(eos, 201, "survey")
        at_801 = run_job(eos, 801, "ladder_polish", seeds)
        stopped = stopped_at_801(seeds, at_801)
        reference = [seed for seed in seeds if seed[:2] not in stopped]
        if reference:
            run_job(eos, 1601, "ladder_polish", reference)
