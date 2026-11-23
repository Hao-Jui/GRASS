#!/usr/bin/env python3
"""Disposable cross-check of the archived ladder rows, survey edges and job ledger."""
import csv
import hashlib
from collections import Counter, defaultdict
from math import isclose, log2
from pathlib import Path
import re

from dispatch import fixtures, rows, survey_seeds

record = Path("records/qnm")
evidence = record / "il_pert_ladder_evidence"
grids = [101, 201, 401, 801, 1601]
counts = {"n1": 11, "mpa1": 18, "sly": 7}

def read_tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def agree(observed, expected):
    assert observed == "" if expected is None else isclose(float(observed), expected, rel_tol=1e-13, abs_tol=1e-28)

def ratio(a, b):
    return None if a is None or not b else a/b

root_data = defaultdict(dict)
for row in read_tsv(record / "il_pert_ladder.tsv"):
    key = row["background"], int(row["m"]), int(row["root"]), row["channel"]
    n = int(row["n_p"])
    assert n not in root_data[key]
    root_data[key][n] = row
assert len(root_data) == sum(counts.values())*2

verdicts = Counter()
both_wins = Counter()
excluded = []
for (eos, m, root, channel), by_grid in root_data.items():
    assert sorted(by_grid) == grids
    x = []
    column = 6 if channel == "Re" else 7
    for n in grids:
        row = by_grid[n]
        path = evidence / f"{eos}-{n}-ladder_polish.log"
        raw, = [r for r in rows(path, "LADDER_ROOT") if tuple(map(int, r[:2])) == (m, root)]
        assert float(row["omega_component"]) == float(raw[column])
        assert tuple(row[f"polish_nodes_{axis}"] for axis in ("polar", "equator")) == tuple(raw[2:4])
        assert row["status"] == raw[4] == "0"
        assert float(row["reduced_residual"]) == float(raw[8]) <= 1e-8
        if row["match"] == "matched":
            assert tuple(row[f"nodes_{axis}_401"] for axis in ("polar", "equator")) == tuple(raw[2:4])
            x.append(float(raw[column]))
        else:
            assert row["match"] == "node change"
            excluded.append((eos, m, root, n, channel))
            x.append(None)

    ref = x[-1]
    norm = ref if channel == "Re" else abs(ref)
    error = [None if z is None else (z-ref)/norm for z in x]
    delta = [None if a is None else a-b for a,b in zip(x,x[1:])]
    signed = [ratio(a, b) for a,b in zip(delta,delta[1:])]
    ref_ratios = [ratio(a, b) for a,b in zip(error[:3],error[1:4])]
    stable = len({d > 0 for d in delta if d is not None}) == 1 and 0 not in delta
    verdict = "clean" if stable and all(2.8 <= q <= 5.2 for q in signed[1:]) else "irregular"
    verdicts[verdict] += 1
    for i,n in enumerate(grids):
        row = by_grid[n]
        assert row["verdict"] == verdict
        agree(row["signed_error"], error[i])
        if i < 4:
            agree(row["adjacent_difference_code"], delta[i])
        if i < 3:
            agree(row["adjacent_ratio"], signed[i])
            agree(row["adjacent_order"], log2(abs(signed[i])) if signed[i] else None)
            agree(row["reference_order"], log2(abs(ref_ratios[i])) if ref_ratios[i] else None)
        if i < 2:
            for factor in (4, 2):
                value = None if error[i] is None else (factor*error[i+1]-error[i])/(factor-1)
                agree(row[f"factor{factor}_signed_error"], value)
                if factor == 4 and value is not None and abs(value) < abs(error[2]):
                    both_wins[eos,m,root,i] += 1

assert verdicts == {"clean": 1, "irregular": 71}, verdicts
assert excluded == [("mpa1",2,9,101,"Re"),("mpa1",2,9,101,"Im")], excluded
assert {key for key, wins in both_wins.items() if wins == 2} == {("mpa1",2,2,0),("n1",2,1,1)}
print("360 root-component rows checked against raw solver output, arithmetic, verdicts and both-component Richardson wins")

print("201 versus 401 survey checks")
for eos in fixtures:
    a401 = survey_seeds(evidence/f"{eos}-401-survey.log")
    a201 = survey_seeds(evidence/f"{eos}-201-survey.log")
    bands = [{int(r[0]): (float(r[1]),float(r[2]),int(r[3]),int(r[5]))
              for r in rows(evidence/f"{eos}-{n}-survey.log", "PQNM_SURVEY_BAND m, edges, status, roots, incomplete, refusals, margin")} for n in (401, 201)]
    for m in sorted({q[0] for q in a401},reverse=True):
        base, coarse = [[q for q in result if q[0] == m] for result in (a401,a201)]
        pairs = [(a[1],b[1]) for a in base for b in coarse if abs(a[2]-b[2]) <= 0.01*abs(a[2])]
        assert len(set(a for a,b in pairs)) == len(set(b for a,b in pairs)) == len(pairs) == len(base) == len(coarse)
        assert all(base[a-1][3] == coarse[b-1][3] for a,b in pairs)
        u,v = [band[m] for band in bands]
        assert u[1:] == v[1:] == (11.5,0,0)
        lowest = min(q[2].real for q in base+coarse)
        assert lowest > max(u[0],v[0])
        print(f"{eos} m={m:+d}: {len(pairs)} unique edges and equal classes, lower edges {u[0]:.15g} / {v[0]:.15g}, "
              f"lowest Re {lowest:.14g}, upper edge {u[1]}, both status 0, both zero incomplete")

jobs = read_tsv(evidence / "jobs.tsv")
fingerprints = defaultdict(set)
for row in jobs:
    name = row["job"]
    log = (evidence/f"{name}.log").read_text()
    if not row["peak_GiB"]:
        assert name == "configure-watch-failure"
        continue
    rss = max(int(row["wait4_maxrss_bytes"]), int(row["tree_sample_peak_bytes"]))
    assert rss <= 10*1024**3 and row["swapouts"] == "0"
    agree(row["peak_GiB"], rss/1024**3)
    for field, expected in {"maxrss_bytes": "wait4_maxrss_bytes", "tree_peak_sample_bytes": "tree_sample_peak_bytes",
                            "exit": "exit"}.items():
        assert re.search(rf"\b{field}=(-?\d+)",log)[1] == row[expected]
    eos = name.split("-")[0]
    if eos not in counts:
        continue
    hashes = re.findall(r"^background_cmp=(\S+) identical sha256=(\w{64})$", log, re.M)
    assert len(hashes) == 2
    fingerprints[eos].add(tuple(hashes))
assert len(jobs) == 27
for eos in counts:
    hashes, = fingerprints[eos]
    for filename, digest in hashes:
        baseline = Path("build/il-pert-ladder/run")/f"{eos}-{filename}"
        if baseline.exists():
            assert hashlib.sha256(baseline.read_bytes()).hexdigest() == digest
assert len(read_tsv(evidence/"surfaces.tsv")) == 120
assert len(read_tsv(evidence/"survey_matches.tsv")) == 36
print("27 job entries checked, including 21 ladder measurements and three byte-identical equilibrium groups")
