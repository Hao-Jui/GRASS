#!/usr/bin/env python3
"""DISPOSABLE post-processing only: logged slopes and EOS-table secants; no solver."""
import re
import sys
from bisect import bisect_left
from math import log
from pathlib import Path
root = Path(sys.argv[1])
number = r'[-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?'
for name, eos in [('n1', 'neutral_N1_K100'), ('mpa1', 'MPA1')]:
    lines = (root / 'logs' / f'{name}_reproduction.log').read_text().splitlines()
    points = []
    for line in lines:
        if line.startswith('ROTATING_ROOT_STEP'):
            points.append(tuple(map(float, re.findall(number, line)[1:3])))
        if line.startswith('ROTATING_ROOT delta'):
            break
    match = next(line for line in lines if line.startswith('ROTATING_MODEL h_c'))
    hc = float(re.findall(number, match)[0])
    lower = max((p for p in points if p[0] < hc and abs(p[1]) > 1e-6), key=lambda p:p[0])
    upper = min((p for p in points if p[0] > hc and abs(p[1]) > 1e-6), key=lambda p:p[0])
    slope = (upper[1]-lower[1])/(upper[0]-lower[0])
    table = [list(map(float, row.split())) for row in (root/'eos'/f'{eos}.dat').read_text().splitlines()[1:] if row.strip()]
    hs = [log(row[2]) for row in table]; es = [log(row[0]) for row in table]; i = bisect_left(hs, hc)
    density_slope = (es[i]-es[i-1])/(hs[i]-hs[i-1])
    print(f'POST {name} root_hc={hc:.13e} slope_bracket={lower},{upper}')
    print(f'POST {name} dlambda_dH={slope:.12e} dlnenergy_dH_table_secant={density_slope:.12e}')
    base_line = next(line for line in (root/'logs'/f'{name}_b.log').read_text().splitlines() if line.startswith('DIAG_RESULT'))
    base_lambda = float(re.findall(number, base_line)[2])
    c_lines = (root/'logs'/f'{name}_c.log').read_text().splitlines()
    c_line = [line for line in c_lines if line.startswith('C order,')][-1]
    c_lambda = float(re.findall(number, c_line)[5])
    e_path = root/'logs'/f'{name}_e.log'
    observations = [('C', c_lambda)]
    if e_path.exists():
        e_line = next(line for line in e_path.read_text().splitlines() if line.startswith('DIAG_RESULT'))
        observations.append(('E', float(re.findall(number, e_line)[2])))
    for label, value in observations:
        delta = value-base_lambda
        print(f'POST {name} {label} lambda_change={delta:.12e} inferred_local_dlnenergy={-delta/slope*density_slope:.12e}')
print('INFERENCE ONLY: frozen-background eigenvalue changes mapped through the original local root slope;')
print('not recomputed roots, not the delta->0 limit, and not additive causal corrections.')
